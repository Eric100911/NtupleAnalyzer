"""Full assocPV selection, sPlot and weighted distributions."""
from pathlib import Path
import json
import math
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
TOOLS = {
    "merge": "merge_apply_cuts",
    "splot": "fit_splot",
    "kinematics": "plot_weighted_distributions",
}
OUTPUTS = {
    "merge": ["selected.root"],
    "splot": ["weighted.root", "weighted_fit_result.root"],
    "kinematics": ["plots/delta_y_comparison.png", "plots/delta_phi_comparison.png"],
}
OPTIONS = {
    "merge": {"jobs", "muon_id", "jpsi_muon_id", "ups_muon_id", "max_files",
              "max_events", "stage_mode", "stage_batch_files", "stage_copy_jobs"},
    "splot": {"jobs", "fit_weight_branch", "effcorr_weight_branch", "weighted_error_mode",
              "jpsi_background", "jpsi_mass_window", "phi_mass_window"},
    "kinematics": {"weight_branch"},
}


def reference(config, key):
    value = config.get("inputs", {}).get(key)
    if isinstance(value, dict):
        if key in ("selected_data", "weighted_data") and value.get("tree", "selected") != "selected":
            raise ValueError(f"{key} requires a selected tree")
        return value["path"]
    return value


def flags(options, allowed):
    unknown = set(options) - allowed
    if unknown:
        raise ValueError(f"Unsupported options: {sorted(unknown)}")
    args = []
    for name, value in options.items():
        args.append("--" + name.replace("_", "-"))
        args.extend(str(v) for v in (value if isinstance(value, list) else [value]))
    return args


def _manifest_files(path):
    data = json.loads(Path(path).read_text())
    files = data.get("files") if isinstance(data, dict) else data
    if not isinstance(files, list) or not files or not all(isinstance(x, str) and x for x in files):
        raise ValueError("merge_manifest requires a nonempty list of ROOT files")
    return [x if "://" in x else str((Path(path).parent / x).resolve()) for x in files]


def _recipe(stage, config, run_dir):
    channel, dataset = config["channel"], config.get("dataset", "data")
    sample = config.get("sample")
    if dataset not in ("data", "mc") or (dataset == "mc") != bool(sample):
        raise ValueError("Specify dataset data without sample or mc with sample")
    if channel == "JJY" and dataset == "data" and stage != "merge":
        raise ValueError("JJY sPlot and weighted plots require MC")
    args = ["--channel", channel, "--dataset", dataset]
    if sample:
        args.extend(["--sample", sample])
    inputs, deps = [], []
    options = dict(config.get(stage, {}))
    correction = options.pop("correction", None) if stage == "splot" else None
    if stage == "merge":
        raw, manifest = reference(config, "raw_data"), reference(config, "merge_manifest")
        if bool(raw) == bool(manifest):
            raise ValueError("Set exactly one of inputs.raw_data and inputs.merge_manifest")
        if manifest:
            if "max_files" in options:
                raise ValueError("Limit the explicit merge_manifest itself instead of max_files")
            inputs.append(manifest)
            if Path(manifest).is_file():
                inputs.extend(_manifest_files(manifest))
        else:
            inputs.append(raw)
            if "://" not in raw and Path(raw).is_dir():
                inputs.extend(str(x) for x in sorted(Path(raw).rglob("*.root")))
            args.extend(["--input-dir", raw])
    else:
        upstream, key = ("merge", "selected_data") if stage == "splot" else ("splot", "weighted_data")
        source = reference(config, key)
        if source:
            inputs.append(source)
        else:
            deps.append(upstream)
            source = str(run_dir / "stages" / upstream / OUTPUTS[upstream][0])
        args.extend(["--input", source])
    if correction is not None:
        if channel != "JJP" or dataset != "data" or not correction.get("efficiency_map"):
            raise ValueError("splot.correction requires JJP data and efficiency_map")
        if "fit_weight_branch" in options or "effcorr_weight_branch" in options:
            raise ValueError("splot.correction supplies the fit weights")
        inputs.append(correction["efficiency_map"])
        correction = flags(correction, {"efficiency_map", "efficiency_step", "map_type", "denominator", "on_missing"})
        options["fit_weight_branch"] = "effcorr_weight"
    if options.get("fit_weight_branch") and options.get("effcorr_weight_branch"):
        raise ValueError("Select only one sPlot weighting convention")
    if stage == "merge":
        irrelevant = {"jpsi_muon_id", "ups_muon_id"} if channel == "JJP" else {"muon_id"}
        if irrelevant.intersection(options):
            raise ValueError(f"Muon ID settings do not match {channel}")
    if stage != "merge" and channel != "JJP" and any(k.endswith("_mass_window") or k == "jpsi_background" for k in options):
        raise ValueError("Custom mass windows and background models require JJP")
    args.extend(flags(options, OPTIONS[stage]))
    return inputs, deps, args, correction


def stage_spec(stage, config, run_dir):
    inputs, deps, _, correction = _recipe(stage, config, run_dir)
    code = [__file__, str(ROOT / "ntuple_analyzer/pipeline_common.py"),
            str(ROOT / "scripts/kinematics" / (TOOLS[stage] + ".py"))]
    if correction:
        code += [str(ROOT / "scripts/efficiency/apply_efficiency_corrections.py"),
                 str(ROOT / "efficiency_workflow/corrections.py")]
    return dict(inputs=inputs, dependencies=deps, outputs=OUTPUTS[stage], code=code)


def _run(module, args):
    subprocess.run([sys.executable, "-m", module, *args], cwd=ROOT, check=True)


def execute(stage, config, run_dir, output_dir):
    _, _, args, correction = _recipe(stage, config, run_dir)
    output_dir.mkdir(parents=True)
    if stage == "merge":
        manifest = reference(config, "merge_manifest")
        if manifest:
            inventory = output_dir / "inputs.json"
            inventory.write_text(json.dumps(_manifest_files(manifest), indent=2) + "\n")
            args.extend(["--input-file-manifest", str(inventory)])
        args.extend(["--output", str(output_dir / "selected.root")])
    elif stage == "splot":
        if correction:
            index = args.index("--input") + 1
            annotated = str(output_dir / "corrected.root")
            _run("scripts.efficiency.apply_efficiency_corrections",
                 ["--input", args[index], "--output", annotated, *correction])
            args[index] = annotated
        args.extend(["--output", str(output_dir / "weighted.root"), "--plot-dir", str(output_dir / "fit")])
    else:
        args.extend(["--output-dir", str(output_dir / "plots")])
    _run("scripts.kinematics." + TOOLS[stage], args)
    metadata = {"status": "accepted"}
    if stage == "splot":
        import ROOT as root
        with root.TFile.Open(str(output_dir / "weighted_fit_result.root")) as f:
            fit = f.Get("fit_result")
            metadata.update(fit_status=fit.status(), covariance_quality=fit.covQual(), edm=fit.edm())
            if (fit.status() != 0 or fit.covQual() < 2 or not math.isfinite(fit.edm())
                    or not math.isfinite(fit.minNll())):
                raise RuntimeError(f"Unreliable sPlot fit: {metadata}")
    return metadata
