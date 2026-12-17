"""Run configured JJP variations and publish only complete evaluations."""
import json
import math
from pathlib import Path

from .kinematics import ROOT, flags, reference, _run

OPTIONS = {
    "jobs", "max_workers", "fit_tree_name", "fit_weight_branch", "weighted_error_mode",
    "eff_sample", "yield_samples", "nominal_sample", "tree_path", "efficiency_backend",
    "step_size", "max_files", "event_end_step", "correction_mode", "n_min_fine",
    "n_min_coarse", "mc_stat_mode", "mc_stat_toys", "mc_stat_seed", "mc_stat_clip",
}


def _recipe(config, run_dir):
    from uncertainty_workflow.config import load_variation_configs

    options = dict(config.get("systematics", {}))
    paths = options.pop("config", None)
    if not paths:
        raise ValueError("Set systematics.config to a variation YAML file or directory")
    paths = paths if isinstance(paths, list) else [paths]
    available = {s.name: s for s in load_variation_configs(paths).sources}
    names = options.pop("sources", [s.name for s in available.values() if s.enabled])
    if not isinstance(names, list) or not names or len(set(names)) != len(names):
        raise ValueError("Expected a nonempty list of distinct systematic sources")
    if any(name not in available or not available[name].enabled for name in names):
        raise ValueError("Unknown or disabled systematic source in " + str(names))
    sources = [available[name] for name in names]
    inputs, deps, args = [], [], ["--dataset", config.get("dataset", "data"), "--sources", *names]
    for path in map(Path, paths):
        inputs.append(str(path))
        if path.is_dir():
            inputs.extend(str(p) for p in sorted(path.glob("*.yaml")))
    fit = any(s.rerun_from == "fit" for s in sources)
    extraction = any(s.rerun_from == "efficiency_extraction" for s in sources)
    modes = {options.get("mc_stat_mode", s.nominal.get("mode", "toy"))
             for s in sources if s.category == "mc_stat"}
    for source in sources:
        labels = [source.name, *(v.name for v in source.variations)]
        if any(Path(x).name != x or x in ("", ".", "..") for x in labels):
            raise ValueError("Systematic sources and variations must be single directory names")
        if source.rerun_from not in ("fit", "efficiency_extraction") and source.category != "mc_stat":
            raise ValueError("No runner for systematic source " + source.name)
    need_maps = extraction or "toy" in modes
    splot = config.get("splot", {})
    if fit and splot.get("fit_weight_branch"):
        options.setdefault("fit_weight_branch", splot["fit_weight_branch"])
    if fit and splot.get("weighted_error_mode"):
        options.setdefault("weighted_error_mode", splot["weighted_error_mode"])
    if fit or need_maps:
        data = reference(config, "selected_data")
        if data:
            inputs.append(data)
        else:
            deps.append("merge")
            data = str(run_dir / "stages/merge/selected.root")
        if fit:
            fit_data = data
            if splot.get("correction"):
                deps.append("splot")
                fit_data = str(run_dir / "stages/splot/corrected.root")
                options.setdefault("fit_weight_branch", "effcorr_weight")
            args.extend(["--fit-input", fit_data])
        if need_maps:
            args.extend(["--data-input", data])
    if extraction:
        manifest = reference(config, "input_file_manifest")
        if not manifest:
            raise ValueError("Efficiency variations require inputs.input_file_manifest")
        inputs.append(manifest)
        args.extend(["--eff-input-manifest", manifest])
    if need_maps:
        products = reference(config, "efficiency_products")
        if products:
            inputs.append(products)
            inputs.extend(str(p) for p in sorted(Path(products).rglob("*")) if p.is_file())
        else:
            deps.append("maps")
            products = str(run_dir / "stages/maps/products")
        args.extend(["--nominal-efficiency-dir", products])
    if "analytic" in modes:
        nominal = reference(config, "nominal_yield")
        if not nominal:
            raise ValueError("Analytic MC statistics require inputs.nominal_yield")
        inputs.append(nominal)
        args.extend(["--nominal-yield-json", nominal])
    if isinstance(options.get("yield_samples"), list):
        options["yield_samples"] = ",".join(options["yield_samples"])
    args.extend(flags(options, OPTIONS))
    return sources, inputs, deps, paths, args


def stage_spec(stage, config, run_dir):
    sources, inputs, deps, _, _ = _recipe(config, run_dir)
    code = [__file__, str(Path(__file__).with_name("kinematics.py")),
            str(ROOT / "scripts/kinematics/fit_splot.py"), str(ROOT / "ntuple_analyzer/pipeline_common.py")]
    for package in ("uncertainty_workflow", "efficiency_workflow"):
        code.extend(str(p) for p in sorted((ROOT / package).glob("*.py")))
    outputs = [f"evaluated/{s.name}.json" for s in sources]
    return dict(inputs=inputs, dependencies=deps, code=code, outputs=outputs)


def execute(stage, config, run_dir, output_dir):
    from uncertainty_workflow.evaluate import evaluate_source, write_evaluated_source
    from uncertainty_workflow.runners import load_variation_result

    sources, _, _, paths, args = _recipe(config, run_dir)
    command = ["--output-dir", str(output_dir)]
    for path in paths:
        command.extend(["--config", path])
    if "--nominal-yield-json" in args:
        nominal = Path(args[args.index("--nominal-yield-json") + 1])
        if "mc_stat_unc" not in json.loads(nominal.read_text()):
            raise ValueError("Missing mc_stat_unc in nominal yield")
    _run("uncertainty_workflow", [*command, "run", *args])
    for source in sources:
        results = []
        for variation in source.variations:
            directory = output_dir / "variations" / source.name / variation.name
            path = directory / "result.json"
            if not path.is_file() or not (directory / "manifest.json").is_file():
                raise RuntimeError(f"Missing variation output: {source.name}/{variation.name}")
            payload = json.loads(path.read_text())
            result = load_variation_result(path)
            if (result.status != "success" or not math.isfinite(result.target_value)
                    or result.source != source.name or result.variation != variation.name
                    or (source.rerun_from == "fit" and payload.get("fit_status") != 0)):
                raise RuntimeError(f"Failed variation: {source.name}/{variation.name}")
            results.append(result)
        evaluation = evaluate_source(source, results)
        write_evaluated_source(evaluation, output_dir / "evaluated" / (source.name + ".json"))
    # The efficiency runner temporarily links unchanged nominal samples into its workspace.
    if "--nominal-efficiency-dir" in args:
        nominal = Path(args[args.index("--nominal-efficiency-dir") + 1]).resolve()
        for link in output_dir.rglob("*"):
            if link.is_symlink() and link.resolve().parent == nominal:
                link.unlink()
    # The workflow publishes the entire directory by rename. Persist final artifact paths.
    for path in output_dir.rglob("*.json"):
        text = path.read_text()
        if str(output_dir) in text:
            path.write_text(text.replace(str(output_dir), str(run_dir / "stages" / stage)))
    return {"status": "accepted", "sources": [s.name for s in sources]}
