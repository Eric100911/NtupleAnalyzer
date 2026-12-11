"""Connect the JJP mass–lifetime fits and saved-product views to Make."""

import json
from pathlib import Path

from ntuple_analyzer.physics.jjp import OBJECTS

REPO = Path(__file__).resolve().parents[2]
PACKAGE = "ntuple_analyzer/mass_lifetime/"
SCRIPTS = "scripts/jjp_ctau/"
MASS_CODE = [
    PACKAGE + name + ".py" for name in ("binned_mass", "gof", "pdfs")
] + [
    SCRIPTS + name + ".py" for name in (
        "binning", "mass/shared_shapes", "mass/independent_shapes", "studies/jpsi_mass_ctau")
] + [
    "scripts/kinematics/fit_splot.py",
]
SELECTION_CODE = ["ntuple_analyzer/datasets/selected.py", "ntuple_analyzer/physics/jjp.py"]


def _settings(config, stage):
    return config.get("mass_lifetime", {}).get(stage, {})


def _path(value):
    return Path(value["path"] if isinstance(value, dict) else value)


def _selected(config, stage, run_dir):
    options = _settings(config, stage)
    selected = config.get("inputs", {}).get("selected_data")
    if selected:
        tree = selected.get("tree", "selected") if isinstance(selected, dict) else "selected"
        return _path(selected), options.get("tree", tree), []
    return run_dir / "stages/select/selected.root", options.get("tree", "selected"), ["select"]


def _mass_settings(config):
    options = _settings(config, "mass-binned")
    shared = dict(options.get("shared", dict.fromkeys(OBJECTS)))
    phi = options.get("phi_independent", False)
    baseline = options.get("phi_baseline_dir")
    analytic = options.get("jpsi_analytic")
    if set(shared) - set(OBJECTS):
        raise ValueError("Unknown shared mass resonance")
    if phi and not baseline:
        shared.setdefault("Phi", None)
    return shared, phi, baseline, analytic


def _lifetime_sources(config, stages):
    options = _settings(config, "lifetime-fit")
    shared = options.get("shared_yields")
    dependencies = []
    if shared is None:
        shared = {obj: stages / "mass-binned" / obj / "yields.json"
                  for obj in _mass_settings(config)[0]}
        if shared:
            dependencies.append("mass-binned")
    shared = {obj: _path(source) for obj, source in shared.items()}
    if set(shared) - set(OBJECTS):
        raise ValueError("Unknown lifetime fit resonance")

    def source(key, generated):
        value = options.get(key)
        if value is True:
            dependencies.append("mass-binned")
            return stages / "mass-binned" / generated
        return _path(value) if value else None

    jpsi = source("jpsi_analytic_dir", "jpsi_analytic")
    phi = source("phi_independent_results", "phi_independent/fit_summary.json")
    if phi and "Phi" not in shared:
        raise ValueError("Independent phi lifetime comparison also requires shared Phi yields")
    return shared, jpsi, phi, dependencies


def _plot_sources(config, stages):
    options = _settings(config, "mass-lifetime-plots")
    dependencies = []
    mass = options.get("mass_products", {})
    if mass is True:
        dependencies.append("mass-binned")
        shared, phi, _, analytic = _mass_settings(config)
        names = list(shared)
        if phi:
            names.append("phi_independent")
        if analytic is not None:
            names.append("jpsi_analytic")
        mass = {name: stages / "mass-binned" / name for name in names}
    mass = {name: _path(value) for name, value in mass.items()}
    if set(mass) - {*OBJECTS, "phi_independent", "jpsi_analytic"}:
        raise ValueError("Unknown mass plot product")

    def source(key, stage, filename=None):
        value = options.get(key)
        if value is True:
            dependencies.append(stage)
            path = stages / stage
            return path / filename if filename else path
        return _path(value) if value else None

    lifetime = source("lifetime_results", "lifetime-fit", "lifetime_fits.json")
    phi = source("phi_lifetime_results", "lifetime-fit", "phi_comparison.json")
    joint = source("joint_dir", "joint-fit")
    if not any((mass, lifetime, phi, joint)):
        raise ValueError("Configure at least one mass–lifetime plot product")
    return mass, lifetime, phi, joint, dependencies


def _mass_product_files(name):
    if name == "jpsi_analytic":
        return ["fit_summary.json", "bootstrap.npz"]
    if name == "phi_independent":
        return ["fit_summary.json"]
    return ["yields.json"]


def stage_spec(stage, config, run_dir):
    stages = run_dir / "stages"
    own = ["ntuple_analyzer/adapters/mass_lifetime.py"]
    options = _settings(config, stage)
    if stage == "mass-binned":
        shared, phi, baseline, analytic = _mass_settings(config)
        inputs, outputs, dependencies = [], [], []
        if shared or analytic is not None:
            selected, _, dependencies = _selected(config, stage, run_dir)
            inputs.append(selected)
        if shared:
            outputs.append("selection.json")
        for obj in shared:
            outputs.extend(f"{obj}/{filename}" for filename in (
                "yields.json", "selected_mass_ctau.npz", "mass_fit.root"))
        if phi:
            outputs.append("phi_independent/fit_summary.json")
            if baseline:
                inputs.extend(Path(baseline) / name for name in (
                    "yields.json", "selected_mass_ctau.npz"))
        if analytic is not None:
            outputs.extend(("jpsi_analytic/fit_summary.json", "jpsi_analytic/bootstrap.npz"))
        if not outputs:
            raise ValueError("Configure at least one mass extraction")
        code = MASS_CODE + SELECTION_CODE
    elif stage == "lifetime-fit":
        shared, jpsi, phi, dependencies = _lifetime_sources(config, stages)
        inputs, outputs = list(shared.values()), ["lifetime_fits.json"]
        if jpsi:
            inputs.extend(jpsi / name for name in ("fit_summary.json", "bootstrap.npz"))
            outputs.append("jpsi_comparison.json")
        if phi:
            inputs.append(phi)
            outputs.append("phi_comparison.json")
        if not inputs:
            raise ValueError("Configure at least one mass result for lifetime fitting")
        code = [PACKAGE + "lifetime.py"]
    elif stage == "joint-fit":
        selected, _, dependencies = _selected(config, stage, run_dir)
        inputs, outputs = [selected], ["fit_result.json", "curves.npz"]
        if options.get("calibration"):
            inputs.append(_path(options["calibration"]))
        code = [PACKAGE + name + ".py" for name in ("joint", "categories", "pdfs")] + SELECTION_CODE
    else:
        mass, lifetime, phi, joint, dependencies = _plot_sources(config, stages)
        inputs = [folder / name for kind, folder in mass.items() for name in _mass_product_files(kind)]
        inputs.extend(path for path in (lifetime, phi) if path)
        if joint:
            inputs.extend(joint / name for name in ("fit_result.json", "curves.npz"))
        outputs = ["figures.json"]
        code = [PACKAGE + "views.py"]
        if mass:
            code.extend(MASS_CODE + [SCRIPTS + "plotting/density.py"])
        if lifetime or phi:
            code.extend([PACKAGE + "lifetime.py", SCRIPTS + "lifetime/fit.py",
                         SCRIPTS + "lifetime/phi_comparison.py", SCRIPTS + "plotting/density.py"])
    return {"inputs": [str(path) for path in inputs], "outputs": outputs,
            "dependencies": list(dict.fromkeys(dependencies)),
            "code": [str(REPO / path) for path in own + code]}


def _categories(columns, branch, edges=None):
    import numpy as np

    values = columns.pop(branch)
    if edges is None:
        return {str(label): {key: array[values == label] for key, array in columns.items()}
                for label in np.unique(values)}
    edges = np.asarray(edges, dtype=float)
    if len(edges) < 2 or not np.all(np.isfinite(edges)) or not np.all(np.diff(edges) > 0):
        raise ValueError("Category edges must increase and be finite")
    bins = np.searchsorted(edges, values, side="right") - 1
    bins[values == edges[-1]] = len(edges) - 2
    return {f"{lo:g} to {hi:g}": {key: array[bins == i] for key, array in columns.items()}
            for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])) if np.any(bins == i)}


def execute(stage, config, run_dir, output_dir):
    stages, output = run_dir / "stages", Path(output_dir)
    options = _settings(config, stage)
    if stage == "mass-binned":
        import ROOT
        from ntuple_analyzer.mass_lifetime.binned_mass import run_binned_mass

        ROOT.gROOT.SetBatch(True)
        ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
        shared, phi, baseline, analytic = _mass_settings(config)
        path, tree, _ = _selected(config, stage, run_dir)
        run_binned_mass(path, output, shared=shared, phi_independent=phi, phi_baseline=baseline,
                        jpsi_analytic=analytic, tree_name=tree, max_entries=options.get("max_entries"),
                        published_dir=stages / stage)
    elif stage == "lifetime-fit":
        from ntuple_analyzer.mass_lifetime.lifetime import save_lifetime_results

        shared, jpsi, phi, _ = _lifetime_sources(config, stages)
        save_lifetime_results(output, shared, jpsi_analytic=jpsi, phi_independent=phi,
                              published_dir=stages / stage)
    elif stage == "joint-fit":
        from ntuple_analyzer.mass_lifetime.joint import fit_joint, load_joint_columns, save_fit_products

        path, tree, _ = _selected(config, stage, run_dir)
        mode, scope = options.get("mode", "6d"), options.get("scope", "inclusive")
        calibration = options.get("calibration")
        if mode != "3d" and (not calibration or not options.get("controls_reviewed")):
            raise ValueError("5D/6D data fits require an explicit calibration and controls_reviewed")
        calibration = json.loads(_path(calibration).read_text()) if calibration else None
        branch = options.get("category_branch")
        if scope != "inclusive" and not branch:
            raise ValueError("Category joint fits require category_branch")
        columns, source = load_joint_columns(
            path, tree, options.get("max_entries"), options.get("jpsi_order", "pt"), mode,
            extra_columns=(branch,) if branch else ())
        if scope != "inclusive":
            columns = _categories(columns, branch, options.get("category_edges"))
            source.update(category_branch=branch, category_edges=options.get("category_edges"),
                          uncategorized_rows=source["rows_read"] -
                          sum(len(fields["jpsi1_mass"]) for fields in columns.values()))
        report, curves = fit_joint(
            columns, mode=mode, scope=scope, calibration=calibration, real_data=True,
            parameter_treatments=options.get("parameter_treatments"), jobs=options.get("jobs", 1),
            profile=options.get("profile", False), projection_bins=options.get("projection_bins", 50))
        report.update(source=source, controls_reviewed=options.get("controls_reviewed", False))
        save_fit_products(output, report, curves)
    else:
        from ntuple_analyzer.mass_lifetime.views import replot_binned_mass, replot_joint, replot_lifetime

        mass, lifetime, phi, joint, _ = _plot_sources(config, stages)
        caption = options.get("caption", "Work In Progress")
        for name, source in mass.items():
            replot_binned_mass(name, source, output / name, caption=caption)
        if lifetime:
            replot_lifetime(lifetime, output / "lifetime", caption=caption)
        if phi:
            from scripts.jjp_ctau.lifetime.phi_comparison import render

            folder = output / "phi_lifetime"
            folder.mkdir(parents=True)
            render(json.loads(phi.read_text()), folder, caption=caption)
        if joint:
            replot_joint(joint, output / "joint", caption=caption, dpi=options.get("joint_dpi", 120))
        figures = sorted(str(path.relative_to(output)) for path in output.rglob("*")
                         if path.suffix in {".png", ".pdf"})
        if not figures:
            raise ValueError("Plot inputs produced no figures")
        (output / "figures.json").write_text(json.dumps(figures, indent=2) + "\n")
    return {"status": "accepted"}
