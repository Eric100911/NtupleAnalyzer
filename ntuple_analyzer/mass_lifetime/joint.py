#!/usr/bin/env python3
"""Independent-yield extended JJP mass/lifetime fits and bounded closure toys.

This module does not calculate sWeights or efficiency-corrected yields. Lifetime
calibrations use the stored signed transverse beamspot ctau in cm, unchanged.
"""
from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass, field
import itertools
import json
import math
from pathlib import Path

import numpy as np
import ROOT
from ntuple_analyzer.datasets.selected import load_selected
from ntuple_analyzer.mass_lifetime.pdfs import (
    FRACTION_FIELDS, POSITIVE_FIELDS, ROLE_FIELDS, build_jjp_mass_components, build_lifetime_pdfs,
)
from ntuple_analyzer.physics.jjp import OBJECTS as BRANCH_OBJECTS, WINDOWS, valid

OBJECTS = ("jpsi1", "jpsi2", "phi")
MASS_CATEGORIES = ("sss", "ssb", "sbs", "bss", "sbb", "bsb", "bbs", "bbb")
MASS_RANGES = tuple(WINDOWS[obj]["domain"] for obj in BRANCH_OBJECTS)


def _json_safe(value):
    """Keep failed diagnostic outputs valid JSON without disguising convergence."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    return value


def component_table(mode):
    """Each row has an independent extended yield; P/N apply only to sss."""
    mode = str(mode).lower()
    if mode not in ("3d", "5d", "6d"):
        raise ValueError("mode must be 3d, 5d or 6d")
    if mode == "3d":
        return [{"name": c, "mass_category": c, "lifetime_states": []} for c in MASS_CATEGORIES]
    n = 2 if mode == "5d" else 3
    rows = [{"name": "sss_" + "".join(state), "mass_category": "sss", "lifetime_states": list(state)}
            for state in itertools.product("PN", repeat=n)]
    rows.extend({"name": c, "mass_category": c,
                 "lifetime_states": ["genuine_comb" if c[i] == "s" else "fake" for i in range(n)]}
                for c in MASS_CATEGORIES[1:])
    return rows


def synthetic_calibration(prompt_model="double_gaussian"):
    """Deliberately synthetic fixed templates, never a real-data calibration."""
    fields = {}
    for i, obj in enumerate(OBJECTS):
        fields[obj] = {"mean": .0003 * i, "sigma": .006 + .001 * i,
                       "sigma2": .012 + .002 * i, "fraction": .8, "tau": .045 + .015 * i,
                       "comb_mean": -.001, "comb_sigma": .012 + .002 * i,
                       "comb_tau": .07 + .01 * i, "comb_prompt_fraction": .35 + .1 * i,
                       "fake_mean": -.003, "fake_sigma": .022 + .003 * i,
                       "fake_tau": .085 + .01 * i, "fake_positive_fraction": .6}
    return {"schema_version": 1, "synthetic": True,
            "provenance": {"source": "joint_mass_ctau.synthetic_calibration", "purpose": "software closure only"},
            "ctau_range": [-.15, .4], "prompt_model": prompt_model,
            "lifetime": fields, "parameters": {}, "mass_shape": {"fixed": "all"}}


def validate_calibration(calibration, mode, real_data=False):
    if mode == "3d":
        return
    if not isinstance(calibration, dict) or calibration.get("schema_version") != 1:
        raise ValueError("Joint fits require schema_version=1 calibration JSON")
    if not isinstance(calibration.get("synthetic"), bool) or not calibration.get("provenance"):
        raise ValueError("Calibration must identify synthetic status and provenance")
    if real_data and calibration["synthetic"]:
        raise ValueError("Synthetic lifetime calibration is restricted to closure toys")
    if calibration.get("prompt_model") not in ("gaussian", "double_gaussian"):
        raise ValueError("prompt_model must be gaussian or double_gaussian")
    domain = calibration.get("ctau_range", [])
    if len(domain) != 2 or not all(math.isfinite(float(x)) for x in domain) or not domain[0] < 0 < domain[1]:
        raise ValueError("ctau_range must be finite and retain negative and positive ctau")
    required = list(ROLE_FIELDS)
    if calibration["prompt_model"] == "double_gaussian":
        required += ["sigma2", "fraction"]
    for obj in OBJECTS[:2 if mode == "5d" else 3]:
        fields = calibration.get("lifetime", {}).get(obj, {})
        missing = set(required) - set(fields)
        if missing:
            raise ValueError(f"Incomplete {obj} lifetime roles: {sorted(missing)}")
        for name in required:
            value = float(fields[name])
            if not math.isfinite(value):
                raise ValueError(f"Nonfinite calibration {obj}_{name}")
            if name in POSITIVE_FIELDS and value <= 0:
                raise ValueError(f"Calibration {obj}_{name} must be positive")
            if name in FRACTION_FIELDS and not 0 <= value <= 1:
                raise ValueError(f"Calibration {obj}_{name} must be in [0,1]")


@dataclass
class ModelBundle:
    mode: str
    observables: OrderedDict
    model: object
    components: OrderedDict
    yields: OrderedDict
    parameters: dict
    constraints: list
    constraint_specs: list
    calibration: dict
    table: list
    keep: list = field(default_factory=list)
    lifetime_pdfs: dict = field(default_factory=dict)


def build_model(mode="6d", calibration=None, total_events=1000, real_data=False):
    """Build 8, 11 or 15 independent yields without exchange symmetry."""
    mode = str(mode).lower()
    table = component_table(mode)
    calibration = dict(calibration or {})
    validate_calibration(calibration, mode, real_data)
    obs = OrderedDict()
    for obj, domain in zip(OBJECTS, MASS_RANGES):
        obs[obj + "_mass"] = ROOT.RooRealVar(obj + "_mass", obj + " mass [GeV]", *domain)
    nct = 0 if mode == "3d" else 2 if mode == "5d" else 3
    for obj in OBJECTS[:nct]:
        obs[obj + "_ctau"] = ROOT.RooRealVar(obj + "_ctau", obj + " signed beamspot ctau [cm]", *calibration["ctau_range"])
    mass_cfg = dict(calibration.get("mass_shape", {}))
    fixed_all = mass_cfg.get("fixed") == "all"
    if fixed_all:
        mass_cfg.pop("fixed")
    mass = build_jjp_mass_components(OrderedDict(list(obs.items())[:3]), prefix="joint_", shape_config=mass_cfg)
    if fixed_all:
        for var in mass["parameters"].values():
            if hasattr(var, "setConstant"):
                var.setConstant(True)
    parameters = {"mass_" + name: var for name, var in mass["parameters"].items()}
    valid_override_names = {obj + "_" + key for obj in OBJECTS[:nct] for key in calibration.get("lifetime", {}).get(obj, {})}
    unknown_overrides = set(calibration.get("parameters", {})) - valid_override_names
    if unknown_overrides:
        raise ValueError(f"Unknown lifetime parameter overrides: {sorted(unknown_overrides)}")
    keep = list(obs.values()) + mass["keep"]
    constraints, constraint_specs = [], []
    lifetime = [build_lifetime_pdfs(obs[obj + "_ctau"], obj, calibration, parameters, keep, constraints, constraint_specs)
                for obj in OBJECTS[:nct]]
    components, yields = OrderedDict(), OrderedDict()
    for row in table:
        name = row["name"]
        factors = [mass["components"][row["mass_category"]]]
        factors += [lifetime[i][state] for i, state in enumerate(row["lifetime_states"])]
        pdf = ROOT.RooProdPdf("pdf_" + name, "pdf_" + name, ROOT.RooArgSet(*factors))
        components[name] = pdf
        yields[name] = ROOT.RooRealVar("N_" + name, "N_" + name, max(1., total_events / len(table)), 0., max(20., total_events * 2.))
    model = ROOT.RooAddPdf("joint_model", "joint_model", ROOT.RooArgList(*components.values()), ROOT.RooArgList(*yields.values()))
    keep.extend(list(components.values()) + list(yields.values()) + [model])
    return ModelBundle(mode, obs, model, components, yields, parameters, constraints, constraint_specs, calibration, table, keep, dict(zip(OBJECTS[:nct], lifetime)))


def make_dataset(columns, bundle):
    """Select finite fit-domain rows jointly; preserve negative ctau and row order."""
    arrays = {key: np.asarray(columns[key], dtype=float) for key in bundle.observables}
    if len({len(v) for v in arrays.values()}) != 1:
        raise ValueError("Observable arrays must have equal lengths")
    mask = np.ones(len(next(iter(arrays.values()))), dtype=bool)
    excluded_by_observable = {}
    for key, var in bundle.observables.items():
        usable = valid(arrays[key]) if key.endswith("ctau") else np.isfinite(arrays[key])
        in_domain = usable & (arrays[key] >= var.getMin()) & (arrays[key] <= var.getMax())
        excluded_by_observable[key] = {"invalid": int((~usable).sum()), "outside_domain": int((usable & ~in_domain).sum())}
        mask &= in_domain
    selected = {key: value[mask] for key, value in arrays.items()}
    data = ROOT.RooDataSet.from_numpy(selected, ROOT.RooArgSet(*bundle.observables.values()), name="joint_data")
    return data, {"rows_input": len(mask), "rows_selected": int(mask.sum()), "rows_excluded": int((~mask).sum()), "excluded_by_observable": excluded_by_observable,
                  "negative_ctau": {key: int((arr < 0).sum()) for key, arr in selected.items() if key.endswith("ctau")}}


def _fit_options(bundle, jobs=1):
    options = [ROOT.RooFit.Save(True), ROOT.RooFit.Extended(True), ROOT.RooFit.Strategy(1),
               ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.NumCPU(jobs), ROOT.RooFit.Offset(True)]
    if bundle.constraints:
        options.append(ROOT.RooFit.ExternalConstraints(ROOT.RooArgSet(*bundle.constraints)))
    return options


def fit_model(bundle, data, jobs=1):
    if data.isWeighted():
        raise ValueError("This implementation fits unweighted selected candidates only")
    if data.numEntries() <= 0:
        raise ValueError("No events remain inside all fit domains")
    return bundle.model.fitTo(data, *_fit_options(bundle, jobs))


def _var_report(var):
    result = {"value": float(var.getVal()), "constant": bool(var.isConstant())}
    if hasattr(var, "getError"):
        result["error"] = float(var.getError())
    if hasattr(var, "hasMin") and var.hasMin():
        result.update(min=float(var.getMin()), max=float(var.getMax()))
    return result


def profile_yield(bundle, data, result, name=None, points=9):
    """Refit all other free parameters for a finite grid of the selected yield."""
    name = name or ("sss_PPP" if bundle.mode == "6d" else "sss_PP" if bundle.mode == "5d" else "sss")
    target = bundle.yields[name]
    center, error = target.getVal(), target.getError()
    nll_options = [ROOT.RooFit.Extended(True), ROOT.RooFit.Offset(False)]
    if bundle.constraints:
        nll_options.append(ROOT.RooFit.ExternalConstraints(ROOT.RooArgSet(*bundle.constraints)))
    common_nll = bundle.model.createNLL(data, *nll_options)
    baseline_nll = common_nll.getVal()
    parameters = bundle.model.getParameters(data)
    snapshot = parameters.snapshot()
    low, high = max(0., center - 3 * error), min(target.getMax(), center + 3 * error)
    grid = np.unique(np.r_[np.linspace(low, high, points), center])
    rows = []
    for value in grid:
        parameters.assignValueOnly(snapshot)
        target.setVal(float(value))
        target.setConstant(True)
        scan = fit_model(bundle, data)
        rows.append({"yield": float(value), "delta_nll": float(common_nll.getVal() - baseline_nll),
                     "status": int(scan.status()), "covariance_quality": int(scan.covQual()), "edm": float(scan.edm()),
                     "invalid_nll_count": int(scan.numInvalidNLL()),
                     "nuisance_yields_at_boundary": [key for key, var in bundle.yields.items() if key != name and var.getVal() <= .01 * var.getError()]})
    target.setConstant(False)
    parameters.assignValueOnly(snapshot)
    refit_info = None
    if min(row["delta_nll"] for row in rows) < -1e-6:
        refit = fit_model(bundle, data)
        refined_nll = common_nll.getVal()
        improvement = baseline_nll - refined_nll
        for row in rows:
            row["delta_nll"] += improvement
        refit_info = {"status": int(refit.status()), "covariance_quality": int(refit.covQual()),
                      "edm": float(refit.edm()), "baseline_nll_improvement": float(improvement)}
        parameters.assignValueOnly(snapshot)
    ordered = sorted(rows, key=lambda row: row["yield"])
    left = [row for row in ordered if row["yield"] <= center]
    right = [row for row in ordered if row["yield"] >= center]
    def crossing(branch):
        for a, b in zip(branch, branch[1:]):
            if (a["delta_nll"] - .5) * (b["delta_nll"] - .5) <= 0 and a["delta_nll"] != b["delta_nll"]:
                return float(a["yield"] + (.5 - a["delta_nll"]) * (b["yield"] - a["yield"]) / (b["delta_nll"] - a["delta_nll"]))
        return None
    return {"parameter": target.GetName(), "points": rows, "global_refit_if_lower_scan": refit_info,
            "approximate_delta_nll_half_crossings": [crossing(left), crossing(right)],
            "interval_note": "Linear interpolation of a finite grid, diagnostic only; no clipping of negative delta NLL",
            "method": "conditional minimization grid evaluated with one common unoffset NLL"}


def summarize_fit(bundle, data, result, truth=None):
    names = list(bundle.yields)
    floats = result.floatParsFinal()
    idx = {floats.at(i).GetName(): i for i in range(floats.getSize())}
    cov = result.covarianceMatrix()
    yield_cov = [[float(cov[idx[bundle.yields[a].GetName()]][idx[bundle.yields[b].GetName()]]) for b in names] for a in names]
    errors = np.sqrt(np.maximum(0., np.diag(yield_cov)))
    den = np.outer(errors, errors)
    corr = np.divide(yield_cov, den, out=np.zeros_like(den), where=den > 0)
    yields = {name: _var_report(var) for name, var in bundle.yields.items()}
    for name, var in bundle.yields.items():
        yields[name]["at_boundary"] = bool(var.getVal() < max(1e-5, .01 * var.getError()) or var.getMax() - var.getVal() < .01 * var.getError())
        if truth is not None:
            yields[name].update(truth=int(truth[name]), pull=float((var.getVal() - truth[name]) / var.getError()) if var.getError() > 0 else None)
    def grouped(indices):
        indices = list(indices)
        return {"value": float(sum(bundle.yields[names[i]].getVal() for i in indices)),
                "error": float(math.sqrt(max(0., sum(yield_cov[i][j] for i in indices for j in indices)))),
                "components": [names[i] for i in indices]}
    derived = {"all_mass_signal": grouped(i for i, name in enumerate(names) if name.startswith("sss"))}
    if bundle.mode in ("5d", "6d"):
        derived["prompt_jpsi_pair_inclusive_phi_origin"] = grouped(i for i, name in enumerate(names) if name.startswith("sss_PP"))
    if bundle.mode == "6d":
        derived["all_three_prompt"] = grouped([names.index("sss_PPP")])
    integrals = {name: float(pdf.createIntegral(ROOT.RooArgSet(*bundle.observables.values()),
                                      ROOT.RooFit.NormSet(ROOT.RooArgSet(*bundle.observables.values()))).getVal())
                 for name, pdf in bundle.components.items()}
    finite_fit = bool(np.isfinite(yield_cov).all() and all(math.isfinite(var.getVal()) for var in bundle.parameters.values()) and all(math.isfinite(var.getVal()) and math.isfinite(var.getError()) for var in bundle.yields.values()))
    absolute_nll_options = [ROOT.RooFit.Extended(True), ROOT.RooFit.Offset(False)]
    if bundle.constraints:
        absolute_nll_options.append(ROOT.RooFit.ExternalConstraints(ROOT.RooArgSet(*bundle.constraints)))
    absolute_nll = bundle.model.createNLL(data, *absolute_nll_options).getVal()
    return {"schema_version": 1, "mode": bundle.mode, "fit_type": "extended unweighted",
            "status": int(result.status()), "covariance_quality": int(result.covQual()), "edm": float(result.edm()),
            "minimum_nll": float(result.minNll()), "absolute_nll": float(absolute_nll), "minimum_nll_note": "RooFit offset may differ across separate fit calls; compare absolute_nll only", "invalid_nll_count": int(result.numInvalidNLL()),
            "entries": int(data.numEntries()), "sum_component_yields": float(sum(v.getVal() for v in bundle.yields.values())),
            "component_table": bundle.table, "yields": yields, "derived_yields_with_full_covariance": derived, "yield_order": names,
            "yield_covariance": yield_cov, "yield_correlation": corr.tolist(),
            "parameters": {name: _var_report(var) for name, var in bundle.parameters.items()},
            "floating_parameter_order": [floats.at(i).GetName() for i in range(floats.getSize())],
            "floating_parameter_covariance": [[float(cov[i][j]) for j in range(floats.getSize())] for i in range(floats.getSize())],
            "component_normalization_integrals": integrals, "constraints": bundle.constraint_specs,
            "calibration": bundle.calibration, "fit_domains": {k: [v.getMin(), v.getMax()] for k, v in bundle.observables.items()},
            "convergence_criteria": {"status": 0, "minimum_covariance_quality": 2, "maximum_edm": .001, "no_yield_boundaries": True, "finite_parameters_and_covariance": True},
            "convergence_passed": bool(finite_fit and result.status() == 0 and result.covQual() >= 2 and math.isfinite(result.edm()) and result.edm() < .001 and all(not v["at_boundary"] for v in yields.values())),
            "signal_yield_semantics": "5D sss_PP is prompt Jpsi pair inclusive in phi origin (PPP+PPN); 6D sss_PPP is all three prompt",
            "sum_mass_signal_yields": float(sum(var.getVal() for name, var in bundle.yields.items() if name.startswith("sss"))),
            "physics_result_accepted": False,
            "physics_result_note": "Diagnostic fit only; calibration, factorization and control validation require analysis review."}


def projection_data(bundle, data, bins=50):
    """Extract the RooFit projections used by the standard fit figures."""
    arrays = {}

    def points(graph):
        return np.array([(graph.GetPointX(i), graph.GetPointY(i))
                         for i in range(graph.GetN())]).T

    for key, obs in bundle.observables.items():
        frame = obs.frame(ROOT.RooFit.Bins(bins))
        data.plotOn(frame, ROOT.RooFit.Name("data_points"))
        bundle.model.plotOn(frame, ROOT.RooFit.Name("model_curve"), ROOT.RooFit.Precision(1e-5))
        hist, curve = frame.findObject("data_points"), frame.findObject("model_curve")
        x, y = points(hist)
        err = np.array([hist.GetErrorY(i) for i in range(hist.GetN())])
        pred = np.array([curve.interpolate(float(value)) for value in x])
        arrays[key + "/observed"] = np.vstack((x, y,
            [hist.GetErrorYlow(i) for i in range(hist.GetN())],
            [hist.GetErrorYhigh(i) for i in range(hist.GetN())]))
        arrays[key + "/model"] = points(curve)
        arrays[key + "/residual"] = y - pred
        arrays[key + "/pull"] = np.divide(y - pred, err, out=np.zeros_like(y), where=err > 0)
        for name, pdf in bundle.components.items():
            curve_name = "curve_" + name
            bundle.model.plotOn(frame, ROOT.RooFit.Components(pdf.GetName()),
                                ROOT.RooFit.Name(curve_name), ROOT.RooFit.Precision(1e-4))
            arrays[key + "/components/" + name] = points(frame.findObject(curve_name))
    return arrays


def save_fit_products(output_dir, report, curves):
    """Persist JSON diagnostics and numeric projections for independent rendering."""
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    (output / "fit_result.json").write_text(
        json.dumps(_json_safe(report), indent=2, allow_nan=False) + "\n")
    np.savez_compressed(output / "curves.npz", **curves)


def plot_projections(bundle, data, output_dir, bins=50):
    """Compatibility interface for callers with an in-memory model."""
    from ntuple_analyzer.mass_lifetime.views import render_joint_projections

    domains = {key: [obs.getMin(), obs.getMax()] for key, obs in bundle.observables.items()}
    return render_joint_projections(domains, bundle.table, projection_data(bundle, data, bins),
                                    Path(output_dir))


def load_joint_columns(path, tree_name="selected", max_entries=None, jpsi_order="pt",
                       mode="6d", extra_columns=()):
    fields = ["mass"]
    if mode != "3d":
        fields.append("ctau")
    ctau_objects = BRANCH_OBJECTS[:2] if mode == "5d" else BRANCH_OBJECTS
    arrays, metadata = load_selected(
        path, tree_name=tree_name, max_entries=max_entries, jpsi_order=jpsi_order,
        extra_columns=extra_columns,
        columns=tuple(branch + "_" + field for branch in BRANCH_OBJECTS
                      for field in fields if field != "ctau" or branch in ctau_objects),
    )
    columns = {obj + "_" + field: arrays[branch + "_" + field]
               for obj, branch in zip(OBJECTS, BRANCH_OBJECTS)
               for field in fields if field != "ctau" or branch in ctau_objects}
    columns.update({key: arrays[key] for key in extra_columns})
    metadata.update(input_path=str(Path(path).resolve()), tree=tree_name)
    return columns, metadata




def compare_legacy_mass(bundle, data, new_report):
    """Fit the unchanged mass baseline on precisely the same scalar rows."""
    if bundle.mode != "3d":
        raise ValueError("Legacy comparison is mass-only")
    from scripts.kinematics.fit_splot import build_jjp_model
    model, observables, yields, _, keep = build_jjp_model(data.numEntries())
    values = data.to_numpy()
    columns = {legacy_key: values[new_key] for legacy_key, new_key in zip(observables, bundle.observables)}
    legacy_data = ROOT.RooDataSet.from_numpy(columns, ROOT.RooArgSet(*observables.values()), name="legacy_same_rows")
    fit = model.fitTo(legacy_data, ROOT.RooFit.Save(), ROOT.RooFit.Extended(True), ROOT.RooFit.Strategy(1), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.Offset(True))
    absolute = model.createNLL(legacy_data, ROOT.RooFit.Extended(True), ROOT.RooFit.Offset(False)).getVal()
    return {"entries": legacy_data.numEntries(), "status": int(fit.status()), "covariance_quality": int(fit.covQual()),
            "edm": float(fit.edm()), "absolute_nll": float(absolute),
            "yields": {key: _var_report(value) for key, value in yields.items()},
            "new_minus_legacy_absolute_nll": float(new_report["absolute_nll"] - absolute),
            "new_minus_legacy_sss": float(bundle.yields["sss"].getVal() - yields["yield_sss"].getVal()),
            "note": "Same scalar rows and mass windows; independent minimizations with distinct yield initialization."}


def fit_joint(columns, *, mode="6d", scope="inclusive", calibration=None, jobs=1,
              real_data=False, parameter_treatments=None, profile=False, projection_bins=50):
    """Fit observable arrays or a mapping of category labels to observable arrays.

    Returns the numerical report and the array payload for save_fit_products.
    """
    from . import categories

    if scope == "simultaneous":
        if profile:
            raise ValueError("Use inclusive or independent fits for yield profiles")
        return categories.fit_simultaneous_categories(
            columns, mode, calibration, parameter_treatments, jobs, real_data,
            projection_bins=projection_bins)
    if scope not in ("inclusive", "independent"):
        raise ValueError(f"Unknown joint fit scope: {scope}")
    if parameter_treatments:
        raise ValueError("Parameter sharing policies apply to simultaneous fits; use calibration for independent shapes")

    def fit_one(fields):
        bundle = build_model(mode, calibration, len(fields["jpsi1_mass"]), real_data)
        data, selection = make_dataset(fields, bundle)
        result = fit_model(bundle, data, jobs)
        report = summarize_fit(bundle, data, result)
        report["selection"] = selection
        if profile:
            report["prompt_yield_profile"] = profile_yield(bundle, data, result)
        return report, projection_data(bundle, data, projection_bins)

    if scope == "inclusive":
        return fit_one(columns)
    groups = categories._categories(columns)
    reports, curves = {}, {}
    for index, (label, fields) in enumerate(groups.items()):
        reports[label], saved = fit_one(fields)
        curves.update({f"category_{index}/{key}": value for key, value in saved.items()})
    return {
        "schema_version": 1, "mode": mode, "fit_scope": scope, "categories": list(groups),
        "category_results": reports, "entries": sum(row["entries"] for row in reports.values()),
        "convergence_passed": all(row["convergence_passed"] for row in reports.values()),
    }, curves
