#!/usr/bin/env python3
"""Independent-yield extended JJP mass/lifetime fits and bounded closure toys.

This module does not calculate sWeights or efficiency-corrected yields. Lifetime
calibrations use the stored signed transverse beamspot ctau in cm, unchanged.
"""
from __future__ import annotations

import argparse
from scripts.jjp_ctau.config import parse_options
from collections import OrderedDict
from dataclasses import dataclass, field
import itertools
import json
import math
from pathlib import Path
import sys

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import numpy as np
import ROOT
from scripts.kinematics.fit_splot import build_jjp_mass_components

OBJECTS = ("jpsi1", "jpsi2", "phi")
BRANCH_OBJECTS = ("Jpsi_1", "Jpsi_2", "Phi")
MASS_CATEGORIES = ("sss", "ssb", "sbs", "bss", "sbb", "bsb", "bbs", "bbb")
MASS_RANGES = ((2.9, 3.3), (2.9, 3.3), (.99, 1.07))
ROLE_FIELDS = ("mean", "sigma", "tau", "comb_mean", "comb_sigma", "comb_tau",
               "comb_prompt_fraction", "fake_mean", "fake_sigma", "fake_tau", "fake_positive_fraction")
POSITIVE_FIELDS = ("sigma", "sigma2", "tau", "comb_sigma", "comb_tau", "fake_sigma", "fake_tau")
FRACTION_FIELDS = ("fraction", "comb_prompt_fraction", "fake_positive_fraction")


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


def _parameter(name, value, calibration, keep, constraints, constraint_specs):
    spec = calibration.get("parameters", {}).get(name, {})
    value = float(spec.get("value", value))
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite {name}")
    field = name.split("_", 1)[1]
    if field in POSITIVE_FIELDS and value <= 0:
        raise ValueError(f"Invalid positive parameter {name}")
    if field in FRACTION_FIELDS and not 0 <= value <= 1:
        raise ValueError(f"Invalid fraction parameter {name}")
    free = spec.get("fixed") is False or "constraint_sigma" in spec
    if free:
        if "min" not in spec or "max" not in spec:
            raise ValueError(f"Floating/constrained {name} requires explicit min/max")
        low, high = float(spec["min"]), float(spec["max"])
        if not low < value < high:
            raise ValueError(f"Initial {name} must be strictly within bounds")
        if field in POSITIVE_FIELDS and low <= 0:
            raise ValueError(f"Floating positive {name} requires strictly positive lower bound")
        if field in FRACTION_FIELDS and (low < 0 or high > 1):
            raise ValueError(f"Floating fraction {name} bounds must be within [0,1]")
        var = ROOT.RooRealVar(name, name, value, low, high)
    else:
        var = ROOT.RooRealVar(name, name, value)
        var.setConstant(True)
    keep.append(var)
    if "constraint_sigma" in spec:
        sigma = float(spec["constraint_sigma"])
        if not math.isfinite(sigma) or sigma <= 0:
            raise ValueError(f"Constraint uncertainty for {name} must be positive")
        center = ROOT.RooConstVar(name + "_constraint_center", "", value)
        width = ROOT.RooConstVar(name + "_constraint_width", "", sigma)
        pdf = ROOT.RooGaussian(name + "_constraint", "", var, center, width)
        constraints.append(pdf)
        constraint_specs.append({"parameter": name, "center": value, "sigma": sigma,
                                 "provenance": spec.get("provenance", calibration["provenance"])})
        keep.extend([center, width, pdf])
    return var


def _lifetime_pdfs(obs, obj, calibration, parameters, keep, constraints, constraint_specs):
    fields = calibration["lifetime"][obj]
    p = {}
    for key, value in fields.items():
        if key not in set(ROLE_FIELDS) | {"sigma2", "fraction"}:
            continue
        name = obj + "_" + key
        p[key] = _parameter(name, value, calibration, keep, constraints, constraint_specs)
        parameters[name] = p[key]
    def gaussian(name, mean, sigma):
        pdf = ROOT.RooGaussian(obj + "_" + name, "", obs, mean, sigma)
        keep.append(pdf)
        return pdf
    prompt = gaussian("prompt_core", p["mean"], p["sigma"])
    if calibration["prompt_model"] == "double_gaussian":
        tail = gaussian("prompt_tail", p["mean"], p["sigma2"])
        prompt = ROOT.RooAddPdf(obj + "_prompt", "", ROOT.RooArgList(prompt, tail), ROOT.RooArgList(p["fraction"]))
        keep.append(prompt)
    def decay(name, mean, sigma, tau, side=ROOT.RooDecay.SingleSided):
        resolution = ROOT.RooGaussModel(obj + "_" + name + "_resolution", "", obs, mean, sigma)
        pdf = ROOT.RooDecay(obj + "_" + name, "", obs, tau, resolution, side)
        keep.extend([resolution, pdf])
        return pdf
    nonprompt = decay("nonprompt_core", p["mean"], p["sigma"], p["tau"])
    if calibration["prompt_model"] == "double_gaussian":
        tail = decay("nonprompt_tail", p["mean"], p["sigma2"], p["tau"])
        nonprompt = ROOT.RooAddPdf(obj + "_nonprompt", "", ROOT.RooArgList(nonprompt, tail), ROOT.RooArgList(p["fraction"]))
        keep.append(nonprompt)
    comb_prompt = gaussian("comb_prompt", p["comb_mean"], p["comb_sigma"])
    comb_nonprompt = decay("comb_nonprompt", p["comb_mean"], p["comb_sigma"], p["comb_tau"])
    genuine = ROOT.RooAddPdf(obj + "_genuine_comb", "", ROOT.RooArgList(comb_prompt, comb_nonprompt),
                            ROOT.RooArgList(p["comb_prompt_fraction"]))
    fake_pos = decay("fake_positive", p["fake_mean"], p["fake_sigma"], p["fake_tau"])
    fake_neg = decay("fake_negative", p["fake_mean"], p["fake_sigma"], p["fake_tau"], ROOT.RooDecay.Flipped)
    fake = ROOT.RooAddPdf(obj + "_fake", "", ROOT.RooArgList(fake_pos, fake_neg), ROOT.RooArgList(p["fake_positive_fraction"]))
    keep.extend([genuine, fake])
    return {"P": prompt, "N": nonprompt, "genuine_comb": genuine, "fake": fake}


def build_model(mode="6d", calibration=None, total_events=1000, real_data=False):
    """Build 8, 11 or 15 independent yields without exchange symmetry."""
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
    lifetime = [_lifetime_pdfs(obs[obj + "_ctau"], obj, calibration, parameters, keep, constraints, constraint_specs)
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
    from scripts.jjp_ctau.studies.raw import valid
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


def generate_toy(bundle, counts=None, seed=20261119, poisson=False):
    """Generate normalized finite-domain PDFs, with optional extended Poisson counts."""
    ROOT.RooRandom.randomGenerator().SetSeed(seed)
    names = list(bundle.components)
    if counts is None:
        counts = {key: (500 if key.startswith("sss") else 240 + 25 * i) for i, key in enumerate(names)}
    if set(counts) != set(names) or any(int(v) != v or v <= 0 for v in counts.values()):
        raise ValueError("Toy counts must provide positive integer populations for every component")
    counts = {key: int(np.random.default_rng(seed + i).poisson(value)) if poisson else int(value)
              for i, (key, value) in enumerate(counts.items())}
    obsset = ROOT.RooArgSet(*bundle.observables.values())
    data = None
    for key in names:
        if counts[key] == 0:
            continue
        part = bundle.components[key].generate(obsset, int(counts[key]))
        if data is None:
            data = part.Clone("joint_data")
        else:
            data.append(part)
    if data is None:
        raise ValueError("Poisson toy generated no events")
    return data, dict(counts)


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


def plot_projections(bundle, data, output_dir, bins=50):
    """RooFit normalized projections with mplhep as the CMS-label owner."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    for key, obs in bundle.observables.items():
        frame = obs.frame(ROOT.RooFit.Bins(bins))
        data.plotOn(frame, ROOT.RooFit.Name("data_points"))
        bundle.model.plotOn(frame, ROOT.RooFit.Name("model_curve"), ROOT.RooFit.Precision(1e-5))
        hist, curve = frame.findObject("data_points"), frame.findObject("model_curve")
        x = np.array([hist.GetPointX(i) for i in range(hist.GetN())])
        y = np.array([hist.GetPointY(i) for i in range(hist.GetN())])
        err = np.array([hist.GetErrorY(i) for i in range(hist.GetN())])
        xx = np.array([curve.GetPointX(i) for i in range(curve.GetN())])
        yy = np.array([curve.GetPointY(i) for i in range(curve.GetN())])
        fig, (ax, pull) = plt.subplots(2, 1, figsize=(8, 8), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
        fig.subplots_adjust(left=.15, right=.96, bottom=.12, top=.86, hspace=.06)
        ax.errorbar(x, y, yerr=err, fmt="o", ms=3, color="black", label="Unweighted candidates")
        ax.plot(xx, yy, color="tab:blue", label="Extended model")
        # Each component curve includes its fitted extended fraction.
        for i, (name, pdf) in enumerate(bundle.components.items()):
            curve_name = "curve_" + name
            bundle.model.plotOn(frame, ROOT.RooFit.Components(pdf.GetName()), ROOT.RooFit.Name(curve_name), ROOT.RooFit.Precision(1e-4))
            part = frame.findObject(curve_name)
            ax.plot([part.GetPointX(j) for j in range(part.GetN())], [part.GetPointY(j) for j in range(part.GetN())],
                    lw=.8, alpha=.65, label=name)
        hep.cms.label("Work In Progress", data=True, ax=ax, loc=0)
        ax.set_ylabel("Candidates / bin")
        ax.set_xlim(obs.getMin(), obs.getMax())
        ax.set_ylim(bottom=0)
        ax.legend(fontsize=8, ncol=2, loc="upper right")
        pred = np.array([curve.interpolate(float(v)) for v in x])
        pull.plot(x, np.divide(y - pred, err, out=np.zeros_like(y), where=err > 0), "o", ms=3, color="black")
        pull.axhline(0, color="gray", lw=1)
        pull.set_ylabel("Pull", fontsize=16)
        pull.set_xlabel(obs.GetTitle())
        fig.savefig(Path(output_dir) / (key + ".png"), dpi=120)
        plt.close(fig)



def run_ensemble(mode, calibration, trials=3, seed=20261119, counts=None):
    """Finite smoke ensemble; its uncertainty is reported, never production validation."""
    rows = []
    for trial in range(trials):
        bundle = build_model(mode, calibration, total_events=10000)
        means = counts or {key: 500 if key.startswith("sss") else 400 + 20 * i for i, key in enumerate(bundle.yields)}
        data, realized = generate_toy(bundle, means, seed + trial, poisson=True)
        result = fit_model(bundle, data)
        report = summarize_fit(bundle, data, result, means)
        rows.append({"seed": seed + trial, "status": report["status"], "covariance_quality": report["covariance_quality"],
                     "edm": report["edm"], "convergence_passed": report["convergence_passed"],
                     "realized_counts": realized, "expected_counts": means,
                     "yields": report["yields"]})
    names = list(rows[0]["yields"])
    aggregate = {}
    for name in names:
        values = np.array([row["yields"][name]["pull"] for row in rows], dtype=float)
        width = float(values.std(ddof=1)) if trials > 1 else None
        accepted = np.array([row["yields"][name]["pull"] for row in rows if row["convergence_passed"]], dtype=float)
        aggregate[name] = {"all_fits_included": True, "accepted_trials": len(accepted),
                           "accepted_pull_mean": float(accepted.mean()) if len(accepted) else None,
                           "accepted_pull_width": float(accepted.std(ddof=1)) if len(accepted) > 1 else None,
                           "pull_mean": float(values.mean()), "pull_width": width,
                           "mean_standard_error": width / math.sqrt(trials) if width is not None else None,
                           "trials": trials}
    return {"mode": mode, "trials": rows, "aggregate": aggregate, "poisson_fluctuated_counts": True,
            "interpretation": "Bounded software smoke ensemble; too few trials to validate coverage or production bias."}


def _load_real(path, tree_name, max_entries=None, jpsi_order="pt"):
    from scripts.jjp_ctau.studies.raw import load_selected
    arrays, metadata = load_selected(path, tree_name=tree_name, max_entries=max_entries, jpsi_order=jpsi_order)
    columns = {obj + "_" + field: arrays[branch + "_" + field]
               for obj, branch in zip(OBJECTS, BRANCH_OBJECTS) for field in ("mass", "ctau", "ctauErr")}
    metadata.update(input_path=str(Path(path).resolve()), tree=tree_name)
    return columns, metadata




def compare_modes(calibration, seed=20261119, counts=None):
    """Fit 5D and 6D to the same 6D finite-domain synthetic population."""
    six = build_model("6d", calibration, total_events=10000)
    data6, truth6 = generate_toy(six, counts, seed)
    result6 = fit_model(six, data6)
    report6 = summarize_fit(six, data6, result6, truth6)
    five = build_model("5d", calibration, total_events=data6.numEntries())
    data5, selection = make_dataset(data6.to_numpy(), five)
    truth5 = {key: sum(value for name, value in truth6.items() if name.startswith(key)) if key.startswith("sss_") else truth6[key]
              for key in five.yields}
    result5 = fit_model(five, data5)
    report5 = summarize_fit(five, data5, result5, truth5)
    return {"population": "One 6D toy already selected within all three ctau domains; 5D drops phi ctau from likelihood only", "seed": seed,
            "five_dimensional": report5, "six_dimensional": report6, "selection5d": selection,
            "prompt_pair_5d": report5["derived_yields_with_full_covariance"]["prompt_jpsi_pair_inclusive_phi_origin"],
            "prompt_pair_6d": report6["derived_yields_with_full_covariance"]["prompt_jpsi_pair_inclusive_phi_origin"],
            "all_three_prompt_6d": report6["derived_yields_with_full_covariance"]["all_three_prompt"],
            "interpretation": "Paired same-event fits are correlated; no independent-error difference significance is computed. Synthetic-model information comparison only."}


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


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("3d", "5d", "6d"), default="6d")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--toy", action="store_true")
    source.add_argument("--input", type=Path)
    parser.add_argument("--tree", default="selected", help="Legacy selected tree or explicit TPS tree")
    parser.add_argument("--calibration", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=20261119)
    parser.add_argument("--toy-counts", type=Path, help="JSON component-name to exact integer count")
    parser.add_argument("--max-entries", type=int)
    parser.add_argument("--jpsi-order", choices=("pt", "stored"), default="pt")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--skip-plots", action="store_true")
    parser.add_argument("--profile", action="store_true")
    parser.add_argument("--compare-modes", action="store_true", help="Fit paired 5D and 6D on one finite-domain 6D toy")
    parser.add_argument("--compare-legacy", action="store_true", help="Refit existing 3D builder on identical rows without sWeights")
    parser.add_argument("--poisson", action="store_true", help="Fluctuate toy component counts for an extended toy")
    parser.add_argument("--ensemble", type=int, default=0, help="Run this many Poisson closure trials instead of one fit")
    parser.add_argument("--controls-reviewed", action="store_true", help="Explicit acknowledgement of external calibration/control review for real joint fits")
    return parse_options(parser, argv)


def main(argv=None):
    args = parse_args(argv)
    if args.output_dir.exists():
        raise FileExistsError(f"Use a fresh output directory: {args.output_dir}")
    calibration = json.loads(args.calibration.read_text()) if args.calibration else synthetic_calibration() if args.toy else {}
    if args.input and args.mode != "3d" and not args.controls_reviewed:
        raise ValueError("Real joint fits require --controls-reviewed after raw/control review and an explicit complete calibration JSON")
    if args.input and args.mode != "3d" and args.calibration is None:
        raise ValueError("Real joint fits require --calibration")
    if args.compare_modes:
        if not args.toy or args.mode != "6d":
            raise ValueError("--compare-modes requires --toy --mode 6d")
        counts = json.loads(args.toy_counts.read_text()) if args.toy_counts else None
        report = compare_modes(calibration, args.seed, counts)
        args.output_dir.mkdir(parents=True)
        (args.output_dir / "paired_modes.json").write_text(json.dumps(_json_safe(report), indent=2, allow_nan=False) + "\n")
        print(json.dumps({key: report[key] for key in ("prompt_pair_5d", "prompt_pair_6d", "all_three_prompt_6d")}))
        return 0 if all(report[key]["convergence_passed"] for key in ("five_dimensional", "six_dimensional")) else 2
    if args.ensemble:
        if not args.toy or args.ensemble < 2:
            raise ValueError("--ensemble requires --toy and at least two trials")
        counts = json.loads(args.toy_counts.read_text()) if args.toy_counts else None
        report = run_ensemble(args.mode, calibration, args.ensemble, args.seed, counts)
        args.output_dir.mkdir(parents=True)
        (args.output_dir / "ensemble.json").write_text(json.dumps(_json_safe(report), indent=2, allow_nan=False) + "\n")
        print(json.dumps({"output": str(args.output_dir), "trials": len(report["trials"]), "converged": sum(row["convergence_passed"] for row in report["trials"])}))
        return 0 if all(row["convergence_passed"] for row in report["trials"]) else 2
    n = 10000
    columns, source = None, {"kind": "synthetic toy", "seed": args.seed}
    if args.input:
        columns, source = _load_real(args.input, args.tree, args.max_entries, args.jpsi_order)
        n = len(columns["jpsi1_mass"])
    bundle = build_model(args.mode, calibration, total_events=n, real_data=bool(args.input))
    truth = None
    if args.toy:
        counts = json.loads(args.toy_counts.read_text()) if args.toy_counts else None
        data, truth = generate_toy(bundle, counts, args.seed, args.poisson)
        selection = {"rows_selected": data.numEntries(), "generation": "Poisson component counts" if args.poisson else "exact component counts", "normalized_finite_domains": True}
    else:
        data, selection = make_dataset(columns, bundle)
    result = fit_model(bundle, data, args.jobs)
    report = summarize_fit(bundle, data, result, truth)
    report.update(source=source, selection=selection, command=sys.argv, ctau_convention="stored signed transverse beamspot ctau [cm], unchanged; no ctauErr conditioning", controls_reviewed=args.controls_reviewed)
    if args.compare_legacy:
        report["legacy_mass_comparison"] = compare_legacy_mass(bundle, data, report)
    args.output_dir.mkdir(parents=True)
    # Save immediately so failures during diagnostics do not hide the fit result.
    (args.output_dir / "fit_result.json").write_text(json.dumps(_json_safe(report), indent=2, allow_nan=False) + "\n")
    (args.output_dir / "calibration.json").write_text(json.dumps(_json_safe(calibration), indent=2, allow_nan=False) + "\n")
    root_file = ROOT.TFile(str(args.output_dir / "fit.root"), "RECREATE")
    result.Write("fit_result")
    data.Write("data")
    root_file.Close()
    if args.profile:
        report["prompt_yield_profile"] = profile_yield(bundle, data, result)
        (args.output_dir / "fit_result.json").write_text(json.dumps(_json_safe(report), indent=2, allow_nan=False) + "\n")
    if not args.skip_plots:
        plot_projections(bundle, data, args.output_dir)
    print(json.dumps({"output": str(args.output_dir), "status": report["status"], "covariance_quality": report["covariance_quality"], "edm": report["edm"], "entries": report["entries"], "sum_yields": report["sum_component_yields"]}))
    return 0 if report["convergence_passed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
