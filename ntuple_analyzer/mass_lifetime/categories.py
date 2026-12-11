"""Category fits using the inclusive JJP model and per-parameter policies."""

from collections import OrderedDict
from dataclasses import replace
from itertools import combinations
import math

import numpy as np
import ROOT

from ntuple_analyzer.mass_lifetime import joint


def _prepare(columns, mode, calibration, real_data):
    bundle = joint.build_model(mode, calibration, len(next(iter(columns.values()))), real_data)
    data, selection = joint.make_dataset(columns, bundle)
    if not data.numEntries():
        raise ValueError("Category has no rows inside the fit domains")
    return bundle, data, selection


def fit_inclusive(columns, mode="6d", calibration=None, jobs=1, real_data=False):
    """Return the standard fit report and fit-domain selection counts."""
    bundle, data, selection = _prepare(columns, mode, calibration, real_data)
    result = joint.fit_model(bundle, data, jobs)
    return joint.summarize_fit(bundle, data, result), selection


def fit_independent_categories(category_columns, mode="6d", calibration=None,
                               jobs=1, real_data=False):
    """Fit each category with the existing inclusive likelihood."""
    return {label: fit_inclusive(columns, mode, calibration, jobs, real_data)
            for label, columns in _categories(category_columns).items()}


def _categories(category_columns):
    columns = {str(label): values for label, values in category_columns.items()}
    if not columns or len(columns) != len(category_columns):
        raise ValueError("Category labels must be nonempty as a collection and unique as strings")
    return columns


def _policy(source, calibration_policy, treatment):
    policy = dict(calibration_policy)
    policy.update({"treatment": treatment} if isinstance(treatment, str) else treatment)
    policy.setdefault("treatment", "fixed" if source.isConstant() else "independent")
    policy.setdefault("value", float(source.getVal()))
    if policy["treatment"] not in ("fixed", "shared", "independent"):
        raise ValueError(f"Unknown shape parameter treatment: {policy['treatment']}")
    return policy


def _shape_variable(key, prefix, source, policy):
    name = prefix + key
    kind, value = policy["treatment"], float(policy["value"])
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite value for {key}")
    low = policy.get("min", source.getMin() if hasattr(source, "hasMin") and source.hasMin() else None)
    high = policy.get("max", source.getMax() if hasattr(source, "hasMax") and source.hasMax() else None)
    field = key.split("_", 1)[1]
    positive = field in joint.POSITIVE_FIELDS or key in {
        "mass_phi_width", "mass_jpsi_n_l", "mass_jpsi_n_r"
    } or (key.startswith("mass_") and key.endswith("_sigma"))
    fraction = field in joint.FRACTION_FIELDS
    if (positive and value <= 0) or (fraction and not 0 <= value <= 1):
        raise ValueError(f"Invalid calibration value for {key}")
    if kind == "fixed":
        variable = ROOT.RooRealVar(name, name, value)
        variable.setConstant(True)
        return variable
    if low is None or high is None or not float(low) < value < float(high):
        raise ValueError(f"Floating {key} requires value strictly within min/max")
    if (positive and float(low) <= 0) or (fraction and not 0 <= float(low) < float(high) <= 1):
        raise ValueError(f"Invalid calibration bounds for {key}")
    return ROOT.RooRealVar(name, name, value, float(low), float(high))


def _constraint(variable, policy, provenance):
    center = float(policy.get("constraint_center", policy["value"]))
    sigma = float(policy["constraint_sigma"])
    if not math.isfinite(center) or not math.isfinite(sigma) or sigma <= 0:
        raise ValueError(f"Invalid external constraint for {variable.GetName()}")
    name = variable.GetName() + "_constraint"
    mean = ROOT.RooConstVar(name + "_center", "", center)
    width = ROOT.RooConstVar(name + "_width", "", sigma)
    pdf = ROOT.RooGaussian(name, "", variable, mean, width)
    record = {"parameter": variable.GetName(), "center": center, "sigma": sigma,
              "provenance": policy.get("provenance", provenance)}
    return pdf, record, [mean, width, pdf]


def _category_model(base, prefix, observables, treatments, shared, constraints, records, keep):
    unknown = set(treatments) - set(base.parameters)
    if unknown:
        raise ValueError(f"Unknown shape parameter treatments: {sorted(unknown)}")
    replacements = {obs: observables[key] for key, obs in base.observables.items()}
    variables, policies = {}, {}
    for key, source in base.parameters.items():
        policy = _policy(source, base.calibration.get("parameters", {}).get(key, {}),
                         treatments.get(key, {}))
        is_shared = policy["treatment"] == "shared"
        if is_shared and key in shared:
            variable = shared[key]
        else:
            variable = _shape_variable(key, "shared_" if is_shared else prefix, source, policy)
            if is_shared:
                shared[key] = variable
            if not variable.isConstant() and "constraint_sigma" in policy:
                pdf, record, owned = _constraint(variable, policy, base.calibration.get("provenance"))
                constraints.append(pdf)
                records.append(record)
                keep.extend(owned)
        replacements[source] = variables[key] = variable
        policies[key] = policy

    components = OrderedDict()
    for name, pdf in base.components.items():
        customizer = ROOT.RooCustomizer(pdf, prefix + name)
        for old, new in replacements.items():
            if old is not new:
                customizer.replaceArg(old, new)
        components[name] = customizer.build()
        keep.append(customizer)
    yields = OrderedDict()
    for name, source in base.yields.items():
        variable_name = prefix + source.GetName()
        yields[name] = ROOT.RooRealVar(variable_name, variable_name, source.getVal(),
                                       source.getMin(), source.getMax())
    name = prefix + "model"
    model = ROOT.RooAddPdf(name, name, ROOT.RooArgList(*components.values()),
                          ROOT.RooArgList(*yields.values()))
    return replace(base, observables=observables, model=model, components=components,
                   yields=yields, parameters=variables, constraints=[], constraint_specs=[]), policies


def fit_simultaneous_categories(category_columns, mode="6d", calibration=None,
                                parameter_treatments=None, jobs=1, real_data=False,
                                *, projection_bins=None):
    """Fit category-specific yields with one RooSimultaneous likelihood.

    Shape policies are keyed by model parameter name and accept a treatment
    string or a mapping with treatment, value, min, max and constraint options.
    With projection_bins supplied, return the diagnostics and projection arrays.
    """
    groups = _categories(category_columns)
    if len(groups) < 2:
        raise ValueError("Simultaneous fitting requires at least two categories")
    prepared = {label: _prepare(columns, mode, calibration, real_data)
                for label, columns in groups.items()}
    observables = next(iter(prepared.values()))[0].observables
    category = ROOT.RooCategory("fit_category", "fit category")
    simultaneous = ROOT.RooSimultaneous("joint_category_model", "joint category model", category)
    models, selected, policies = {}, {}, {}
    shared, constraints, records, keep = {}, [], [], []
    joined = {key: [] for key in (*observables, "fit_category")}
    for index, (label, (base, data, selection)) in enumerate(prepared.items()):
        state = f"category_{index}"
        category.defineType(state, index)
        models[label], policies[label] = _category_model(
            base, state + "_", observables, parameter_treatments or {},
            shared, constraints, records, keep)
        simultaneous.addPdf(models[label].model, state)
        columns = {str(key): values for key, values in data.to_numpy().items()}
        selected[label], _ = joint.make_dataset(columns, models[label])
        for key in observables:
            joined[key].append(columns[key])
        joined["fit_category"].append(np.full(data.numEntries(), index, dtype=np.int32))
    data = ROOT.RooDataSet.from_numpy({key: np.concatenate(rows) for key, rows in joined.items()},
                                      ROOT.RooArgSet(*observables.values(), category),
                                      name="joint_category_data")
    combined = replace(next(iter(models.values())), model=simultaneous, constraints=constraints)
    result = joint.fit_model(combined, data, jobs)
    category_results, curves = {}, {}
    for index, (label, bundle) in enumerate(models.items()):
        report = joint.summarize_fit(bundle, selected[label], result)
        # These diagnostics describe the simultaneous minimization; the local
        # absolute NLL is evaluated on this category without external terms.
        report["selection"] = prepared[label][2]
        category_results[label] = report
        if projection_bins is not None:
            curves.update({f"category_{index}/{key}": value for key, value in
                           joint.projection_data(bundle, selected[label], projection_bins).items()})

    first = next(iter(category_results.values()))
    order, covariance = first["floating_parameter_order"], first["floating_parameter_covariance"]
    index_of = {key: i for i, key in enumerate(order)}
    cross = {}
    for first_label, second_label in combinations(groups, 2):
        for first_name, first_var in models[first_label].yields.items():
            if not first_name.startswith("sss"):
                continue
            for second_name, second_var in models[second_label].yields.items():
                if second_name.startswith("sss"):
                    cross[f"{first_label}:{first_name}|{second_label}:{second_name}"] = (
                        covariance[index_of[first_var.GetName()]][index_of[second_var.GetName()]])
    summary = {
        "schema_version": 1, "mode": mode, "fit_scope": "simultaneous",
        "fit_type": "extended unweighted simultaneous categories", "categories": list(groups),
        "entries": data.numEntries(), "selection": {key: row[2] for key, row in prepared.items()},
        "status": int(result.status()), "covariance_quality": int(result.covQual()),
        "edm": float(result.edm()), "minimum_nll": float(result.minNll()),
        "invalid_nll_count": int(result.numInvalidNLL()),
        "category_results": category_results,
        "category_yields": {label: row["yields"] for label, row in category_results.items()},
        "parameters": {label: row["parameters"] for label, row in category_results.items()},
        "parameter_treatments": policies, "constraints": records,
        "floating_parameter_order": order, "floating_parameter_covariance": covariance,
        "cross_category_signal_yield_covariance": cross,
        "convergence_passed": all(row["convergence_passed"] for row in category_results.values()),
    }
    return summary if projection_bins is None else (summary, curves)
