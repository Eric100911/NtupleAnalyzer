"""Finite-domain generation and paired JJP closure experiments."""
import math

import numpy as np
import ROOT

from .joint import build_model, fit_model, make_dataset, summarize_fit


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
