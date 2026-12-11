#!/usr/bin/env python3
"""Fit the extended 3D, 5D or 6D JJP likelihood."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import ROOT

from ntuple_analyzer.mass_lifetime.joint import (
    BRANCH_OBJECTS, MASS_CATEGORIES, MASS_RANGES, OBJECTS, ModelBundle, _json_safe,
    build_model, compare_legacy_mass, component_table, fit_model, make_dataset,
    load_joint_columns as _load_real, plot_projections, profile_yield, projection_data,
    save_fit_products, summarize_fit, synthetic_calibration, validate_calibration,
)
from ntuple_analyzer.mass_lifetime.pdfs import build_lifetime_pdfs as _lifetime_pdfs
from ntuple_analyzer.mass_lifetime.toys import compare_modes, generate_toy, run_ensemble
from ntuple_analyzer.mass_lifetime.views import replot_joint
from scripts.jjp_ctau.config import parse_options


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
        columns, source = _load_real(args.input, args.tree, args.max_entries, args.jpsi_order, args.mode)
        n = len(columns["jpsi1_mass"])
    bundle = build_model(args.mode, calibration, total_events=n, real_data=bool(args.input))
    truth = None
    if args.toy:
        counts = json.loads(args.toy_counts.read_text()) if args.toy_counts else None
        data, truth = generate_toy(bundle, counts, args.seed, args.poisson)
        selection = {"rows_selected": int(data.numEntries()), "generation": "Poisson component counts" if args.poisson else "exact component counts", "normalized_finite_domains": True}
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
    save_fit_products(args.output_dir, report, projection_data(bundle, data))
    if not args.skip_plots:
        replot_joint(args.output_dir, args.output_dir)
    print(json.dumps({"output": str(args.output_dir), "status": report["status"], "covariance_quality": report["covariance_quality"], "edm": report["edm"], "entries": report["entries"], "sum_yields": report["sum_component_yields"]}))
    return 0 if report["convergence_passed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
