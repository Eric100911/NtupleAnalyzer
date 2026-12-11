"""Binned mass fits for the three reconstructed JJP resonances.

The numerical algorithms remain the established resonance-specific fits. This
module gives them one package interface while keeping their distinct binning,
models, optimization, and output schemas intact.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ntuple_analyzer.physics.jjp import OBJECTS, WINDOWS


def fit_binned_mass(
    resonance: str,
    data: dict[str, np.ndarray],
    output_dir: str | Path,
    *,
    edges: np.ndarray | None = None,
    caption: str = "Work In Progress",
    make_plots: bool = False,
) -> dict:
    """Fit one resonance with shared mass shapes and independent cτ-bin yields.

    ``data`` contains the selected scalar columns ``<object>_mass``,
    ``<object>_ctau``, and ``<object>_ctauErr`` for each resonance. The caller
    controls the selected-event population and may use
    :func:`load_selected_mass_data` to apply the established all-mass domain.
    The saved ``yields.json`` schema matches the existing shared-shape CLI.
    """
    if resonance not in OBJECTS:
        raise ValueError(f"resonance must be one of {OBJECTS}")

    from scripts.jjp_ctau.mass.shared_shapes import DEFAULT_EDGES, run_object
    from scripts.jjp_ctau.binning import resolve_object_edges

    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=False)
    default_edges = np.asarray(DEFAULT_EDGES, dtype=float)
    chosen_edges = default_edges if edges is None else np.asarray(edges, dtype=float)
    object_edges = resolve_object_edges([resonance], default_edges, [
        f"{resonance}=" + ",".join(map(str, chosen_edges))
    ])
    return run_object(
        resonance, data, object_edges[resonance], output, caption,
        make_plots=make_plots,
    )


def load_selected_mass_data(
    input_path: str | Path,
    tree_name: str = "selected",
    max_entries: int | None = None,
    targets: tuple | None = None,
) -> tuple[dict[str, np.ndarray], dict]:
    """Load selected columns and apply the established three-mass fit domains."""
    from ntuple_analyzer.datasets.selected import load_mass_ctau_selected, load_selected

    if targets is None:
        data, metadata = load_mass_ctau_selected(input_path, tree_name, max_entries)
    else:
        columns = [f"{obj}_mass" for obj in OBJECTS]
        columns.extend(f"{obj}_{field}" for obj in targets for field in ("ctau", "ctauErr"))
        data, metadata = load_selected(input_path, tree_name, max_entries, columns=columns)
    population = np.ones(metadata["rows_read"], dtype=bool)
    for resonance in OBJECTS:
        low, high = WINDOWS[resonance]["domain"]
        mass = data[f"{resonance}_mass"]
        population &= np.isfinite(mass) & (mass >= low) & (mass <= high)
    selected = {name: values[population] for name, values in data.items()}
    metadata.update(
        mass_domain_rows=int(population.sum()),
        excluded_mass_domain_rows=int(len(population) - population.sum()),
    )
    return selected, metadata


def fit_phi_independent_shapes(
    baseline_dir: str | Path,
    output_dir: str | Path,
    *,
    make_plots: bool = False,
    published_baseline: str | Path | None = None,
) -> dict:
    """Run the existing independent 22-bin φ RooFit and profile-likelihood fits."""
    from scripts.jjp_ctau.mass.independent_shapes import run_fits, render_plots, write_summary

    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=False)
    result = run_fits(Path(baseline_dir), output)
    if published_baseline is not None:
        result["baseline_directory"] = str(published_baseline)
    (output / "fit_summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    if make_plots:
        figures = render_plots(result, output)
        write_summary(result, figures, output)
    return result


def fit_jpsi_mass_ctau(
    input_path: str | Path,
    output_dir: str | Path,
    *,
    bootstrap_replicas: int = 240,
    workers: int = 10,
    tree_name: str = "selected",
    max_entries: int | None = None,
    make_plots: bool = False,
) -> dict:
    """Fit J/ψ mass spectra and retain the paired leading/subleading bootstrap.

    The stacked spectrum continues to use the same event-level resampling as
    its two constituent slots. The historical JSON/NPZ names and schemas are
    preserved for the lifetime-analysis consumers.
    """
    import ROOT
    from scripts.jjp_ctau.studies.jpsi_mass_ctau import analyze, render

    ROOT.gROOT.SetBatch(True)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=False)
    summary, yields, shapes = analyze(input_path, bootstrap_replicas, workers, tree_name, max_entries)
    (output / "fit_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed(output / "bootstrap.npz", yields=yields, shapes=shapes)
    if make_plots:
        render(output, summary, yields)
    return summary


def run_binned_mass(selected_path, output_dir, *, shared=None, phi_independent=False,
                    phi_baseline=None, jpsi_analytic=None, tree_name="selected", max_entries=None,
                    published_dir=None):
    """Save requested shared RooFit and existing independent mass extractions.

    The analytic J/ψ method fits both slots together and retains their paired
    bootstrap, including the information needed for the stacked lifetime fit.
    """
    from scripts.jjp_ctau.mass.independent_shapes import CTAU_EDGES
    from scripts.jjp_ctau.mass.shared_shapes import run_object, DEFAULT_EDGES
    from scripts.jjp_ctau.binning import resolve_object_edges

    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=False)
    shared = dict(shared or {})
    if phi_independent and phi_baseline is None:
        shared.setdefault("Phi", CTAU_EDGES)
        if shared["Phi"] is None:
            shared["Phi"] = CTAU_EDGES
    results = {}
    if shared:
        data, metadata = load_selected_mass_data(selected_path, tree_name, max_entries, tuple(shared))
        edges = resolve_object_edges(list(shared), np.asarray(DEFAULT_EDGES), [
            name + "=" + ",".join(map(str, values))
            for name, values in shared.items() if values is not None
        ])
        for name in shared:
            results[name] = run_object(name, data, edges[name], output, "Work In Progress",
                                       make_plots=False)
        (output / "selection.json").write_text(json.dumps(metadata, indent=2) + "\n")
    if phi_independent:
        baseline = Path(phi_baseline) if phi_baseline is not None else output / "Phi"
        published_baseline = Path(published_dir) / "Phi" if published_dir and not phi_baseline else None
        results["phi_independent"] = fit_phi_independent_shapes(
            baseline, output / "phi_independent", published_baseline=published_baseline)
    if jpsi_analytic is not None:
        results["jpsi_analytic"] = fit_jpsi_mass_ctau(
            selected_path, output / "jpsi_analytic", tree_name=tree_name, max_entries=max_entries,
            **jpsi_analytic)
    return results
