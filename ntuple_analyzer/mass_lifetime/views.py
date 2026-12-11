"""Render fit products using only saved numerical data."""

import json
from pathlib import Path

import numpy as np


def render_joint_projections(domains, components, arrays, output, *,
                             caption="Work In Progress", dpi=120, prefix=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep

    hep.style.use(hep.style.CMS)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    figures = []
    for key, domain in domains.items():
        lookup = prefix + key
        x, y, low, high = arrays[lookup + "/observed"]
        fig, (ax, pull) = plt.subplots(2, 1, figsize=(8, 8), sharex=True,
                                      gridspec_kw={"height_ratios": [3, 1]})
        fig.subplots_adjust(left=.15, right=.96, bottom=.12, top=.86, hspace=.06)
        ax.errorbar(x, y, yerr=[low, high], fmt="o", ms=3, color="black",
                    label="Unweighted candidates")
        ax.plot(*arrays[lookup + "/model"], color="tab:blue", label="Extended model")
        for row in components:
            name = row["name"]
            ax.plot(*arrays[lookup + "/components/" + name], lw=.8, alpha=.65, label=name)
        hep.cms.label(caption, data=True, ax=ax, loc=0)
        ax.set_ylabel("Candidates / bin")
        ax.set_xlim(*domain)
        ax.set_ylim(bottom=0)
        ax.legend(fontsize=8, ncol=2, loc="upper right")
        pull.plot(x, arrays[lookup + "/pull"], "o", ms=3, color="black")
        pull.axhline(0, color="gray", lw=1)
        pull.set_ylabel("Pull", fontsize=16)
        obj, observable = key.split("_", 1)
        axis = "mass [GeV]" if observable == "mass" else "signed beamspot ctau [cm]"
        pull.set_xlabel(f"{obj} {axis}")
        path = output / (key + ".png")
        fig.savefig(path, dpi=dpi)
        plt.close(fig)
        figures.append(path)
    return figures


def replot_joint(input_dir, output_dir, **options):
    """Recreate inclusive or category figures without importing ROOT."""
    source, output = Path(input_dir), Path(output_dir)
    report = json.loads((source / "fit_result.json").read_text())
    with np.load(source / "curves.npz", allow_pickle=False) as arrays:
        if report.get("fit_scope", "inclusive") == "inclusive":
            return render_joint_projections(report["fit_domains"], report["component_table"],
                                            arrays, output, **options)
        figures = []
        for index, label in enumerate(report["categories"]):
            category = report["category_results"][label]
            folder = f"category_{index}"
            figures.extend(render_joint_projections(
                category["fit_domains"], category["component_table"], arrays, output / folder,
                prefix=folder + "/", **options))
        return figures


def replot_binned_mass(kind, source, output, *, caption="Work In Progress"):
    """Render one mass extraction from its saved summary and bootstrap if used."""
    source, output = Path(source), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    if kind == "jpsi_analytic":
        from scripts.jjp_ctau.studies.jpsi_mass_ctau import render

        with np.load(source / "bootstrap.npz", allow_pickle=False) as arrays:
            render(output, json.loads((source / "fit_summary.json").read_text()), arrays["yields"],
                   caption=caption)
    elif kind == "phi_independent":
        from scripts.jjp_ctau.mass.independent_shapes import render_plots, write_summary

        result = json.loads((source / "fit_summary.json").read_text())
        write_summary(result, render_plots(result, output, caption=caption), output)
    else:
        from scripts.jjp_ctau.mass.shared_shapes import plot_yields

        plot_yields(json.loads((source / "yields.json").read_text()), output, caption)


def replot_lifetime(source, output, *, caption="Work In Progress"):
    """Render the lifetime fits stored in a shared-shape lifetime product."""
    from scripts.jjp_ctau.lifetime.fit import plots

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    summary = json.loads(Path(source).read_text())
    for obj, row in summary["objects"].items():
        plots(obj, np.asarray(row["edges_cm"]), np.asarray(row["signal_yields"]),
              np.asarray(row["signal_yield_covariance"]), row["fits"], output, caption=caption)
