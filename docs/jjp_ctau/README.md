# JJP mass–lifetime analysis

The workflow fits selected J/ψ + J/ψ + φ candidates. The nominal
all-prompt yield is `sss_PPP` from the 6D fit. The 3D `sss` yield is inclusive
in lifetime, and the 5D `sss_PP` yield requires two prompt J/ψ mesons and is
inclusive in φ origin. The single-resonance extractions provide inputs for
one-dimensional lifetime studies.

## Selected events

Configure `inputs.selected_data` with the path to an existing scalar ROOT
sample and its tree name (default `selected`). The shared reader accepts
`sel_`-prefixed and unprefixed observable branches. It loads only the
columns requested by each fit and orders the J/ψ slots by stored pT, keeping
their paired observables together. Equal pT retains stored order.

For raw input, configure `inputs.raw_data` and `inputs.data_selection_manifest`
so the workflow runs `select`. The selector uses the existing best-candidate
algorithm on `X_data` or `mkcands/X_data`. It writes the selected event identity,
candidate index, `jpsi_swapped`, and `mass`, `pt`, `px`, `py`, `pz`, `ctau`,
and `ctauErr` for each resonance. The decay lengths are signed transverse
beamspot cτ in cm.

All fits apply the three mass domains. Binned mass fits also apply the target
resonance's signed-cτ binning. The 3D fit uses masses, the 5D fit adds the two
J/ψ decay lengths, and the 6D fit also adds the φ decay length. The 5D and 6D
fits apply the calibration's lifetime domain to the included resonances.
The current joint likelihood does not condition on `ctauErr`.

## Run with Make

Copy the [example configuration](../../configs/analysis/jjp_mass_lifetime.example.yaml)
and set the selected input and run directory. Paths are relative to the
configuration file. From the repository root, run:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh
config=/path/to/analysis.yaml
python3 -m ntuple_analyzer --config "$config" plan --target mass-lifetime-plots
make CONFIG="$config" JOBS=2 mass-lifetime-plots
```

| Target | Numerical inputs and products |
|---|---|
| `mass-binned` | Configured shared RooFit mass extractions under each resonance's directory. Optional `phi_independent` uses the 22-bin φ shared extraction, or an explicit `phi_baseline_dir`. Optional `jpsi_analytic` saves both slot fits and the paired bootstrap for leading, subleading, and stacked J/ψ studies. |
| `lifetime-fit` | Shared mass-extracted yields and their covariance, with optional independent comparisons. The four finite-domain models are `g_exp`, `g_2exp`, `dg_exp`, and `dg_2exp`. |
| `joint-fit` | Selected events and the applicable calibration. Saves `fit_result.json` with convergence, yields and covariance, and `curves.npz` with observations, projections, component curves, and residuals. |
| `mass-lifetime-plots` | Figures from saved products. Use `true` for products from the current run or supply explicit paths to reuse saved products. |

Each stage writes to `RUN/stages/<target>`. A repeated run skips completed
stages. Changing the plot caption or restoring a missing figure reruns the
plot stage. Removing a fit product reruns the stage that creates it and any
dependent stages. The fit diagnostics retain covariance, boundary and
goodness-of-fit information for interpretation.

### Joint-fit categories

Under `mass_lifetime.joint-fit`, set `mode` to `3d`, `5d`, or `6d`.
Real-data 5D and 6D fits require a calibration JSON and
`controls_reviewed: true`. Set `scope` to `inclusive` (default),
`independent`, or `simultaneous`. For category fits, set `category_branch`
to a column of labels in the selected tree. For a numerical classifier score,
set increasing `category_edges` to define bins. Bins are left-inclusive,
with the final upper edge included.

In a simultaneous fit, `parameter_treatments` maps each shape parameter to
`fixed`, `shared`, or `independent`. Mass keys use a `mass_` prefix, for
example `mass_jpsi1_mean`. Lifetime keys include the resonance, for example
`jpsi1_mean`. A mapping can also supply `value`, `min`, `max`,
`constraint_sigma`, and `constraint_center`. Floating parameters need
valid bounds from the model, calibration, or treatment. Each category has
its own component yields. A constraint on a shared floating parameter enters
the likelihood once. The combined report records the fitted-parameter
ordering, full covariance, and cross-category signal-yield covariances.

## Direct commands and Python interfaces

`python3 -m scripts.jjp_ctau --help` lists the direct commands, including
`mass-binned`, `phi-mass-independent`, `mass-ctau-check`, `lifetime-fit`,
`jpsi-lifetime-comparison`, `phi-lifetime-comparison`, `prefit`, `joint-fit`,
and `closure`. Use a fresh fit output directory. Command-specific YAML
examples live in [configs/jjp_ctau](../../configs/jjp_ctau/). These files use
`workflow` and `options`, with relative paths resolved from the working
directory and explicit CLI arguments overriding YAML values.

For example, run a synthetic fit and regenerate its projections from the
saved JSON and NPZ products:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh
python3 -m scripts.jjp_ctau joint-fit --toy --mode 6d --skip-plots \
  --output-dir /tmp/chiw/jjp-toy-fit
python3 -m scripts.jjp_ctau joint-replot \
  --input-dir /tmp/chiw/jjp-toy-fit --output-dir /tmp/chiw/jjp-toy-plots
```

Joint replotting uses NumPy, Matplotlib, and mplhep and can run without ROOT.
New shared φ mass products also store bin probabilities for read-only
projections. The compatible `phi-mass-plots` command can still read a
workspace for older products.

Python callers can use `ntuple_analyzer.datasets.selected.load_selected` and
`ntuple_analyzer.physics.jjp` for event access and definitions. The
`ntuple_analyzer.mass_lifetime` package exposes `binned_mass`, `lifetime`,
`joint`, `toys`, and `views` for fitting and rendering.
