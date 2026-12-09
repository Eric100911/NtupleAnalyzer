# JJP mass–cτ analysis package

This package organizes the selected-data and reconstructed-MC cτ studies behind python3 -m scripts.jjp_ctau. It preserves the signed beamSpotV cτ, candidate selection and pT-based J/ψ ordering. Workflow-specific fit models remain distinct, with shared helpers for selected-ntuple access, binning, plotting and configuration.

The modules are grouped by function:

| Directory | Contents |
|---|---|
| io/ and binning.py | Selected scalar ntuple access, candidate ordering and signed-cτ bin assignment. |
| mass/ | Shared-shape mass fits and independent φ mass-shape fits using the established RooFit models. |
| lifetime/ | Finite-bin lifetime models, mass-extracted yield fits, explicit control prefits, the J/ψ lifetime comparison and joint fitter. |
| studies/ | Raw cτ distributions, J/ψ mass–cτ cross-check and φ sideband/binning studies. |
| mc/ | Selected-MC rebuild, subprocess comparisons, kinematics and truth audits. |
| plotting/ | Density helpers and φ mass projection reports. |
| validation/ | Synthetic lifetime calibration and 3D/5D/6D closure. |

## Unified command interface

Commands accept their workflow-specific argparse options. A workflow-matched YAML file can be supplied using --config. Run commands from the repository root so relative input and output paths resolve consistently. Explicit command-line values override configuration values.

~~~bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh

# Extract single-resonance yields using shared mass shapes
python3 -m scripts.jjp_ctau mass-binned \
  --input ../jjp_data_selected.root --tree selected \
  --objects Jpsi_1 Jpsi_2 Phi \
  --output-dir analysis_outputs/jjp_ctau/data_shared

# Extract φ yields using independent per-bin mass shapes
python3 -m scripts.jjp_ctau phi-mass-independent \
  --baseline-dir analysis_outputs/jjp_ctau/phi_shared/Phi \
  --output-dir analysis_outputs/jjp_ctau/phi_mass_independent

# Compare mass-extracted yields for leading, subleading and stacked J/ψ
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -m scripts.jjp_ctau mass-ctau-check \
  --input ../jjp_data_selected.root \
  --output-dir analysis_outputs/jjp_ctau/jpsi_mass_ctau_crosscheck \
  --bootstrap 240 --workers 12

# Fit all four lifetime models to the shared and independent J/ψ extractions
python3 -m scripts.jjp_ctau jpsi-lifetime-comparison \
  --input-dir analysis_outputs/jjp_ctau/jpsi_mass_ctau_crosscheck \
  --output analysis_outputs/jjp_ctau/jpsi_mass_ctau_crosscheck/jpsi_lifetime_comparison.json

# Fit lifetime models to shared-shape mass-extracted yields
python3 -m scripts.jjp_ctau lifetime-fit \
  --input-dir analysis_outputs/jjp_ctau/data_shared \
  --allow-exploratory \
  --output-dir analysis_outputs/jjp_ctau/lifetime_shared

# Refit φ lifetime models from the independent mass extraction
python3 -m scripts.jjp_ctau phi-lifetime-comparison \
  --independent analysis_outputs/jjp_ctau/phi_mass_independent/fit_summary.json \
  --shared analysis_outputs/jjp_ctau/phi_lifetime_shared/lifetime_fits.json \
  --output-dir analysis_outputs/jjp_ctau/phi_lifetime_independent

# Rebuild selected MC serially, then run six-subprocess comparisons
python3 -m scripts.jjp_ctau mc-rebuild \
  --raw-base /path/to/selected-MC/raw-files \
  --output-dir analysis_outputs/jjp_ctau/mc_rebuild
python3 -m scripts.jjp_ctau mc-ctau \
  --manifest analysis_outputs/jjp_ctau/mc_rebuild/selected_manifest.json \
  --output-dir analysis_outputs/jjp_ctau/mc

# Run synthetic joint-fit closure
python3 -m scripts.jjp_ctau joint-fit --toy --mode 6d \
  --calibration configs/jjp_ctau/toy_calibration.json \
  --toy-counts configs/jjp_ctau/toy_counts_6d.json \
  --compare-modes --skip-plots \
  --output-dir analysis_outputs/jjp_ctau/joint_toy
~~~

A full model-specific option list is available from each subcommand's help. Use a fresh output path for each run. Existing results are not overwritten.

## YAML configurations

Example configurations live in configs/jjp_ctau/. They record a workflow name and its CLI options. For example:

~~~bash
python3 -m scripts.jjp_ctau jpsi-lifetime-comparison \
  --config configs/jjp_ctau/jpsi_lifetime.yaml
~~~

The command writes the resolved configuration beside the numerical output as a .run_config.json file. Data/MC sample manifests and lifetime calibration files remain explicit inputs.

## J/ψ lifetime comparison

The independent mass-shape extraction gives prompt-like fractions of 38.52%, 40.75% and 38.71% for leading, subleading and stacked candidates in the double-Gaussian plus two-exponential model. This model has the lowest χ² among the four tested descriptions for each spectrum. The stacked cτ shape spans 35.60–40.75% across the four models. It is the only stacked model with approximate p ≥ 0.01.

The table compares the double-Gaussian plus two-convolved-exponentials model. Fractions and uncertainties are conditional on this lifetime model. The two mass extractions use the same events, so these marginal uncertainties do not provide the uncertainty on their difference.

| Sample | Shared mass shapes, prompt / non-prompt | Independent mass shapes, prompt / non-prompt | χ²/ndof, shared → independent |
|---|---:|---:|---:|
| Leading | 38.28% / 61.72% | 38.52% / 61.48% | 30.60/14 → 13.79/14 |
| Subleading | 38.02% / 61.98% | 40.75% / 59.25% | 24.56/14 → 18.64/14 |
| Stacked | 38.25% / 61.75% | 38.71% / 61.29% | 36.28/14 → 10.97/14 |

The independent-fit prompt-fraction uncertainties are 0.83, 1.08 and 0.87 percentage points for leading, subleading and stacked candidates. The subleading central value shifts by +2.73 percentage points.

All 24 fits, covariance matrices and goodness-of-fit diagnostics are saved in the comparison JSON. The inputs and its 240 paired bootstrap replicas are retained with the J/ψ mass–cτ cross-check results.

\n