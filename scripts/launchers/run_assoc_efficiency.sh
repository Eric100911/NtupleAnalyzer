#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR/../.." || exit 1

OUTPUT_DIR="/eos/user/c/chiw/JpsiJpsiUps/NtupleAnalyzer_assocPV/efficiency"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/chiw/mplconfig_ntuple_analyzer}"
export PYTHONPYCACHEPREFIX="${PYTHONPYCACHEPREFIX:-/tmp/chiw/pycache_ntuple_analyzer}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp/chiw/xdg_cache_ntuple_analyzer}"
export X509_USER_PROXY="${X509_USER_PROXY:-/afs/cern.ch/user/c/chiw/condor/x509up}"

python3 -m scripts.efficiency.run_efficiency \
  --analysis-mode JpsiJpsiPhi \
  --output-dir "$OUTPUT_DIR" \
  "$@"
