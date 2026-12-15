#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR/../.." || exit 1

./scripts/launchers/run_jjp_analysis.sh "$@" || exit $?
./scripts/launchers/run_jyp_analysis.sh "$@"
