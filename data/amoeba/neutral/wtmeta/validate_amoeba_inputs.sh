#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ./common.sh

require_system
mkdir -p validate
"${PYTHON_CMD[@]}" "$CHECKER" \
  --species neutral \
  --xyz system/system.xyz \
  --parameters "${PARAMS[@]}" \
  --expected-charge 0.0 \
  --report validate/amoeba_input_report.md

echo "Validation complete: validate/amoeba_input_report.md"
