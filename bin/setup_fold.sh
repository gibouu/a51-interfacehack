#!/usr/bin/env bash
# ViennaRNA, vendored locally so no system install is needed.
# Wheels exist for CPython 3.12, 3.14 and 3.15 on arm64 macOS.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
python3 -m pip install --quiet --disable-pip-version-check --target "$ROOT/vendor" ViennaRNA
PYTHONPATH="$ROOT/vendor" python3 -c "import RNA; print('ViennaRNA', RNA.__version__)"
