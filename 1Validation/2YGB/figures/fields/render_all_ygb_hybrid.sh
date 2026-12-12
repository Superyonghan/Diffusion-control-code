#!/bin/bash
# Generate the four steady YGB figures in figures/fields/ beside this script.
# alpha_d/alpha_o = 0.1, 1, 10 and 100.
# Left: temperature cloud + velocity vectors.
# Right: speed cloud + velocity vectors.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PARAVIEW_PYTHON="/Applications/ParaView-6.0.1.app/Contents/bin/pvpython"

if [ ! -x "$PARAVIEW_PYTHON" ]; then
  PARAVIEW_PYTHON="$(command -v pvpython || true)"
fi
if [ -z "$PARAVIEW_PYTHON" ]; then
  echo "Error: pvpython was not found." >&2
  echo "Install ParaView or edit PARAVIEW_PYTHON in this script." >&2
  exit 1
fi

export PYTHONDONTWRITEBYTECODE=1
YGB_BASE_DIR="$(mktemp -d "${TMPDIR:-/tmp}/ygb-cloud.XXXXXXXX")"
export YGB_BASE_DIR
trap 'rm -r -- "$YGB_BASE_DIR"' EXIT
"$PARAVIEW_PYTHON" "$SCRIPT_DIR/render_ygb_paraview.py"
python3 -B "$SCRIPT_DIR/overlay_ygb_vectors.py"

echo "Finished. PNG files are in:"
echo "$SCRIPT_DIR/figures/fields"
