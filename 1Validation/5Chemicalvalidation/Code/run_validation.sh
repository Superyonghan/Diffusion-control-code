#!/bin/sh
# Run the original three serial cases and plot them separately from the archive.
set -eu
cd "$(dirname "$0")"
solver=user_h_conserved_scalar_le1
"${QCC_BIN:-qcc}" -O2 "$solver.c" -o "$solver" -lm

cd ../data
for level in 7 8 9; do
    "../Code/$solver" "$level" 20 0.1
done
"${PYTHON_BIN:-python3}" ../Scripts/plot_validation.py --rerun
