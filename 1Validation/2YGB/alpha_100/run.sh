#!/bin/bash
#SBATCH -J ygb_a100_L10sf
#SBATCH -N 1
#SBATCH -p hebhcnormal01
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1

set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"

source_file=ygb_alpha_ratio_100.c
BASILISK_ENV=/public/home/ac9saz3ayz/DingHaoyu/software/basilisk/env.sh

if [[ ! -f "$source_file" ]]; then
  echo "ERROR: missing $PWD/$source_file; upload the complete YGB folder." >&2
  exit 1
fi
if [[ ! -f "$BASILISK_ENV" ]]; then
  echo "ERROR: Basilisk environment not found: $BASILISK_ENV" >&2
  exit 1
fi

# Some cluster environment scripts read PKG_CONFIG_PATH directly.  Define it
# before sourcing so `set -u` cannot trigger an unbound-variable failure.
export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:-}"
source "$BASILISK_ENV"
set -u

if [[ -z "${BASILISK:-}" || ! -d "$BASILISK" ]]; then
  echo "ERROR: BASILISK is not a valid directory after sourcing env.sh" >&2
  exit 1
fi

# view.h uses these at runtime to append the movie frames.  Keep Basilisk's
# helper directory on PATH; absence of ffmpeg only disables MP4 encoding and
# Basilisk then falls back to a multi-frame PPM file.
export PATH="$BASILISK:${PATH:-/usr/bin:/bin}"
if ! command -v ppm2mp4 >/dev/null 2>&1 || \
   ! command -v ffmpeg >/dev/null 2>&1; then
  echo "WARNING: ppm2mp4/ffmpeg not found; video will fall back to PPM." >&2
fi

"$BASILISK/qcc" -source -D_MPI=1 "$source_file"
mpicc -Wall -Werror=format -O2 -I"$BASILISK" \
  _ygb_alpha_ratio_100.c -o ygb_alpha_ratio_100 \
  -L"$BASILISK/gl" -lglutils -lfb_tiny -lm

# All physical and numerical parameters are fixed in the C source.
mpirun ./ygb_alpha_ratio_100
