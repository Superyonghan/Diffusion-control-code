#!/bin/bash
#SBATCH -J s43_MaT300
#SBATCH -N 1
#SBATCH -p hebhcnormal01
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-%j.out

set -eo pipefail
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
  cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
fi
for file in drop.c chemistry.h diagnostics.h filter.h; do
  [[ -f "$file" ]] || { echo "Missing $file in $PWD" >&2; exit 2; }
done
env_file="${BASILISK_ENV_FILE:-/public/home/ac9saz3ayz/DingHaoyu/software/basilisk/env.sh}"
if [[ -f "$env_file" ]]; then
  source "$env_file"
fi
: "${BASILISK:?Set BASILISK or BASILISK_ENV_FILE for the cluster}"
"$BASILISK/qcc" -source -D_MPI=1 drop.c
mpicc -Wall -O2 _drop.c -o drop -L"$BASILISK/gl" -lglutils -lfb_tiny -lm
mpirun ./drop
