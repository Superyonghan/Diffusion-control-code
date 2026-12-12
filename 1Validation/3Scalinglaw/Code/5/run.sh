#!/bin/bash
#SBATCH -J hack12_s5
#SBATCH -N 1
#SBATCH -p hebhcnormal01
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1

set -e
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
source "${BASILISK_ENV:-/public/home/ac9saz3ayz/DingHaoyu/software/basilisk/env.sh}"

"$BASILISK/qcc" -source -D_MPI=1 hack_fig12_sigma_ratio_5.c
mpicc -Wall -O2 _hack_fig12_sigma_ratio_5.c -o hack_fig12_sigma_ratio_5 \
  -L"$BASILISK/gl" -lglutils -lfb_tiny -lm

mpirun ./hack_fig12_sigma_ratio_5
