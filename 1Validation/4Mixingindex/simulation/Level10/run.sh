#!/bin/bash
#SBATCH -J f2b_mm_L10
#SBATCH -N 1
#SBATCH -p hebhcnormal01
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1

source /public/home/ac9saz3ayz/DingHaoyu/software/basilisk/env.sh

qcc -source -D_MPI=1 prl_fig2_grid.c
mpicc -Wall -O2 _prl_fig2_grid.c -o prl_fig2_grid \
  -L$BASILISK/gl -lglutils -lfb_tiny -lm

mpirun ./prl_fig2_grid
