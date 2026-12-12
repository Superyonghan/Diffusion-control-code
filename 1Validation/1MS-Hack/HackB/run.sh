#!/bin/bash
#SBATCH -J collision
#SBATCH -N 1
#SBATCH -p hebhcnormal01
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1

source /public/home/ac9saz3ayz/DingHaoyu/software/basilisk/env.sh

qcc -source -D_MPI=1 drop.c
mpicc -Wall -O2 _drop.c -o drop -L$BASILISK/gl -lglutils -lfb_tiny -lm

mpirun ./drop
