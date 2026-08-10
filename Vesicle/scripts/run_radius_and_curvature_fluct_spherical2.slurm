#!/bin/bash
#SBATCH -J sasa_lipids
#SBATCH -o sasa.%j.out
#SBATCH -e sasa.%j.err
#SBATCH -N 1
#SBATCH -n 56
#SBATCH -p small
#SBATCH -t 48:00:00

module purge
module load gcc/9.1.0 impi/19.0.9
module load gromacs/2024

export OMP_NUM_THREADS=1

python3 radius_and_curvature_fluct_spherical2.py
