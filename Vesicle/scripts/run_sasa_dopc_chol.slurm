#!/bin/bash
#SBATCH -J sasa_lipids
#SBATCH -o sasa.%j.out
#SBATCH -e sasa.%j.err
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -p small
#SBATCH -t 48:00:00

module purge
module load gcc/9.1.0 impi/19.0.9
module load gromacs/2024

gmx sasa -f concatenated.xtc -s step7_production.tpr -n index.ndx -o sasa_dopc.xvg -surface DOPC -output DOPC

gmx sasa -f concatenated.xtc -s step7_production.tpr -n index.ndx -o sasa_chol.xvg -surface CHOL -output CHOL

gmx sasa -f concatenated.xtc -s step7_production.tpr -n index.ndx -o sasa_total.xvg -surface System -output System
