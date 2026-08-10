#!/bin/bash
#SBATCH -J interdigitation              # job name
#SBATCH -e myjob.%j.err       # error file name
#SBATCH -o myjob.%j.out       # output file name
#SBATCH -N 2                # request 4 nodes
#SBATCH -n 112                # request 4x56=224 MPI tasks
#SBATCH -p small             # designate queue
#SBATCH -t 48:00:00           # designate max run time
module load gromacs/2022.1
export OMP_NUM_THREADS=1      # 1 OMP thread per MPI task

python3 interdigitation_calculation_spherical_for_Ehsan1.py
