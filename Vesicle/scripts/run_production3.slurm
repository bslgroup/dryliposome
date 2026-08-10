#!/bin/bash
#SBATCH -J T40colvar                       # Job name
#SBATCH -o pro3.%j.out            # Standard output file
#SBATCH -e pro3.%j.err            # Standard error file
#SBATCH -N 4                                    # Request 4 nodes
#SBATCH -n 224                                   # Total 224 MPI ranks (56 x 4 nodes)
#SBATCH -p normal                                # Use the normal partition
#SBATCH -t 48:00:00                              # Max walltime

# --- Modules ---
module purge
module load gcc/9.1.0 impi/19.0.9
module load gromacs/2024

# --- MPI/OpenMP pinning ---
export OMP_NUM_THREADS=1
export OMP_PLACES=cores
export OMP_PROC_BIND=spread


# Move to your simulation directory
cd /scratch2/09505/ehsan23/TS-52nm/cho40_colvar_52nm

# Build from the last equilibrated structure AND checkpoint
#gmx_mpi grompp -f step7_production3.mdp -c step7_production2.gro -t step7_production2.cpt -p system.top -o step7_production3.tpr -po processed.mdp

# Run (auto-resume if step7_production1.cpt exists)
ibrun gmx_mpi mdrun -deffnm step7_production3 -v -append



echo "step7_production3 completed."

