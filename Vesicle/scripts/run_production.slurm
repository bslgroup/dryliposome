#!/bin/bash
#SBATCH -J T40.352.2.52nm40                       # Job name
#SBATCH -o step7.%j.out            # Standard output file
#SBATCH -e step7.%j.err            # Standard error file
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
cd /scratch1/09505/ehsan23/test352/cho40_colvar_52nm

# Build from the last equilibrated structure AND checkpoint
#gmx_mpi grompp -f step7_production.mdp -c step6.6_colvar.gro -t step6.6_colvar.cpt -p system.top -o step7_production.tpr -po processed.mdp

# Run (auto-resume if step7_production.cpt exists)
ibrun gmx_mpi mdrun -deffnm step7_production -v -append



echo "step7_production completed."

