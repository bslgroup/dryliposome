#!/bin/bash
#SBATCH -J T40.352.2.52nm40                       # Job name
#SBATCH -o step6.6.%j.out            # Standard output file
#SBATCH -e step6.6.%j.err            # Standard error file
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

# If TPR file doesn't exist yet, uncomment the line below to generate it:
#gmx_mpi grompp -f step6.2_equilibration.mdp -c step6.1.minimization.gro  -r step6.1.minimization.gro -p system.top -o step6.2_equilibration -maxwarn 1 

# Run the eq simulation
#ibrun gmx_mpi mdrun -deffnm step6.2_equilibration


# If TPR file doesn't exist yet, uncomment the line below to generate it:
#gmx_mpi grompp -f step6.3_equilibration.mdp -c step6.2_box_equilibration.gro  -r step6.2_box_equilibration.gro -p system.top -o step6.3_equilibration -maxwarn 1


#gmx_mpi grompp -f step6.2_colvar.mdp -c centered.gro -r centered.gro -p system.top -n index_colvars.ndx -o step6.2_colvar.tpr -po processed.mdp
#ibrun gmx_mpi mdrun -deffnm step6.2_colvar -v


#gmx_mpi grompp -f step6.3_colvar.mdp -c step6.2_colvar.gro -r step6.2_colvar.gro -p system.top -n index_colvars.ndx -o step6.3_colvar.tpr -po processed.mdp
#ibrun gmx_mpi mdrun -deffnm step6.3_colvar -v


#gmx_mpi grompp -f step6.4_colvar.mdp -c step6.3_colvar.gro -r step6.3_colvar.gro -p system.top -n index_colvars.ndx -o step6.4_colvar.tpr -po processed.mdp
#ibrun gmx_mpi mdrun -deffnm step6.4_colvar -v


#gmx_mpi grompp -f step6.5_colvar.mdp -c step6.4_colvar.gro -r step6.4_colvar.gro -p system.top -n index_colvars.ndx -o step6.5_colvar.tpr -po processed.mdp
#ibrun gmx_mpi mdrun -deffnm step6.5_colvar -v

#gmx_mpi grompp -f step6.6_colvar.mdp -c step6.5_colvar.gro -r step6.5_colvar.gro -p system.top -n index_colvars.ndx -o step6.6_colvar.tpr -po processed.mdp
ibrun gmx_mpi mdrun -deffnm step6.6_colvar -v



# Run the eq simulation
#ibrun gmx_mpi mdrun -deffnm step6.3_equilibration

# If TPR file doesn't exist yet, uncomment the line below to generate it:
#gmx_mpi grompp -f step6.4_equilibration.mdp -c step6.3_equilibration.gro  -r step6.3_equilibration.gro -p system.top -o step6.4_equilibration -maxwarn 1

# Run the eq simulation
#ibrun gmx_mpi mdrun -deffnm step6.4_equilibration

# If TPR file doesn't exist yet, uncomment the line below to generate it:
#gmx_mpi grompp -f step6.5_equilibration.mdp -c step6.4_equilibration.gro  -r step6.4_equilibration.gro -p system.top -o step6.5_equilibration -maxwarn 1

# Run the eq simulation
#ibrun gmx_mpi mdrun -deffnm step6.5_equilibration

# If TPR file doesn't exist yet, uncomment the line below to generate it:
#gmx_mpi grompp -f step6.6_equilibration.mdp -c step6.5_equilibration.gro  -r step6.5_equilibration.gro -p system.top -o step6.6_equilibration -maxwarn 1

# Run the eq simulation
#ibrun gmx_mpi mdrun -deffnm step6.6_equilibration



echo "Equilibration steps 6.2–6.6 completed."

