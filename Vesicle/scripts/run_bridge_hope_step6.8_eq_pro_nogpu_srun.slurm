#!/bin/bash
#SBATCH --job-name=20test3
#SBATCH --account=bio210066p
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4             # Adjust this based on the number of CPUs you need
#SBATCH --partition=GPU-shared
#SBATCH --gpus=v100-32:1                 # Requesting 1 GPU; adjust if needed
#SBATCH --time=48:00:00                  # Maximum wall time is 48 hours
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=YOUR_EMAIL@uark.edu  # Replace with your email

# Load the required modules
module load gcc/13.2.1-p20240113 cuda/12.4.0
export LD_LIBRARY_PATH=/opt/packages/gcc/v13.2.1-p20240113/lib64:$LD_LIBRARY_PATH

# Set the directory and paths
WORKDIR="/ocean/projects/bio210066p/ekhodada/TS2CG/vesicle_martini2LIB_chol20_copy_col10_test3"
GROMACS_PATH="/ocean/projects/bio210066p/ekhodada/gromacs/install/bin"

# Move to the working directory
cd $WORKDIR

# Prepare the minimization run
#$GROMACS_PATH/gmx grompp -f step6.2_equilibration.mdp -c step6.0.minimization.gro  -r step6.0.minimization.gro -p system1.top -o step6.2_equilibration -maxwarn 1 

# Run the minimization with GPU support
#$GROMACS_PATH/gmx mdrun -deffnm step6.2_equilibration -ntmpi 1 -ntomp 4 -gpu_id 0

# Prepare the minimization run
#$GROMACS_PATH/gmx grompp -f step6.3_equilibration.mdp -c step6.2_equilibration.gro  -r step6.2_equilibration.gro -p system2.top -o step6.3_equilibration -maxwarn 1

# Run the minimization with GPU support
#$GROMACS_PATH/gmx mdrun -deffnm step6.3_equilibration -ntmpi 1 -ntomp 4 -gpu_id 0

# Prepare the minimization run
#$GROMACS_PATH/gmx grompp -f step6.4_equilibration.mdp -c step6.3_equilibration.gro  -r step6.3_equilibration.gro -p system3.top -o step6.4_equilibration -maxwarn 1

# Run the minimization with GPU support
#$GROMACS_PATH/gmx mdrun -deffnm step6.4_equilibration -ntmpi 1 -ntomp 4 -gpu_id 0

# Prepare the minimization run
#$GROMACS_PATH/gmx grompp -f step6.5_equilibration.mdp -c step6.4_equilibration.gro  -r step6.4_equilibration.gro -p system4.top -o step6.5_equilibration -maxwarn 1

# Run the minimization with GPU support
#$GROMACS_PATH/gmx mdrun -deffnm step6.5_equilibration -ntmpi 1 -ntomp 4 -gpu_id 0

# Prepare the minimization run
#$GROMACS_PATH/gmx grompp -f step6.6_equilibration.mdp -c step6.5_equilibration.gro  -r step6.5_equilibration.gro -p system5.top -o step6.6_equilibration -maxwarn 1

# Run the minimization with GPU support
#$GROMACS_PATH/gmx mdrun -deffnm step6.6_equilibration -ntmpi 1 -ntomp 4 -gpu_id 0

# Prepare the minimization run
#$GROMACS_PATH/gmx grompp -f step6.7_equilibration.mdp -c step6.6_equilibration.gro  -r step6.6_equilibration.gro -p system6.top -o step6.7_equilibration -maxwarn 1

# Run the minimization with GPU support
#$GROMACS_PATH/gmx mdrun -deffnm step6.7_equilibration -ntmpi 1 -ntomp 4 -gpu_id 0

# Prepare the minimization run
#$GROMACS_PATH/gmx grompp -f step6.8_equilibration.mdp -c step6.7_equilibration.gro  -r step6.7_equilibration.gro -p system7.top -o step6.8_equilibration -maxwarn 1

# Run the minimization with GPU support
#$GROMACS_PATH/gmx mdrun -deffnm step6.8_equilibration -ntmpi 1 -ntomp 4 -gpu_id 0

# Prepare the minimization run
$GROMACS_PATH/gmx grompp -f step7_production.mdp -c step6.6_equilibration.gro  -r step6.6_equilibration.gro -p system7.top -o step7_production -maxwarn 1

# Run the minimization with GPU support
$GROMACS_PATH/gmx mdrun -deffnm step7_production -ntmpi 1 -ntomp 4 -gpu_id 0


# Explanation of options:
# -f step6.0.minimization.mdp: Input parameter file for minimization
# -o step6.0.minimization.tpr: Output run file
# -c newbox.gro: Input structure file
# -p system.top: Topology file
# -n index.ndx: Index file
# -pp processed.top: Processed topology file
# -deffnm step6.0.minimization: Prefix for output files
# -ntmpi 1: Number of MPI threads (1 in this case)
# -ntomp 4: Number of OpenMP threads (4 in this case)
# -gpu_id 0: GPU device ID to use (0 in this case)

echo "GROMACS minimization job submitted on Bridges2 with GPU support."

