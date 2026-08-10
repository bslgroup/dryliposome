#!/bin/bash
#SBATCH -J min30                        # Job name
#SBATCH -o 05-min30.%j.out              # Standard output file
#SBATCH -e 05-min30.%j.err              # Standard error file
#SBATCH -N 1                            # 1 node is enough for EM
#SBATCH -n 56                            # 4 MPI ranks
#SBATCH -p development                  # or normal if you prefer
#SBATCH -t 02:00:00                     # 2h is plenty for EM

# --- Modules ---
module purge
module load gcc/9.1.0 impi/19.0.9
module load gromacs/2024

# --- MPI/OpenMP pinning ---
export OMP_NUM_THREADS=1
export OMP_PLACES=cores
export OMP_PROC_BIND=spread

# --- Paths ---
WORKDIR=/scratch2/09505/ehsan23/cv-52nm/cho30_52nm
TMPDIR=/tmp/$USER/$SLURM_JOBID

echo "SLURM_JOBID   = $SLURM_JOBID"
echo "WORKDIR       = $WORKDIR"
echo "Using TMPDIR  = $TMPDIR"

# ============================
# 1) Build 05-min.tpr in WORKDIR
# ============================
cd "$WORKDIR" || { echo "Cannot cd to WORKDIR"; exit 1; }

echo "Checking input files in WORKDIR:"
ls -lh 05-min.mdp centered30_nudged5.gro system30.top

echo "Running grompp to generate 05-min.tpr..."
gmx grompp -f 05-min.mdp -c centered30_nudged5.gro -p system30.top -o 05-min.tpr

if [ ! -f 05-min.tpr ]; then
    echo "ERROR: 05-min.tpr was not created. Aborting."
    exit 1
fi

echo "Created 05-min.tpr:"
ls -lh 05-min.tpr

# ============================
# 2) Run mdrun in /tmp
# ============================
mkdir -p "$TMPDIR"
cp 05-min.tpr "$TMPDIR"/

cd "$TMPDIR" || { echo "Cannot cd to TMPDIR"; exit 1; }

echo "Files in TMPDIR before mdrun:"
ls -lh

echo "Starting mdrun for 05-min in TMPDIR..."
ibrun gmx_mpi mdrun -s 05-min.tpr -deffnm 05-min -v

echo "mdrun finished. Files in TMPDIR:"
ls -lh

# ============================
# 3) Copy results back to WORKDIR
# ============================
echo "Copying results back to WORKDIR..."
cp 05-min.log "$WORKDIR"/  2>/dev/null || true
cp 05-min.edr "$WORKDIR"/  2>/dev/null || true
cp 05-min.trr "$WORKDIR"/  2>/dev/null || true
cp 05-min.gro "$WORKDIR"/  2>/dev/null || true

echo "Done. Minimization 05-min for 30% CHOL completed."
echo "Outputs in: $WORKDIR"

