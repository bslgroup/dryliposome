#!/bin/bash
#SBATCH -J 2cv30.                          # Job name
#SBATCH -o step7.10.%j.out                # Standard output file
#SBATCH -e step7.10.%j.err                # Standard error file
#SBATCH -N 4                             # 4 nodes
#SBATCH -n 224                           # 56 MPI ranks/node × 4 nodes
#SBATCH -p normal                        # normal partition
#SBATCH -t 48:00:00                      # Max walltime

# --- Modules ---
module purge
module load gcc/9.1.0 impi/19.0.9
module load gromacs/2024

# --- MPI/OpenMP pinning ---
export OMP_NUM_THREADS=1
export OMP_PLACES=cores
export OMP_PROC_BIND=spread

# --- Paths ---
WORKDIR=/scratch2/09505/ehsan23/cv-52nm/2cho30_52nm
TMPDIR=/tmp/$USER/$SLURM_JOBID

echo "SLURM_JOBID   = $SLURM_JOBID"
echo "WORKDIR       = $WORKDIR"
echo "Using TMPDIR  = $TMPDIR"

# Create local tmp directory for this job (on each node)
mkdir -p "$TMPDIR"
cd "$TMPDIR" || exit 1

# Just for sanity: confirm TPR exists on shared filesystem
echo "Checking TPR in WORKDIR:"
ls -lh $WORKDIR/step7_production10.tpr

# Optional: copy small helper files (not strictly required for mdrun)
cp $WORKDIR/index_colvars.ndx   .  2>/dev/null || true
cp $WORKDIR/step7_production10.mdp  .  2>/dev/null || true

echo "Files in TMPDIR before mdrun:"
ls -lh

#gmx_mpi grompp -f step7_production10.mdp -c step7_production9.gro -r step7_production9.gro -p system30.top -n index_colvars.ndx -o step7_production10.tpr -po processed.mdp

# ---- Run mdrun IN /tmp, reading TPR from WORKDIR ----
ibrun gmx_mpi mdrun \
    -s $WORKDIR/step7_production10.tpr \
    -deffnm step7_production10 \
    -cpi step7_production10.cpt \
    -ntomp 2 \
    -dlb no \
    -pin on \
    -v

echo "Colvars run step7.10 completed in TMPDIR."
echo "Files in TMPDIR after mdrun:"
ls -lh

# ---- Convert TRR -> XTC (compressed trajectory) ----
echo "Converting TRR to XTC..."
# 'System' is the usual group; change if needed
echo System | ibrun -n 1 gmx_mpi trjconv \
    -f step7_production10.trr \
    -s $WORKDIR/step7_production10.tpr \
    -o step7_production10.xtc

echo "Files in TMPDIR after trjconv:"
ls -lh step7_production10.*

# ---- Copy important output back to WORKDIR ----
cp step7_production10.log  "$WORKDIR"/  2>/dev/null || true
cp step7_production10.edr  "$WORKDIR"/  2>/dev/null || true
cp step7_production10.trr  "$WORKDIR"/  2>/dev/null || true
cp step7_production10.cpt  "$WORKDIR"/  2>/dev/null || true
cp step7_production10.gro  "$WORKDIR"/  2>/dev/null || true
cp step7_production10.xtc  "$WORKDIR"/  2>/dev/null || true

echo "Results (including XTC) copied back to $WORKDIR."
echo "Equilibration step 7.10 for 30% CHOL finished."

