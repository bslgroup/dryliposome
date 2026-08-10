#!/bin/bash
#SBATCH -J cv30                          # Job name
#SBATCH -o step6.6.%j.out                # Standard output file
#SBATCH -e step6.6.%j.err                # Standard error file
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
WORKDIR=/scratch2/09505/ehsan23/cv-52nm/cho30_52nm
TMPDIR=/tmp/$USER/$SLURM_JOBID

echo "SLURM_JOBID   = $SLURM_JOBID"
echo "WORKDIR       = $WORKDIR"
echo "Using TMPDIR  = $TMPDIR"

# Create local tmp directory for this job (on each node)
mkdir -p "$TMPDIR"
cd "$TMPDIR" || exit 1

# Just for sanity: confirm TPR exists on shared filesystem
echo "Checking TPR in WORKDIR:"
ls -lh $WORKDIR/step6.6_colvar.tpr

# Optional: copy small helper files (not strictly required for mdrun)
cp $WORKDIR/index_colvars.ndx   .  2>/dev/null || true
cp $WORKDIR/step6.6_colvar.mdp  .  2>/dev/null || true

echo "Files in TMPDIR before mdrun:"
ls -lh

#gmx_mpi grompp -f step6.6_colvar.mdp -c step6.5_colvar.gro -r step6.5_colvar.gro -p system30.top -n index_colvars.ndx -o step6.6_colvar.tpr -po processed.mdp

# ---- Run mdrun IN /tmp, reading TPR from WORKDIR ----
ibrun gmx_mpi mdrun \
    -s $WORKDIR/step6.6_colvar.tpr \
    -deffnm step6.6_colvar \
    -v

echo "Colvars run step6.6 completed in TMPDIR."
echo "Files in TMPDIR after mdrun:"
ls -lh

# ---- Convert TRR -> XTC (compressed trajectory) ----
echo "Converting TRR to XTC..."
# 'System' is the usual group; change if needed
echo System | ibrun -n 1 gmx_mpi trjconv \
    -f step6.6_colvar.trr \
    -s $WORKDIR/step6.6_colvar.tpr \
    -o step6.6_colvar.xtc

echo "Files in TMPDIR after trjconv:"
ls -lh step6.6_colvar.*

# ---- Copy important output back to WORKDIR ----
cp step6.6_colvar.log  "$WORKDIR"/  2>/dev/null || true
cp step6.6_colvar.edr  "$WORKDIR"/  2>/dev/null || true
cp step6.6_colvar.trr  "$WORKDIR"/  2>/dev/null || true
cp step6.6_colvar.cpt  "$WORKDIR"/  2>/dev/null || true
cp step6.6_colvar.gro  "$WORKDIR"/  2>/dev/null || true
cp step6.6_colvar.xtc  "$WORKDIR"/  2>/dev/null || true

echo "Results (including XTC) copied back to $WORKDIR."
echo "Equilibration step 6.6 for 30% CHOL finished."

