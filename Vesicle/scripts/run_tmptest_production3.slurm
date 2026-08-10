#!/bin/bash
#SBATCH -J cv30_p3_restart
#SBATCH -o step7.3.restart.%j.out
#SBATCH -e step7.3.restart.%j.err
#SBATCH -N 4
#SBATCH -n 224
#SBATCH -p normal
#SBATCH -t 48:00:00

module purge
module load gcc/9.1.0 impi/19.0.9
module load gromacs/2024

export OMP_NUM_THREADS=1
export OMP_PLACES=cores
export OMP_PROC_BIND=spread

# -------- EDIT ----------
WORKDIR=/scratch2/09505/ehsan23/cv-52nm/cho30_52nm
BASENAME=step7_production3
# ------------------------

# Shared “tmp” on scratch2 (visible to all nodes)
STAGEDIR=$WORKDIR/.stage_${BASENAME}_${SLURM_JOBID}

echo "JOBID    = $SLURM_JOBID"
echo "WORKDIR  = $WORKDIR"
echo "STAGEDIR = $STAGEDIR"
echo "BASENAME = $BASENAME"

mkdir -p "$STAGEDIR" || exit 1
cd "$STAGEDIR" || exit 1

echo "Staging required files into STAGEDIR..."
cp -p "$WORKDIR/${BASENAME}.tpr" .
cp -p "$WORKDIR/${BASENAME}.cpt" .
cp -p "$WORKDIR/${BASENAME}.log" . 2>/dev/null || true
cp -p "$WORKDIR/${BASENAME}.edr" . 2>/dev/null || true
cp -p "$WORKDIR/${BASENAME}.trr" . 2>/dev/null || true
cp -p "$WORKDIR/${BASENAME}.xtc" . 2>/dev/null || true

echo "Files in STAGEDIR:"
ls -lh

echo "Starting mdrun (restart + append)..."
ibrun gmx_mpi mdrun \
  -s "${BASENAME}.tpr" \
  -deffnm "${BASENAME}" \
  -cpi "${BASENAME}.cpt" \
  -append \
  -rdd 1.6 -rcon 1.6 \
  -v

rc=$?
echo "mdrun exit code: $rc"
if [ $rc -ne 0 ]; then
  echo "mdrun FAILED. Leaving STAGEDIR for debugging:"
  echo "$STAGEDIR"
  exit $rc
fi

echo "Copying outputs back to WORKDIR..."
cp -p "${BASENAME}.log" "$WORKDIR/" 2>/dev/null || true
cp -p "${BASENAME}.edr" "$WORKDIR/" 2>/dev/null || true
cp -p "${BASENAME}.trr" "$WORKDIR/" 2>/dev/null || true
cp -p "${BASENAME}.cpt" "$WORKDIR/" 2>/dev/null || true
cp -p "${BASENAME}.gro" "$WORKDIR/" 2>/dev/null || true
cp -p "${BASENAME}.xtc" "$WORKDIR/" 2>/dev/null || true

echo "Done. Restart completed."

