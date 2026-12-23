#!/bin/bash
#SBATCH --job-name=gridenum
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module purge; module load scanpy/1.9.8-foss-2023a
export PYTHONPATH="$HOME/.local/lib/python3.11/site-packages:${PYTHONPATH:-}"
NSEC=31
V=$(( SLURM_ARRAY_TASK_ID / NSEC ))
S=$(( SLURM_ARRAY_TASK_ID % NSEC ))
LINE=$(awk -v r="$S" 'NR==r+2' manifests/manifest.tsv)
SID=$(echo "$LINE" | cut -f1); COH=$(echo "$LINE" | cut -f2)
PID=$(echo "$LINE" | cut -f6); SITE=$(echo "$LINE" | cut -f7)
case $V in
  0) VAR=pham_r2;    ARGS="--state-def pham   --rings 2 --tumour-q 0.60" ;;
  1) VAR=zscore_r2;  ARGS="--state-def zscore --rings 2 --tumour-q 0.60" ;;
  2) VAR=zscore_r3;  ARGS="--state-def zscore --rings 3 --tumour-q 0.60" ;;
  3) VAR=zscore_q50; ARGS="--state-def zscore --rings 2 --tumour-q 0.50" ;;
esac
echo "task $SLURM_ARRAY_TASK_ID -> $SID / $VAR (patient $PID, site $SITE)"
python3 src/pipeline2_enum.py --section-id "$SID" --cohort "$COH" \
  --patient-id "$PID" --tissue-site "$SITE" --variant "$VAR" $ARGS \
  --h5 "data/$SID/matrix.h5" --positions "data/$SID/positions.csv.gz" \
  --out "results18/${SID}__${VAR}.csv"
