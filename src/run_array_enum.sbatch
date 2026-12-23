#!/bin/bash
#SBATCH --job-name=melenum
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module purge
module load scanpy/1.9.8-foss-2023a
ROW=$((SLURM_ARRAY_TASK_ID + 1))
LINE=$(awk -v r="$ROW" 'NR==r+1' manifests/manifest.tsv)
SID=$(echo "$LINE" | cut -f1); COHORT=$(echo "$LINE" | cut -f2)
echo "task $SLURM_ARRAY_TASK_ID -> section $SID (cohort $COHORT)"
python3 src/pipeline_enum.py \
  --section-id "$SID" --cohort "$COHORT" \
  --h5 "data/$SID/matrix.h5" --positions "data/$SID/positions.csv.gz" \
  --out "results17/$SID.csv" --n-perm 199
