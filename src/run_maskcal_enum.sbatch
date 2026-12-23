#!/bin/bash
#SBATCH --job-name=mcenum
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module purge
module load scanpy/1.9.8-foss-2023a
ROW=$((SLURM_ARRAY_TASK_ID + 1))
LINE=$(awk -v r="$ROW" 'NR==r+1' manifests/manifest.tsv)
SID=$(echo "$LINE" | cut -f1); COHORT=$(echo "$LINE" | cut -f2)
if [ ! -f "results/$SID.csv" ]; then echo "no main result for $SID, skipping"; exit 0; fi
python3 src/maskcal_enum.py \
  --section-id "$SID" --cohort "$COHORT" \
  --h5 "data/$SID/matrix.h5" --positions "data/$SID/positions.csv.gz" \
  --observed "results9/$SID.csv" --out "results21/$SID.csv"
