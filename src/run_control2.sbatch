#!/bin/bash
#SBATCH --job-name=melctrl2
#SBATCH --partition=32gb_20core
#SBATCH --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:20:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module purge; module load scanpy/1.9.8-foss-2023a
export PYTHONPATH="$HOME/.local/lib/python3.11/site-packages:${PYTHONPATH:-}"
LINE=$(awk -v r="$SLURM_ARRAY_TASK_ID" 'NR==r+2' manifests/manifest.tsv)
SID=$(echo "$LINE" | cut -f1); COH=$(echo "$LINE" | cut -f2)
PID=$(echo "$LINE" | cut -f6); SITE=$(echo "$LINE" | cut -f7)
python3 src/control2.py --section-id "$SID" --cohort "$COH" --patient-id "$PID" \
  --tissue-site "$SITE" --h5 "data/$SID/matrix.h5" \
  --positions "data/$SID/positions.csv.gz" --out "out/control/${SID}.csv"
