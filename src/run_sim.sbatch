#!/bin/bash
#SBATCH --job-name=simfix
#SBATCH --partition=normal
#SBATCH --ntasks=1 --cpus-per-task=2 --mem=8G --time=03:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module purge; module load scanpy/1.9.8-foss-2023a
export PYTHONPATH="$HOME/.local/lib/python3.11/site-packages:${PYTHONPATH:-}"
case $SLURM_ARRAY_TASK_ID in
  0) python3 src/simulate.py --which null  --nrep-null 100 --outdir results16 ;;
  1) python3 src/simulate.py --which power --nrep-power 60 --outdir results16 ;;
esac
