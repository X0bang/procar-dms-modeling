#!/bin/bash
#SBATCH --job-name=esm-procar2
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=../logs/esm_gpu_%j.out
#SBATCH --error=../logs/esm_gpu_%j.out

# ESM zero-shot scoring of the 114 proCAR2 single substitutions.
#
# A30 (24 GB) is requested rather than A100 because it is the most plentiful node
# type here and 3B in fp32 fits comfortably. P100 is deliberately avoided: sm_60
# support in recent CUDA torch builds is not something to discover at runtime.
#
# Weights land in $TORCH_HOME; keep them inside the project so the download is
# paid once and is visible to anyone re-running this.
#   650M ~2.5 GB, 3B ~11 GB, ESM-1v 5x650M ~12 GB

set -euo pipefail
P=/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/insilico-dms
export TORCH_HOME=$P/02_esm/torch_cache
mkdir -p "$TORCH_HOME"

nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv

# All three in one job so the size question is answered by measurement, not assertion.
"$P/envs/ml/bin/python" "$P/02_esm/score_esm.py" \
    --models esm2_t33_650M_UR50D esm2_t36_3B_UR50D esm1v_ensemble \
    --device cuda \
    --out "$P/02_esm/esm2_scores.csv"
