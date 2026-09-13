#!/usr/bin/env bash
#SBATCH --job-name=rwMMGBSA
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-%A_%a.out
#SBATCH --error=slurm-%A_%a.err

set -euo pipefail

CONFIG="${1:?Config path is required}"
PROJECT_ROOT="${2:?Project root is required}"
SCRIPT_DIR="${PROJECT_ROOT}/scripts"

export USE_CONDA_CACHE=0
module load python/miniforge-25.3.0

ENV_PATH="$(python "${SCRIPT_DIR}/config_get.py" "${CONFIG}" midway.env_path)"
ENV_PATH="$(eval echo "${ENV_PATH}")"
source activate "${ENV_PATH}"

TCR="$(python "${SCRIPT_DIR}/config_get.py" "${CONFIG}" tcrs --index "${SLURM_ARRAY_TASK_ID}")"
TCR="$(printf "%02d" "$((10#${TCR}))")"

bash "${SCRIPT_DIR}/run_one_tcr.sh" "${CONFIG}" "${TCR}"
