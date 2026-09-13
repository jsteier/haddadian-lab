#!/usr/bin/env bash
#SBATCH --job-name=rwMMGBSA-agg
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=aggregate-%j.out
#SBATCH --error=aggregate-%j.err

set -euo pipefail

CONFIG="${1:?Config path is required}"
PROJECT_ROOT="${2:?Project root is required}"
SCRIPT_DIR="${PROJECT_ROOT}/scripts"

export USE_CONDA_CACHE=0
module load python/miniforge-25.3.0

ENV_PATH="$(python "${SCRIPT_DIR}/config_get.py" "${CONFIG}" midway.env_path)"
ENV_PATH="$(eval echo "${ENV_PATH}")"
source activate "${ENV_PATH}"

python "${SCRIPT_DIR}/aggregate_trial.py" --config "${CONFIG}"
