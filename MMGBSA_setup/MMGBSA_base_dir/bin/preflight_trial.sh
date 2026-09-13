#!/usr/bin/env bash
set -euo pipefail

NAME="${1:?Usage: bash bin/preflight_trial.sh TRIAL_NAME}"
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG="${PROJECT_ROOT}/trials/${NAME}/config.yaml"

export USE_CONDA_CACHE=0
module load python/miniforge-25.3.0

ENV_PATH="$(python "${PROJECT_ROOT}/scripts/config_get.py" "${CONFIG}" midway.env_path)"
ENV_PATH="$(eval echo "${ENV_PATH}")"
source activate "${ENV_PATH}"

python "${PROJECT_ROOT}/scripts/validate_trial.py" --config "${CONFIG}"
