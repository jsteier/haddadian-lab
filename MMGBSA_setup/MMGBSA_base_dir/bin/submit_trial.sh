#!/usr/bin/env bash
set -euo pipefail

NAME="${1:?Usage: bash bin/submit_trial.sh TRIAL_NAME}"
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TRIAL_DIR="${PROJECT_ROOT}/trials/${NAME}"
CONFIG="${TRIAL_DIR}/config.yaml"

if [[ ! -f "${CONFIG}" ]]; then
    echo "Missing config: ${CONFIG}"
    exit 2
fi

export USE_CONDA_CACHE=0
module load python/miniforge-25.3.0

ENV_PATH="$(python "${PROJECT_ROOT}/scripts/config_get.py" "${CONFIG}" midway.env_path)"
ENV_PATH="$(eval echo "${ENV_PATH}")"
source activate "${ENV_PATH}"

python "${PROJECT_ROOT}/scripts/validate_trial.py" --config "${CONFIG}"

N="$(python - "${CONFIG}" <<'PY'
import sys, yaml
with open(sys.argv[1]) as f:
    cfg = yaml.safe_load(f)
print(len(cfg["tcrs"]))
PY
)"

ACCOUNT="$(python "${PROJECT_ROOT}/scripts/config_get.py" "${CONFIG}" midway.account)"
PARTITION="$(python "${PROJECT_ROOT}/scripts/config_get.py" "${CONFIG}" midway.partition)"
TIME="$(python "${PROJECT_ROOT}/scripts/config_get.py" "${CONFIG}" midway.time)"
MEM="$(python "${PROJECT_ROOT}/scripts/config_get.py" "${CONFIG}" midway.mem)"

SBATCH_ARGS=(
    "--parsable"
    "--account=${ACCOUNT}"
    "--time=${TIME}"
    "--mem=${MEM}"
#    "--array=0-$((N-1))"
    "--array=6"
    "--chdir=${TRIAL_DIR}"
)

if [[ -n "${PARTITION}" ]]; then
    SBATCH_ARGS+=("--partition=${PARTITION}")
fi

ARRAY_JOB="$(
    sbatch "${SBATCH_ARGS[@]}" \
        "${PROJECT_ROOT}/slurm/mmgbsa_array.sbatch" \
        "${CONFIG}" "${PROJECT_ROOT}"
)"

AGG_ARGS=(
    "--parsable"
    "--account=${ACCOUNT}"
    "--time=01:00:00"
    "--mem=4G"
    "--dependency=afterok:${ARRAY_JOB}"
    "--chdir=${TRIAL_DIR}"
)
if [[ -n "${PARTITION}" ]]; then
    AGG_ARGS+=("--partition=${PARTITION}")
fi

AGG_JOB="$(
    sbatch "${AGG_ARGS[@]}" \
        "${PROJECT_ROOT}/slurm/aggregate.sbatch" \
        "${CONFIG}" "${PROJECT_ROOT}"
)"

echo "Submitted MM/GBSA array job: ${ARRAY_JOB}"
echo "Submitted dependent aggregate job: ${AGG_JOB}"
