#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: bash setup_mmgbsa_env.sh /path/to/env/"
    exit 1
fi

ENV_PATH="$1"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export USE_CONDA_CACHE=0
module load python/miniforge-25.3.0

mkdir -p "$(dirname "${ENV_PATH}")"

if [[ -d "${ENV_PATH}" ]]; then
    echo "Environment already exists: ${ENV_PATH}"
    echo "To recreate it, remove that directory first."
    exit 0
fi

mamba env create \
    --prefix "${ENV_PATH}" \
    --file "${SCRIPT_DIR}/environment.yml"

echo
echo "Created environment:"
echo "  ${ENV_PATH}"
echo
echo "Activate on Midway with:"
echo "  export USE_CONDA_CACHE=0"
echo "  module load python/miniforge-25.3.0"
echo "  source activate ${ENV_PATH}"
