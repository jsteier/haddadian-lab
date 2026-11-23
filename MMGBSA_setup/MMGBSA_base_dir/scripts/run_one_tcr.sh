#!/usr/bin/env bash
set -euo pipefail

CONFIG="${1:?Usage: run_one_tcr.sh CONFIG TCR}"
TCR="${2:?Usage: run_one_tcr.sh CONFIG TCR}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TRIAL_DIR="$(cd "$(dirname "${CONFIG}")" && pwd)"
OUTDIR="${TRIAL_DIR}/results/TCR_${TCR}"
PREP="${OUTDIR}/prepared"
RAW="${OUTDIR}/raw"

FULL_WORK="${OUTDIR}/work/full_chain"
DECOMP_WORK="${OUTDIR}/work/interface_decomp"

mkdir -p "${RAW}" "${PREP}"
rm -rf "${FULL_WORK}" "${DECOMP_WORK}"
mkdir -p "${FULL_WORK}" "${DECOMP_WORK}"

# ---------------------------------------------------------------------------
# Read dielectric settings.
#
# CUSTOM_DIELECTRIC=1 only when the config explicitly contains intdiel and/or
# extdiel. This means old intdiel=1 configs that do not contain these keys
# continue through the original direct-MMPBSA path.
# ---------------------------------------------------------------------------
readarray -t DIEL_INFO < <(
python - "${CONFIG}" <<'PY'
import sys
import yaml

with open(sys.argv[1]) as handle:
    cfg = yaml.safe_load(handle)

mm = cfg.get("mmgbsa", {})
custom = ("intdiel" in mm) or ("extdiel" in mm)

print("1" if custom else "0")
print(float(mm.get("intdiel", 1.0)))
print(float(mm.get("extdiel", 80.0)))
PY
)

CUSTOM_DIELECTRIC="${DIEL_INFO[0]}"
INTDIEL="${DIEL_INFO[1]}"
EXTDIEL="${DIEL_INFO[2]}"

echo "============================================================"
echo "TCR ${TCR}: PREPARATION"
echo "============================================================"
echo "Config: ${CONFIG}"
echo "Custom dielectric: ${CUSTOM_DIELECTRIC}"
echo "intdiel=${INTDIEL}"
echo "extdiel=${EXTDIEL}"

python "${SCRIPT_DIR}/prepare_tcr.py" \
    --config "${CONFIG}" \
    --tcr "${TCR}"

# ---------------------------------------------------------------------------
# Resolve all formatted paths through the same Python helper used by prepare.
# ---------------------------------------------------------------------------
readarray -t RESOLVED < <(
python - "${CONFIG}" "${TCR}" "${SCRIPT_DIR}" <<'PY'
import sys

sys.path.insert(0, sys.argv[3])

from common import load_config, path_for

cfg, cp = load_config(sys.argv[1])
tcr = sys.argv[2]

for key in [
    "solvated_prmtop",
    "complex_prmtop",
    "receptor_prmtop",
    "ligand_prmtop",
    "dcd",
]:
    print(path_for(cfg, cp, key, tcr))
PY
)

SOLVATED="${RESOLVED[0]}"
COMPLEX="${RESOLVED[1]}"
RECEPTOR="${RESOLVED[2]}"
LIGAND="${RESOLVED[3]}"
DCD="${RESOLVED[4]}"

# ---------------------------------------------------------------------------
# Generate and patch sander mdins for a dielectric trial.
#
# MMPBSA.py requires these generated files to keep their _MMPBSA_* names when
# -use-mdins is used, so each calculation is run in its own work directory.
# ---------------------------------------------------------------------------
make_and_patch_mdins () {
    local WORKDIR="$1"
    local INPUT="$2"
    local LABEL="$3"

    mkdir -p "${WORKDIR}"
    cd "${WORKDIR}"

    echo "Generating ${LABEL} sander mdin file(s)..."

    MMPBSA.py -O \
        -make-mdins \
        -i "${INPUT}" \
        -sp "${SOLVATED}" \
        -cp "${COMPLEX}" \
        -rp "${RECEPTOR}" \
        -lp "${LIGAND}" \
        -y "${DCD}" \
        > "${RAW}/${LABEL}_make_mdins.log" 2>&1

    python "${SCRIPT_DIR}/patch_mmpbsa_dielectric.py" \
        --directory "${WORKDIR}" \
        --intdiel "${INTDIEL}" \
        --extdiel "${EXTDIEL}"

    local SAVE_DIR="${PREP}/custom_mdins/${LABEL}"
    rm -rf "${SAVE_DIR}"
    mkdir -p "${SAVE_DIR}"

    cp -f _MMPBSA_gb*.mdin "${SAVE_DIR}/"

    echo "Saved patched mdin file(s) to:"
    echo "  ${SAVE_DIR}"

    grep -H -E "intdiel|extdiel" "${SAVE_DIR}"/_MMPBSA_gb*.mdin
}

# ===========================================================================
# FULL-CHAIN MM/GBSA
# ===========================================================================
echo "============================================================"
echo "TCR ${TCR}: FULL-CHAIN MM/GBSA"
echo "============================================================"

if [[ "${CUSTOM_DIELECTRIC}" == "1" ]]; then

    make_and_patch_mdins \
        "${FULL_WORK}" \
        "${PREP}/full_chain_mmgbsa.in" \
        "full_chain"

    (
        cd "${FULL_WORK}"

        MMPBSA.py -O \
            -use-mdins \
            -i "${PREP}/full_chain_mmgbsa.in" \
            -o "${RAW}/full_chain_FINAL_RESULTS.dat" \
            -eo "${RAW}/full_chain_frame_energies.csv" \
            -sp "${SOLVATED}" \
            -cp "${COMPLEX}" \
            -rp "${RECEPTOR}" \
            -lp "${LIGAND}" \
            -y "${DCD}" \
            > "${RAW}/full_chain_progress.log" 2>&1
    )

else

    (
        cd "${FULL_WORK}"

        MMPBSA.py -O \
            -i "${PREP}/full_chain_mmgbsa.in" \
            -o "${RAW}/full_chain_FINAL_RESULTS.dat" \
            -eo "${RAW}/full_chain_frame_energies.csv" \
            -sp "${SOLVATED}" \
            -cp "${COMPLEX}" \
            -rp "${RECEPTOR}" \
            -lp "${LIGAND}" \
            -y "${DCD}" \
            > "${RAW}/full_chain_progress.log" 2>&1
    )

fi

# ===========================================================================
# INTERFACE PER-RESIDUE DECOMPOSITION
# ===========================================================================
echo "============================================================"
echo "TCR ${TCR}: INTERFACE PER-RESIDUE DECOMPOSITION"
echo "============================================================"

if [[ "${CUSTOM_DIELECTRIC}" == "1" ]]; then

    make_and_patch_mdins \
        "${DECOMP_WORK}" \
        "${PREP}/interface_decomp_mmgbsa.in" \
        "interface_decomp"

    (
        cd "${DECOMP_WORK}"

        MMPBSA.py -O \
            -use-mdins \
            -i "${PREP}/interface_decomp_mmgbsa.in" \
            -o "${RAW}/interface_decomp_FINAL_RESULTS.dat" \
            -do "${RAW}/interface_decomp_FINAL_DECOMP.dat" \
            -eo "${RAW}/interface_decomp_frame_totals.csv" \
            -deo "${RAW}/interface_decomp_frame_energies.csv" \
            -sp "${SOLVATED}" \
            -cp "${COMPLEX}" \
            -rp "${RECEPTOR}" \
            -lp "${LIGAND}" \
            -y "${DCD}" \
            > "${RAW}/interface_decomp_progress.log" 2>&1
    )

else

    (
        cd "${DECOMP_WORK}"

        MMPBSA.py -O \
            -i "${PREP}/interface_decomp_mmgbsa.in" \
            -o "${RAW}/interface_decomp_FINAL_RESULTS.dat" \
            -do "${RAW}/interface_decomp_FINAL_DECOMP.dat" \
            -eo "${RAW}/interface_decomp_frame_totals.csv" \
            -deo "${RAW}/interface_decomp_frame_energies.csv" \
            -sp "${SOLVATED}" \
            -cp "${COMPLEX}" \
            -rp "${RECEPTOR}" \
            -lp "${LIGAND}" \
            -y "${DCD}" \
            > "${RAW}/interface_decomp_progress.log" 2>&1
    )

fi

# ===========================================================================
# GaMD REWEIGHTING
# ===========================================================================
echo "============================================================"
echo "TCR ${TCR}: GaMD REWEIGHTING"
echo "============================================================"

python "${SCRIPT_DIR}/reweight_results.py" \
    --config "${CONFIG}" \
    --tcr "${TCR}"

echo "TCR ${TCR} complete."
