#!/usr/bin/env bash
set -euo pipefail

FEL_ROOT="${1:?FEL root}"
TCR="${2:?TCR, e.g. 06}"
TRIAL="${3:?trial, e.g. 1}"
FEL_ROOT="$(cd "$FEL_ROOT" && pwd)"

SCRIPT_DIR="${FEL_ROOT}/scripts"
SYS="${FEL_ROOT}/systems/${TCR}_${TRIAL}"
COORD="${SYS}/coordinates/${TCR}_${TRIAL}_Full_TCR_RMSD_vs_Interface_RMSD.dat"
WEIGHTS="${SYS}/inputs/weights.dat"
RESULT="${SYS}/results/Full_TCR_RMSD_vs_Interface_RMSD"
mkdir -p "$RESULT" "${SYS}/logs"

if [[ -f "${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed-v2.py" ]]; then
  PYR="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed-v2.py"
else
  PYR="${SCRIPT_DIR}/PyReweighting-2D-RMSD-fixed.py"
fi

if [[ -f "${SCRIPT_DIR}/plot_single_smooth_fel_sharp_edges.py" ]]; then
  PLOT="${SCRIPT_DIR}/plot_single_smooth_fel_sharp_edges.py"
else
  PLOT="${SCRIPT_DIR}/plot_single_smooth_fel.py"
fi

for f in "$COORD" "$WEIGHTS" "$PYR" "$PLOT"; do
  [[ -f "$f" ]] || { echo "Missing: $f"; exit 1; }
done

N1=$(grep -v '^[[:space:]]*#' "$COORD" | awk 'NF>=2{n++} END{print n+0}')
N2=$(awk 'NF>=3{n++} END{print n+0}' "$WEIGHTS")
[[ "$N1" -eq "$N2" ]] || { echo "Coordinate rows ($N1) != weight rows ($N2)"; exit 1; }

IDS=(06 07 08 09 10 11 12 13 14 15 16)
FILES=()
for id in "${IDS[@]}"; do
  f="${FEL_ROOT}/systems/${id}_${TRIAL}/coordinates/${id}_${TRIAL}_Full_TCR_RMSD_vs_Interface_RMSD.dat"
  [[ -f "$f" ]] || { echo "Generate all 11 coordinate files first. Missing $f"; exit 1; }
  FILES+=("$f")
done

read RX0 RX1 RY0 RY1 < <(
awk '!/^#/ && NF>=2{
 if(!s){xmin=$1;xmax=$1;ymin=$2;ymax=$2;s=1}
 if($1<xmin)xmin=$1;if($1>xmax)xmax=$1;
 if($2<ymin)ymin=$2;if($2>ymax)ymax=$2
} END{print xmin,xmax,ymin,ymax}' "${FILES[@]}"
)

DX=0.30
DY=0.30
XMIN=$(awk -v x="$RX0" -v d="$DX" 'BEGIN{v=int((x-d)/d)*d;if(v<0)v=0;print v}')
XMAX=$(awk -v x="$RX1" -v d="$DX" 'BEGIN{z=(x+d)/d;i=int(z);if(z>i)i++;print i*d}')
YMIN=$(awk -v x="$RY0" -v d="$DY" 'BEGIN{v=int((x-d)/d)*d;if(v<0)v=0;print v}')
YMAX=$(awk -v x="$RY1" -v d="$DY" 'BEGIN{z=(x+d)/d;i=int(z);if(z>i)i++;print i*d}')

echo "Shared axes: TCR RMSD $XMIN-$XMAX A; interface RMSD $YMIN-$YMAX A"

PREFIX="${TCR}_${TRIAL}_Full_TCR_RMSD_vs_Interface_RMSD_FES_CE2"

cd "$RESULT"
LOCAL="$(basename "$COORD")"
ln -sfn "$COORD" "$LOCAL"

python "$PYR" \
  -input "$LOCAL" \
  -weight "$WEIGHTS" \
  -job amdweight_CE \
  -T 300 \
  -cutoff 5 \
  -discX "$DX" \
  -discY "$DY" \
  -Xdim "$XMIN" "$XMAX" \
  -Ydim "$YMIN" "$YMAX" \
  -Emax 40 \
  -title "${TCR}_${TRIAL} Full TCR RMSD vs Interface RMSD" \
  -xlab "Full TCR alpha+beta backbone RMSD (A)" \
  -ylab "Interface backbone RMSD (A)"

mv -f "pmf-c2-${LOCAL}.xvg" "${PREFIX}.xvg"
[[ ! -f 2D_Free_energy_surface.png ]] || mv -f 2D_Free_energy_surface.png "${PREFIX}_raw.png"

python "$PLOT" \
  --input "${PREFIX}.xvg" \
  --output "${PREFIX}.png" \
  --title "${TCR}_${TRIAL} Full TCR RMSD vs Interface RMSD" \
  --xlabel "Full TCR alpha+beta backbone RMSD (A)" \
  --ylabel "Interface backbone RMSD (A)" \
  --xmin "$XMIN" --xmax "$XMAX" \
  --ymin "$YMIN" --ymax "$YMAX" \
  --vmin 0 --vmax 40 \
  --sigma 0.8

echo "Saved ${RESULT}/${PREFIX}.png"
