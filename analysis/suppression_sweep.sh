#!/usr/bin/env bash
# Runs the male-release suppression sweep with gyp_sim_spat_v3 in scenario mode.
#
#   analysis/suppression_sweep.sh SIM INPUT_DIR OUT_DIR [JOBS]
#
# SIM        compiled gyp_sim_spat_v3
# INPUT_DIR  folder with gyp_sim_spat_inits.txt and the files it names, plus hdate3.txt
# OUT_DIR    one sub-folder per run is created here, holding summary.txt (daily totals)
# JOBS       runs in parallel (default 7)
#
# For each occupied fraction P, release fraction X (X = 0 is the no-release control) and seed,
# males are released weekly from day RELEASE_START, 6 times, MALES per release patch. Runs already
# finished (summary.txt present) are skipped, so an interrupted sweep can be restarted.
#
# Environment overrides (defaults in brackets): RELEASE_START (100), DAYS (300), MALES (1000),
# P_VALUES ("0.05 0.2 0.5 1"), X_VALUES, SEEDS ("1 2 3"). For example
#   RELEASE_START=400 DAYS=650 P_VALUES="0.2 0.5 1" analysis/suppression_sweep.sh ...
set -euo pipefail

export SIM=$(realpath "$1")
export IN=$(realpath "$2")
OUT=$3
JOBS=${4:-7}
export RELEASE_START=${RELEASE_START:-100}
export DAYS=${DAYS:-300}
export MALES=${MALES:-1000}

P_VALUES=${P_VALUES:-"0.05 0.2 0.5 1"}
X_VALUES=${X_VALUES:-"0 0.0025 0.005 0.01 0.02 0.03 0.05 0.075 0.1 0.15 0.2 0.3 0.5"}
SEEDS=${SEEDS:-"1 2 3"}

mkdir -p "$OUT"
for p in $P_VALUES; do for x in $X_VALUES; do for s in $SEEDS; do
  echo "$p $x $s"
done; done; done |
  xargs -P "$JOBS" -L 1 bash -c '
    d="$0/P$1_X$2_s$3"
    [ -f "$d/summary.txt" ] && exit 0
    mkdir -p "$d" && cp "$IN"/* "$d"/ && cd "$d"
    "$SIM" --occupied "$1" --release-frac "$2" --seed "$3" --days "$DAYS" \
      --release-start "$RELEASE_START" --males "$MALES" \
      --summary summary.tmp --no-house-output < gyp_sim_spat_inits.txt > /dev/null 2> stderr.txt
    mv summary.tmp summary.txt
    echo "done P=$1 X=$2 seed=$3"
  ' "$OUT"
