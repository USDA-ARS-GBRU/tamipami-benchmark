#!/usr/bin/env bash
# Run the unmodified HT-PAMDA pipeline (branch `master`) on lane subsets.
#
#   ALL = lanes 1-4 (validation: must reproduce htpamda/normalization_comparison/figures/rates_original.csv)
#   A   = lanes 1,3
#   B   = lanes 2,4
#
# Nothing in HT-PAMDA is edited: the pipeline is checked out in a throwaway git worktree of `master`
# and driven by htpamda_lane_driver.py, which changes only where the reads are.
#
# Usage:  conda activate htpamdaenv; bash 02_run_htpamda_lane_splits.sh [work_dir]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=${HTPAMDA_REPO:?set HTPAMDA_REPO to a clone of github.com/USDA-ARS-GBRU/HT-PAMDA (branch master and the example FASTQs)}
WORK=${1:-$(mktemp -d)}; mkdir -p "$WORK"; WORK=$(cd "$WORK" && pwd)
OUT="$HERE/results/htpamda_lane_halves"; mkdir -p "$OUT"

git -C "$REPO" worktree add --detach "$WORK/master" master >/dev/null
trap 'git -C "$REPO" worktree remove --force "$WORK/master" 2>/dev/null || true' EXIT
echo "HT-PAMDA code: master @ $(git -C "$WORK/master" rev-parse --short HEAD)" | tee "$OUT/provenance.txt"

for spec in ALL:1,2,3,4 A:1,3 B:2,4; do
  label=${spec%%:*}; lanes=${spec##*:}
  echo "== $label (lanes $lanes)"
  (cd "$WORK/master/code" && python "$HERE/htpamda_lane_driver.py" "$label" "$lanes" "$REPO" > "$WORK/$label.log" 2>&1) \
    || { tail -20 "$WORK/$label.log"; exit 1; }
  cp "$WORK/master/output/${label}_pamda/PAM_start_0_length_4/PAMDA_3_rates.csv" "$OUT/rates_lanes_${label}.csv"
done
python - "$REPO" "$OUT" "$HERE" <<'PY' | tee -a "$OUT/provenance.txt"
import sys, pandas as pd
repo, out, here = sys.argv[1:]
a = pd.read_csv(f"{here}/../normalization_comparison/figures/rates_original.csv")
b = pd.read_csv(f"{out}/rates_lanes_ALL.csv")
same = (a.shape == b.shape) and a["PAM"].equals(b["PAM"]) and \
       all(abs(a["Rate_Constant_k"] - b["Rate_Constant_k"]) <= 1e-12 * a["Rate_Constant_k"].abs())
print("validation: driver on all 4 lanes reproduces published original rates exactly:", same)
PY
