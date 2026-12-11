#!/bin/bash
# =====================================================================================
# run_v130_test_chain.sh : stages C and D on the v1.2.0 Stage A farm test, with the v1.3.0
#                          photon energy correction ON (categorized, applied after pairing)
#
# Input: the v1.2.0 Stage A test production (outbending), 2 runs per target, made with
#   config/farm/v120_test/<T>.farm.json -> farm_v120_test/<T>/<run>/<job>/slim_*.root
#   LD2 18530, 18540; CxC 18470, 18825; Cu and Sn 18630, 19102.
# These slims carry g_sector, g_ecin_e, g_ecout_e, which the correction needs.
#
#   Config      config/cuts.json copied to $OUT/config/cuts.json with photon_energy_correction
#               .enabled = true (both polarities). config/cuts.json itself is never written.
#   B. Grid     NONE made: the shipped Grid A and Grid B (config/binning/), so the bins are the
#               bins of the full outbending results. 2 runs per target are too few for a grid.
#   C. Bin      stageB_bin per target with $OUT/config/cuts.json -> $OUT/binned/<T>.root
#   D. Extract  D.1 ratio, D.2 broadening (CxC/Cu/Sn vs LD2), D.3 bsa (all four), D.4 qa (LD2),
#               D.5 plots_results -> $OUT/results, $OUT/figs_qa, $OUT/figs_results.
#               --config $OUT/config, so the extraction reads the same cuts.json Stage B ran with.
#
# The slims were skimmed with the v1.2.0 cuts.json, so Stage B and the extraction report a
# config-hash mismatch with Stage A (the photon_energy_correction block changed); that is why
# every D step has --allow-unpublishable. Statistics are 2 runs per target: a test of the chain.
#
# Run (from anywhere, it moves to the repo root itself), one log for the whole run:
#   nohup bash analysis/scripts/run_v130_test_chain.sh >& analysis/logs/run_v130_test_chain.log &
#
# Stops at the first failing step (set -e); every step is timestamped. Re-running overwrites
# everything in $OUT.
# =====================================================================================
set -euo pipefail
cd /work/clas12/mtenorio/rgd-pi0

IN=/volatile/clas12/mtenorio/pi0/rgd-pi0/farm_v120_test   # Stage A output (input to C)
OUT=${OUT:-analysis/v130_test}                             # everything this script writes (override: OUT=...)
GA=config/binning/grid_A_q2_xb.json
GB=config/binning/grid_B_z_pt2.json
stamp() { echo; echo "=== $(date '+%F %T')  $* ==="; }

# -------------------------------------------------------------------------------------
# Inputs: 2 runs per target
# -------------------------------------------------------------------------------------
stamp "Inputs"
for t in LD2 CxC Cu Sn; do
  n=$(find $IN/$t -mindepth 1 -maxdepth 1 -type d -regex '.*/[0-9]+' | wc -l)
  nf=$(find $IN/$t -name 'slim_*.root' | wc -l)
  echo "$t: $n runs, $nf slims (expected 2 runs)"
  if [ "$n" -ne 2 ]; then echo "expected 2 runs for $t, found $n -- stopping"; exit 1; fi
done

# -------------------------------------------------------------------------------------
# Config: the shipped cuts.json with the correction switched on
# -------------------------------------------------------------------------------------
stamp "Config: $OUT/config/cuts.json (photon_energy_correction.enabled = true)"
mkdir -p $OUT/config
python3 -c "
import json
d = json.load(open('config/cuts.json'))
for p in ('outbending', 'inbending'):
        d['polarities'][p]['photon_energy_correction']['enabled'] = ${ENABLED:-True}
json.dump(d, open('$OUT/config/cuts.json', 'w'), indent=2)
"
CFG=$OUT/config/cuts.json
echo "B. Grid: none made, using $GA and $GB"

# -------------------------------------------------------------------------------------
# C. Bin
# -------------------------------------------------------------------------------------
mkdir -p $OUT/binned
for t in LD2 CxC Cu Sn; do
  args=()
  while IFS= read -r f; do args+=(--input "$f"); done < <(find $IN/$t -name 'slim_*.root' | sort)
  stamp "C. Bin: $t ($(( ${#args[@]} / 2 )) files)"
  ./build/src/stageB_bin/stageB_bin "${args[@]}" --output $OUT/binned/$t.root --config $CFG --grid-a $GA --grid-b $GB --threads 4
done

# -------------------------------------------------------------------------------------
# D. Extract
# -------------------------------------------------------------------------------------
export PYTHONPATH=python
G="--grid-a $GA --grid-b $GB"
C="--config $OUT/config"
mkdir -p $OUT/results

for t in CxC Cu Sn; do
  stamp "D.1 Extract, ratio: $t"
  python3 -m pi0.ratio --target $OUT/binned/$t.root --ld2 $OUT/binned/LD2.root $C $G --out $OUT/results/ratio_$t.csv --allow-unpublishable
done

for t in CxC Cu Sn; do
  stamp "D.2 Extract, broadening: $t"
  python3 -m pi0.broadening --target $OUT/binned/$t.root --ld2 $OUT/binned/LD2.root $C $G --out $OUT/results/broadening_$t.csv --allow-unpublishable
done

for t in LD2 CxC Cu Sn; do
  stamp "D.3 Extract, bsa: $t"
  python3 -m pi0.bsa --file $OUT/binned/$t.root $C $G --out $OUT/results/bsa_$t.csv --allow-unpublishable
done

stamp "D.4 Extract, qa: LD2"
python3 -m pi0.qa --file $OUT/binned/LD2.root $C $G --outdir $OUT/figs_qa --allow-unpublishable

stamp "D.5 Extract, plots_results"
python3 -m pi0.plots_results --results $OUT/results --outdir $OUT/figs_results

stamp "ALL DONE"
