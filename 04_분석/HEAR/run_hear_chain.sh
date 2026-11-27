#!/bin/bash
# run_hear_chain.sh - Model chain, part 1: VIF gate, 81 (principal model, multiverse in 4 blocks and merge), 81R, sensitivity versions (80 panel + 81 light).
#  Requires ST_GRAPH. R jobs run through rslot.sh with one INLA thread; return codes go to run_hear_rc.log.
SK="${ST_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}"; SC="$SK/01_스크립트"; L="$SK/04_분석/HEAR"; T=HEAR; RS="$SC/rslot.sh"; GR="${ST_GRAPH:?set ST_GRAPH to the principal adjacency graph file}"
TL="$L/run_hear_times.log"; RCLOG="$L/run_hear_rc.log"; LG="$L/logs"; mkdir -p "$LG"
rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }; tm(){ echo "- $1 $(date '+%F %T')" >> "$TL"; }
wl(){ while :; do l=$(sysctl -n vm.loadavg | awk '{print $2}'); awk -v l="$l" 'BEGIN{exit !(l<=12)}' && break; echo "[wait] load1 $l"; sleep 60; done; }
PIDS=(); NAMES=(); bgadd(){ PIDS+=("$1"); NAMES+=("$2"); }
waitall(){ local i rc; for i in "${!PIDS[@]}"; do wait "${PIDS[$i]}"; rc=$?; rcl "${NAMES[$i]}" "$rc"; done; PIDS=(); NAMES=(); }
chmod +x "$RS" "$0"; bash -n "$0" || { rcl precheck_bash 1; exit 1; }
for f in 81_fit_inla_hear.R 81R_hear_refit_lik.R; do Rscript -e "invisible(parse('$SC/$f'))" || { rcl "precheck_parse_$f" 1; exit 1; }; done
grep -q ST_MV_RANGE "$SC/81_fit_inla_hear.R" || { rcl precheck_mvrange 1; exit 1; }
rcl precheck 0; tm "start (prechecks passed)"
export TAG=$T ST_VER=std3 ST_THREADS=1 ST_GRAPH="$GR" SK_RSLOTS=2
cd "$SC"
python3 - "$L/panel_INFO_HEAR_std3.json" <<'PYEOF' || { rcl vif_gate 1; echo "VIF GATE FAILED"; exit 1; }
import json,sys; J=json.load(open(sys.argv[1])); o=J.get("vif_over_threshold",[]); print("vif_over_threshold",o,"vif_dropped",J.get("vif_dropped")); sys.exit(1 if o else 0)
PYEOF
rcl vif_gate 0
wl; ST_MV_DEFER=1 ST_MV_PARTS=4 $RS Rscript 81_fit_inla_hear.R $T > "$LG/81_main.log" 2>&1 & P81=$!
while [ ! -f "$L/results_std3/S7_multiverse_specs.csv" ]; do sleep 5; kill -0 $P81 2>/dev/null || break; done
for R in 1-50 51-100 101-150 151-200; do wl; ST_MV_RANGE=$R $RS Rscript 81_fit_inla_hear.R $T > "$LG/81_mv_$R.log" 2>&1 & bgadd $! "81_mv_$R"; sleep 3; done
MVP=("${PIDS[@]}"); MVN=("${NAMES[@]}"); PIDS=(); NAMES=()
wl; $RS Rscript 81R_hear_refit_lik.R $T > "$LG/81R.log" 2>&1 & bgadd $! 81R_refit_lik
for V in s577 s2 sc y1317 x2011 pa; do (cd "$SK" && ST_VER=$V python3 01_스크립트/80_build_disease_panel_v.py $T) > "$LG/80_$V.log" 2>&1; rcl "80_$V" $?; done
for V in s577 s2 sc y1317 x2011 pa; do wl; ( if [ $V = s577 ]; then unset ST_GRAPH; fi; ST_VER=$V ST_MV_N=2 ST_SENS_LITE=1 $RS Rscript 81_fit_inla_hear.R $T ) > "$LG/81_$V.log" 2>&1 & bgadd $! "81_$V"; sleep 2; done
wait $P81; rc=$?; rcl 81_main_S1-S6_S9 $rc; tm "81 principal model (S1-S6, S9) done rc=$rc"; [ $rc -eq 0 ] || { echo "81 FAILED"; exit 1; }
for i in "${!MVP[@]}"; do wait "${MVP[$i]}"; rcl "${MVN[$i]}" $?; done; tm "multiverse blocks done"
ST_MV_PARTS=4 $RS Rscript 81_fit_inla_hear.R $T > "$LG/81_merge.log" 2>&1; rc=$?; rcl 81_S7_merge $rc; tm "81 S7 merge done rc=$rc"
waitall; tm "part 1 done"; echo MAIN_DONE
