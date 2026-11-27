#!/bin/bash
# run_hear_chain_part2.sh - Model chain, part 2 (after part 1 has written S7_multiverse_summary.csv): 87, 85, 86, 86b, 88g prep and groups 1-6, 88h, 88k (nb, struct, kh, review),
#  88X (A, B, C), 89g and 90. Comparison outcomes NCO=VISN,DEP66 (00_선별/01_스크립트/99S_prep.py).
SK="${ST_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}"; SC="$SK/01_스크립트"; L="$SK/04_분석/HEAR"; T=HEAR; RS="$SC/rslot.sh"; GR="${ST_GRAPH:?set ST_GRAPH to the principal adjacency graph file}"
TL="$L/run_hear_times.log"; RCLOG="$L/run_hear_rc.log"; LG="$L/logs"; mkdir -p "$LG"
rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }; tm(){ echo "- $1 $(date '+%F %T')" >> "$TL"; }
wl(){ while :; do l=$(sysctl -n vm.loadavg | awk '{print $2}'); awk -v l="$l" 'BEGIN{exit !(l<=12)}' && break; echo "[wait] load1 $l"; sleep 60; done; }
PIDS=(); NAMES=(); bgadd(){ PIDS+=("$1"); NAMES+=("$2"); }
waitall(){ local i rc; for i in "${!PIDS[@]}"; do wait "${PIDS[$i]}"; rc=$?; rcl "${NAMES[$i]}" "$rc"; done; PIDS=(); NAMES=(); }
chmod +x "$RS" "$0"; bash -n "$0" || { rcl tail_precheck_bash 1; exit 1; }
for f in 85_window_maps.R 88g_sens_suite.R 88h_ppc_varpart.R 88k_struct_kh.R 88X_hear_extra.R; do Rscript -e "invisible(parse('$SC/$f'))" || { rcl "tail_precheck_parse_$f" 1; exit 1; }; done
[ -f "$L/results_std3/S3_main_IRR.csv" ] || { rcl tail_precheck_S3 1; exit 1; }
rcl tail_precheck 0; tm "part 2 start"
while [ ! -f "$L/results_std3/S7_multiverse_summary.csv" ]; do sleep 30; done; tm "S7 summary present"
export TAG=$T ST_VER=std3 ST_THREADS=1 ST_GRAPH="$GR" SK_RSLOTS=2 NCO=VISN,DEP66
cd "$SC"
(cd "$SK" && python3 01_스크립트/87_window_grid.py $T std3) > "$LG/87.log" 2>&1; rcl 87_window_grid $?
wl; $RS Rscript 85_window_maps.R $T std3 > "$LG/85.log" 2>&1; rcl 85_window_maps $?
(cd "$SK" && python3 01_스크립트/86_yearly_maps_ehsa.py $T std3) > "$LG/86.log" 2>&1; rcl 86_yearly_maps_ehsa $?
(cd "$SK" && python3 01_스크립트/86b_ehsa_modified_mk_hear.py) > "$LG/86b.log" 2>&1; rcl 86b_ehsa_mk $?
tm "85 86 86b 87 done"
(cd "$SK" && python3 01_스크립트/88g_sens_prep.py $T std3 VISN,DEP66) > "$LG/88gprep.log" 2>&1; rcl 88g_sens_prep $?
for G in 1 2 3 4 5 6; do wl; GROUP=$G $RS Rscript 88g_sens_suite.R > "$LG/88g_$G.log" 2>&1 & bgadd $! "88g_$G"; sleep 2; done
wl; $RS Rscript 88h_ppc_varpart.R > "$LG/88h.log" 2>&1 & bgadd $! 88h
for G in nb struct kh review; do wl; $RS Rscript 88k_struct_kh.R $G > "$LG/88k_$G.log" 2>&1 & bgadd $! "88k_$G"; sleep 2; done
for X in A B C; do wl; EXG=$X $RS Rscript 88X_hear_extra.R > "$LG/88X_$X.log" 2>&1 & bgadd $! "88X_$X"; sleep 2; done
waitall
tm "sensitivity suite done"
(cd "$SK" && TAG=$T ST_VER=std3 python3 01_스크립트/89g_sens_combine.py $T std3) > "$LG/89g.log" 2>&1; rcl 89g_sens_combine $?
(cd "$L" && python3 90_hear_summary_numbers.py) > "$LG/90.log" 2>&1; rcl 90_summary_numbers $?
tm "part 2 done"; echo TAIL_DONE
