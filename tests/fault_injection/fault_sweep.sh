#!/bin/bash
# PROTOTYPE: fault-injection sweep, for issue #7790.
#
# How to run it:
#   1. Build flow_blackoil (or flow_distribute_z) from this branch.
#   2. Optional: see which sites a case reaches. Each rank prints
#      "FAULT-SITE rank <r> <site> <count>" at exit:
#        OPM_FAULT_INJECT=list mpirun -np 2 -x OPM_FAULT_INJECT \
#            builds/<dir>/bin/flow_blackoil SPE1CASE1.DATA
#   3. Run the sweep (it does the list run itself):
#        tests/fault_injection/fault_sweep.sh builds/<dir>/bin/flow_blackoil \
#            /path/to/opm-tests/spe1/SPE1CASE1.DATA 2 sweep-spe1
#      and read sweep-spe1/results.tsv. A single site by hand:
#        OPM_FAULT_INJECT=<file:line>:<rank>[:<hit>[:logic|runtime|numerical]]
#        OPM_FAULT_INJECT=<file:line>@<WELL>:all   (the ranks owning WELL throw)
#
#   fault_sweep.sh <flow> <deck> <np> <outdir> [rank] [type] [jobs] [timeout] [-- flow args...]
#
# 1. Runs the case once with OPM_FAULT_INJECT=list, to find the sites that
#    rank <rank> reaches ("all": the sites rank 0 reaches).
# 2. Runs it once per site, under a time limit, <jobs> runs at a time:
#    - a region site "file:line": OPM_FAULT_INJECT=<site>:<rank>:1:<type>
#    - a well site "file:line@WELL": one well per site, preferring a well
#      that rank 0 does not own; OPM_FAULT_INJECT=<site@WELL>:all:1:<type>,
#      so that every owner of the well throws, and only they.
# 3. Writes <outdir>/results.tsv: site, outcome, exit code, seconds, detail.
#
# Outcomes:
#   NOT_FIRED  the injected throw did not happen
#   FINISHED   the run ended with exit code 0 after the throw
#   CLEAN      exit code != 0, no sign of a divergence
#   DIVERGENT  the safety net of PR 7700 aborted: the other ranks did not
#              arrive within --parallel-failure-timeout
#   MPI_ERROR  an MPI error such as MPI_ERR_TRUNCATE
#   HANG       killed by the time limit
set -u
FLOW=$1; DECK=$2; NP=$3; OUT=$4; shift 4
RANK=1; TYPE=logic; JOBS=8; LIMIT=300
[ $# -gt 0 ] && [ "$1" != "--" ] && { RANK=$1; shift; }
[ $# -gt 0 ] && [ "$1" != "--" ] && { TYPE=$1; shift; }
[ $# -gt 0 ] && [ "$1" != "--" ] && { JOBS=$1; shift; }
[ $# -gt 0 ] && [ "$1" != "--" ] && { LIMIT=$1; shift; }
[ $# -gt 0 ] && [ "$1" = "--" ] && shift
FLOW_ARGS="$*"
NET_TIMEOUT=10   # --parallel-failure-timeout, seconds

mkdir -p "$OUT"
export OMP_NUM_THREADS=1

run_one() {   # <dir> <spec>
    local dir=$1 spec=$2
    mkdir -p "$dir"
    local t0=$(date +%s.%N)
    OPM_FAULT_INJECT="$spec" timeout -k 10 "$LIMIT" \
        mpirun -np "$NP" --bind-to none -x OPM_FAULT_INJECT -x OMP_NUM_THREADS \
        "$FLOW" "$DECK" --output-dir="$dir" \
        --parallel-failure-timeout=$NET_TIMEOUT $FLOW_ARGS > "$dir/log.txt" 2>&1
    local rc=$?
    local t1=$(date +%s.%N)
    echo "$rc $(python3 -c "print(f'{$t1-$t0:.1f}')")" > "$dir/rc.txt"
    echo "$spec" > "$dir/spec.txt"
}

if [ ! -f "$OUT/list/rc.txt" ]; then
    run_one "$OUT/list" list
fi
read rc secs < "$OUT/list/rc.txt"
echo "list run: exit $rc, $secs s"
LIST_RANK=$RANK; [ "$RANK" = all ] && LIST_RANK=0
# One line per site to run: "<site> <spec>".
# Region sites: those that rank LIST_RANK reached. Well sites: from any
# rank, one well per site, preferring a well that rank 0 does not own.
grep -a "^FAULT-SITE rank " "$OUT/list/log.txt" | awk '{print $3, $4}' | \
python3 -c '
import sys
list_rank, rank, typ = sys.argv[1], sys.argv[2], sys.argv[3]
regions, wells = set(), {}
for line in sys.stdin:
    r, s = line.split()
    if "@" in s:
        base, well = s.split("@", 1)
        wells.setdefault(base, set()).add((r == "0", well, s))
    elif r == list_rank:
        regions.add(s)
for s in sorted(regions):
    print(s, f"{s}:{rank}:1:{typ}")
for base in sorted(wells):
    s = min(wells[base])[2]
    print(s, f"{s}:all:1:{typ}")
' "$LIST_RANK" "$RANK" "$TYPE" > "$OUT/sites.txt"
echo "$(wc -l < "$OUT/sites.txt") sites to run ($(grep -c @ "$OUT/sites.txt") well sites)"

export -f run_one
export NP FLOW DECK LIMIT NET_TIMEOUT FLOW_ARGS
while read site spec; do
    d="$OUT/runs/${site//[:.@]/_}"
    [ -f "$d/rc.txt" ] || printf '%s\t%s\n' "$d" "$spec"
done < "$OUT/sites.txt" | \
    xargs -P "$JOBS" -L 1 bash -c 'run_one "$0" "$1"'

printf "site\toutcome\texit\tseconds\tdetail\n" > "$OUT/results.tsv"
while read site spec; do
    d="$OUT/runs/${site//[:.@]/_}"
    read rc secs < "$d/rc.txt"
    log="$d/log.txt"
    detail=""
    if ! grep -aq "FAULT-INJECT:" "$log"; then
        outcome=NOT_FIRED
    elif [ "$rc" = 124 ] || [ "$rc" = 137 ]; then
        outcome=HANG
    elif grep -aq "did not report a failure within" "$log"; then
        outcome=DIVERGENT
        detail=$(grep -ao "did not report a failure within [^)]*)" "$log" | head -1 \
                 | sed 's/.*(//; s/)//')
    elif grep -aqE "MPI_ERR_[A-Z]+" "$log"; then
        outcome=MPI_ERROR
        detail=$(grep -aoE "MPI_ERR_[A-Z]+" "$log" | head -1)
    elif [ "$rc" = 0 ]; then
        outcome=FINISHED
    else
        outcome=CLEAN
    fi
    printf "%s\t%s\t%s\t%s\t%s\n" "$site" "$outcome" "$rc" "$secs" "$detail" >> "$OUT/results.tsv"
done < "$OUT/sites.txt"
column -t -s $'\t' "$OUT/results.tsv"
echo
cut -f2 "$OUT/results.tsv" | tail -n +2 | sort | uniq -c
