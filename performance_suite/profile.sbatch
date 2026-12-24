#!/bin/bash -l
# Slurm job: profile of the Monte Carlo temperature step of W4 (Phantom dump on a
# Voronoi mesh) for several mcfost binaries, to locate a timing difference found by
# benchmark.sbatch. Submitted by submit_ozstar.sh -P.
#
# For each repeat and each binary (interleaved):
#  - perf stat: cycles, instructions and front-end/memory counters (instructions
#    tell whether the compiler emits more work, cycles per instruction whether the
#    same work runs slower: code alignment, cache, aliasing)
#  - perf record: samples per function (perf report) and, for the first repeat,
#    per instruction of the hottest functions (perf annotate)
# VTune hotspots are used instead if perf is not available.
#
# Arguments: -b <label>=<binary> [...] [-n <repeats>] [-p <packets>] -o <output directory>
#
#SBATCH --job-name=mcfost-profile
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=4g
#SBATCH --time=1:00:00
#SBATCH --tmp=20G

set -e

[ -n "$JOB_SETUP_FILE" ] && source "$JOB_SETUP_FILE"

ulimit -s unlimited 2>/dev/null || ulimit -s hard
export MCFOST_UTILS=${MCFOST_UTILS:-$HOME/mcfost/utils}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-$(nproc)}
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_STACKSIZE=1024m

labels=() ; bins=() ; repeats=2 ; packets=3e7 ; out=
while getopts "b:n:p:o:" opt; do
    case $opt in
        b) labels+=("${OPTARG%%=*}") ; bins+=("${OPTARG#*=}") ;;
        n) repeats=$OPTARG ;;
        p) packets=$OPTARG ;;
        o) out=$OPTARG ;;
        *) echo "Usage: profile.sbatch -b <label>=<binary> [...] [-n <repeats>] [-p <packets>] -o <dir>" ; exit 1 ;;
    esac
done
[ ${#bins[@]} -ge 1 ] && [ -n "$out" ] || { echo "ERROR: -b and -o are needed" ; exit 1 ; }
mkdir -p "$out"

script_dir=${SLURM_SUBMIT_DIR:-$(pwd)}
test_data=$script_dir/../test_suite/test_data
[ -d "$test_data/discF_00500" ] || { echo "ERROR: $test_data/discF_00500 not found" ; exit 1 ; }

work=$(mktemp -d "${JOBFS:-${TMPDIR:-/tmp}}/mcfost_profile.XXXXXX")
trap 'rm -rf "$work"' EXIT   # also on failure (perf.data, VTune results)
sed -E -e "s/^[[:space:]]*[^[:space:]]+([[:space:]]+nbr_photons_eq_th)/  $packets\1/" \
    "$test_data/discF_00500/discF_00500.para" > "$work/phantom.para"

# profiler
tool=
if command -v perf > /dev/null && perf stat -e cycles:u -o /dev/null true 2> /dev/null ; then
    tool=perf
else
    module load vtune 2> /dev/null || true
    command -v vtune > /dev/null && tool=vtune
fi
[ -n "$tool" ] || { echo "ERROR: neither perf nor vtune is usable on $(hostname)" ; exit 1 ; }

# perf stat events: Skylake names first, generic ones if they are not known
events="cycles:u,instructions:u,branches:u,branch-misses:u,L1-dcache-load-misses:u,LLC-load-misses:u"
skl_events="$events,idq.dsb_uops:u,idq.mite_uops:u,frontend_retired.dsb_miss:u,machine_clears.memory_ordering:u,ld_blocks.store_forward:u,ld_blocks_partial.address_alias:u"
if [ $tool = perf ] && perf stat -e "$skl_events" -o /dev/null true 2> /dev/null ; then
    events=$skl_events
fi

{
    echo "# host: $(hostname)"
    echo "# cpu: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ *//')"
    echo "# slurm_job: ${SLURM_JOB_ID:-none}"
    echo "# compiler: ${BENCHMARK_COMPILER:-unknown}"
    echo "# omp_num_threads: $OMP_NUM_THREADS"
    echo "# packets: $packets"
    echo "# repeats: $repeats"
    echo "# tool: $tool $( [ $tool = perf ] && perf --version )"
    echo "# events: $events"
    for i in "${!bins[@]}"; do echo "# binary: ${labels[$i]} ${bins[$i]}" ; done
} > "$out/info.txt"
cat "$out/info.txt"

run_mcfost() { # <binary> <run directory> [profiler command ...]
    local bin=$1 dir=$2 ; shift 2
    rm -rf "$dir" ; mkdir -p "$dir" ; cd "$dir"
    "$@" "$bin" "$work/phantom.para" -phantom "$test_data/discF_00500/discF_00500" \
         -not_random_Voronoi -no_SED -timing > mcfost.log 2>&1
    cd "$work"
}

for r in $(seq 1 "$repeats"); do
    for i in "${!bins[@]}"; do
        label=${labels[$i]} ; bin=${bins[$i]}
        echo "repeat $r: $label"
        if [ $tool = perf ]; then
            run_mcfost "$bin" "$work/run" perf stat -x, -e "$events" -o "$out/stat_${label}_r$r.csv" --
            grep -i "mc_temperature\|temperature calculation complete" "$work/run/mcfost.log" > "$out/time_stat_${label}_r$r.txt" || true
            run_mcfost "$bin" "$work/run" perf record -e cycles:u -F 999 -o "$work/perf.data" --
            grep -i "mc_temperature\|temperature calculation complete" "$work/run/mcfost.log" > "$out/time_record_${label}_r$r.txt" || true
            perf report -i "$work/perf.data" --stdio --no-children --sort symbol -n --percent-limit 0.05 \
                 > "$out/report_${label}_r$r.txt" 2> /dev/null
            if [ "$r" = 1 ]; then
                # instruction-level profile of the 8 hottest functions
                perf report -i "$work/perf.data" --stdio --no-children --sort symbol -n 2> /dev/null | \
                    awk '/^ *[0-9.]+%/ {sub(/^.*\] /,""); print}' | head -8 > "$work/top.txt"
                n=0
                while read -r sym; do
                    n=$((n+1))
                    perf annotate -i "$work/perf.data" --stdio "$sym" \
                         > "$out/annotate_${label}_$n.txt" 2> /dev/null || true
                done < "$work/top.txt"
            fi
            rm -f "$work/perf.data"
        else
            run_mcfost "$bin" "$work/run" vtune -collect hotspots -r "$work/vt" --
            grep -i "mc_temperature\|temperature calculation complete" "$work/run/mcfost.log" > "$out/time_record_${label}_r$r.txt" || true
            vtune -report hotspots -r "$work/vt" -group-by function -format csv -csv-delimiter tab \
                  -report-output "$out/report_${label}_r$r.tsv" > /dev/null
            rm -rf "$work/vt"
        fi
    done
done

echo "Profiles in $out"
