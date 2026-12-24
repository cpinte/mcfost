#!/bin/bash
# Submits the wall-clock benchmark (or a profile, -P) on OzSTAR (run it yourself,
# needs ssh access). Resolves the git references locally then, in a single ssh
# connection, copies the scripts of this checkout and runs ozstar_remote.sh on the
# login node: builds each commit once per compiler and submits one job per compiler.
# The commits must be pushed to GitHub. Settings in ozstar.conf.
#
# Usage: submit_ozstar.sh [-c "<compilers>"] [-n <repeats>] [-w "<workloads>"] [-P [-p <packets>]]
#                         [-t <tag>='<make options>' ...] <baseline ref> <candidate ref> [...]
#   e.g. submit_ozstar.sh -c "ifort gfortran" -n 6 -w "W1 W4" origin/main photon-packet
#   -t: build variant: <ref>+<tag> is built with the make options of the compiler plus
#       '<make options>' (all compilers of the submission), in build/<sha>-<compiler>-<tag>;
#       label <ref>-<short sha>-<tag>. Tags: letters, digits, _. e.g. (ifort only)
#       -c ifort -t jcc='FC="ifort -mbranches-within-32B-boundaries"' origin/main origin/main+jcc
#   -c: compilers (default: COMPILERS of ozstar.conf, otherwise ifort); one build and
#       one job per compiler, timings are only compared within a job
#   -P: profile of W4 (profile.sbatch: optimisation reports, perf counters and samples)
#       instead of the benchmark; -p: packets (default 3e7); -n: repeats (default 2)
# Labels are <ref>-<short sha>[-<tag>]; the first reference is the baseline. Binaries
# older than the -timing option only get the total wall time.
# Results: fetch_ozstar.sh, then compare_benchmark.py (one results file per compiler).

set -e

# shellcheck source=ozstar_common.sh
source "$(cd "$(dirname "$0")" && pwd)/ozstar_common.sh"

mode=benchmark
repeats=
packets=3e7
workloads="W1 W2 W3 W4 W5"
compilers=${COMPILERS:-ifort}
tags=()
while getopts "c:n:w:p:t:Ph" opt; do
    case $opt in
        c) compilers=$OPTARG ;;
        n) repeats=$OPTARG ;;
        w) workloads=$OPTARG ;;
        p) packets=$OPTARG ;;
        P) mode=profile ;;
        t) [[ "$OPTARG" =~ ^[A-Za-z0-9_]+= ]] || { echo "ERROR: -t <tag>='<make options>', tag of letters, digits and _" ; exit 1 ; }
           tags+=("$OPTARG") ;;
        *) sed -n '2,22p' "$0" ; exit 1 ;;
    esac
done
shift $((OPTIND-1))
[ $# -ge 1 ] || { sed -n '2,22p' "$0" ; exit 1 ; }
if [ -z "$repeats" ]; then
    if [ $mode = profile ]; then repeats=2 ; else repeats=3 ; fi
fi

git -C "$script_dir" fetch -q origin
pairs=()
for arg in "$@"; do
    ref=${arg%+*} ; tag=
    if [ "$ref" != "$arg" ]; then
        tag=${arg##*+}
        printf '%s\n' "${tags[@]}" | grep -q "^$tag=" || { echo "ERROR: $arg: tag $tag not defined with -t" ; exit 1 ; }
    fi
    sha=$(git -C "$script_dir" rev-parse --verify "$ref^{commit}") || { echo "ERROR: unknown reference $ref" ; exit 1 ; }
    if [ -z "$(git -C "$script_dir" branch -r --contains "$sha" 2>/dev/null)" ]; then
        echo "ERROR: $ref ($sha) is not on GitHub: push it first" ; exit 1
    fi
    # label=sha=tag (tag empty: default build)
    pairs+=("$(echo "$ref" | tr '/' '_')-${sha:0:7}${tag:+-$tag}=$sha=$tag")
done

# scripts of this checkout (the commits may predate them) and the settings of this
# submission (submission.conf, read by ozstar_remote.sh), sent in the ssh connection
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
for f in run_benchmark.sh benchmark.sbatch profile.sbatch compare_benchmark.py ozstar_remote.sh; do
    cp "$script_dir/$f" "$stage/"
done
{
    # shellcheck disable=SC2016
    printf 'base=$HOME/%q\n' "$REMOTE_BASE"
    printf 'build_jobs=%q\n' "${BUILD_JOBS:-8}"
    printf 'utils=%q\n' "$REMOTE_MCFOST_UTILS"
    printf 'sbatch_options=%q\n' "$SBATCH_OPTIONS"
    printf 'mode=%q\n' "$mode"
    printf 'repeats=%q\n' "$repeats"
    printf 'workloads=%q\n' "$workloads"
    printf 'packets=%q\n' "$packets"
    printf 'compilers=%q\n' "$compilers"
    printf 'pairs=('
    printf '%q ' "${pairs[@]}"
    printf ')\n'
    for c in $compilers; do
        # BUILD_SETUP_<compiler> and JOB_SETUP_<compiler>, defaults BUILD_SETUP and JOB_SETUP
        b=BUILD_SETUP_$c ; j=JOB_SETUP_$c
        printf 'build_setup_%s=%q\n' "$c" "${!b-$BUILD_SETUP}"
        printf 'job_setup_%s=%q\n' "$c" "${!j-$JOB_SETUP}"
        # MAKE_OPTIONS_<compiler>, default MAKE_OPTIONS; unset: chosen by ozstar_remote.sh
        m=MAKE_OPTIONS_$c
        printf 'make_options_%s=%q\n' "$c" "${!m-$MAKE_OPTIONS}"
    done
    for t in "${tags[@]}"; do
        printf 'tag_options_%s=%q\n' "${t%%=*}" "${t#*=}"
    done
} > "$stage/submission.conf"

echo "Submitting ($mode, compilers: $compilers) on $OZSTAR_HOST: ${pairs[*]}"
remote=$REMOTE_BASE/performance_suite
COPYFILE_DISABLE=1 tar --no-xattrs -C "$stage" -cf - . | \
    ozssh "mkdir -p $remote && tar -xf - -C $remote && bash -l $remote/ozstar_remote.sh $remote/submission.conf"
