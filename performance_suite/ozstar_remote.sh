#!/bin/bash -l
# Remote part of submit_ozstar.sh, run on the OzSTAR login node in the same ssh
# connection: clones/updates mcfost, builds each commit once per compiler in its own
# worktree, installs the test data (cached per archive), then submits one job per
# compiler: benchmark.sbatch, or profile.sbatch (mode profile, with the optimisation
# reports of the hot source files compiled on the login node).
# The scripts are the ones copied by submit_ozstar.sh into performance_suite/ (not
# those of the commits, which may predate them).
#
# Argument: the submission.conf written by submit_ozstar.sh.
# Builds: build/<sha>-<compiler> (build/<sha>, from before the compiler option, is
# reused for ifort), with make <make options> (default static=yes); a variant (-t of
# submit_ozstar.sh) in build/<sha>-<compiler>-<tag>, with the options of the tag added.
# pairs: label=sha=tag (tag empty for the default build).
# The test data are those of the last commit (the candidate).

set -e

# shellcheck source=/dev/null
source "$1"

mkdir -p "$base/build" "$base/test_data_cache" "$base/results" "$base/logs"
cd "$base"
[ -d repo ] || git clone -q https://github.com/cpinte/mcfost.git repo
git -C repo fetch -q origin

stamp=$(date -u +%Y%m%d_%H%M%S)
labels=$(for b in "${pairs[@]}"; do printf '%s_' "${b%%=*}"; done | sed 's/_$//')

# worktree of a build: label=sha=tag, compiler -> directory; ifort default builds reuse
# the legacy build/<sha> when it holds a binary
build_dir() {
    local rest=${1#*=} c=$2
    local sha=${rest%%=*} tag=${rest#*=}
    if [ -n "$tag" ]; then
        echo "$base/build/$sha-$c-$tag"
    elif [ "$c" = ifort ] && [ ! -d "$base/build/$sha-$c" ] && [ -x "$base/build/$sha/src/mcfost" ]; then
        echo "$base/build/$sha"
    else
        echo "$base/build/$sha-$c"
    fi
}
# make options of a build: those of the compiler, plus those of the tag
build_options() {
    local rest=${1#*=} c=$2
    local tag=${rest#*=} mo=make_options_$2 to
    to=tag_options_$tag
    echo "${!mo}${tag:+ ${!to}}"
}

# hot source files of the Monte Carlo transfer, for the optimisation reports
report_files="dust_transfer optical_depth Voronoi radiation_field"

for c in $compilers; do
    build_setup_var=build_setup_$c ; job_setup_var=job_setup_$c ; make_options_var=make_options_$c
    echo "=== $c"
    # subshell: the environment of one compiler does not leak into the next one
    (
    export SYSTEM=$c
    eval "${!build_setup_var}"
    echo "SYSTEM=$SYSTEM MCFOST_INSTALL=$MCFOST_INSTALL"
    if [ ! -d "$MCFOST_INSTALL/lib/$SYSTEM" ]; then
        echo "ERROR: $MCFOST_INSTALL/lib/$SYSTEM not found: install the libraries of mcfost for $SYSTEM"
        echo "(SYSTEM=$SYSTEM lib/install.sh), or set MCFOST_INSTALL in BUILD_SETUP_$c of ozstar.conf"
        exit 1
    fi

    # make options: static=yes by default; gfortran older than 13 does not know
    # -static-libquadmath (static flags of the Makefile, X136): libquadmath stays dynamic
    if [ -z "${!make_options_var}" ]; then
        printf -v "$make_options_var" '%s' "static=yes"
        if [ "$SYSTEM" = gfortran ] && [ "$(gfortran -dumpversion | cut -d. -f1)" -lt 13 ]; then
            printf -v "$make_options_var" '%s' \
                'static=yes STATIC_FLAGS="-static-libgcc -static-libstdc++ -static-libgfortran"'
        fi
    fi

    args=()
    wt=
    for b in "${pairs[@]}"; do
        label=${b%%=*} ; rest=${b#*=} ; sha=${rest%%=*}
        wt=$(build_dir "$b" "$c") ; opts=$(build_options "$b" "$c")
        log=$base/logs/build_$(basename "$wt").log
        [ -d "$wt" ] || git -C repo worktree add -q --detach "$wt" "$sha"
        if [ ! -x "$wt/src/mcfost" ]; then
            echo "Building $label with $c"
            echo "  make $opts"
            (cd "$wt/src" && eval "MCFOST_GIT=1 make $opts -j$build_jobs" > "$log" 2>&1) || \
                { echo "ERROR: build of $label with $c failed, see $log" ;
                  tail -20 "$log" ; exit 1 ; }
            # ifort/ifx ignore an unknown option with a warning (#10006), gfortran errors out.
            # Fatal for a variant (-t), which would otherwise be identical to the default
            # build; a warning for a default build (e.g. a Makefile flag unknown to an old ifort)
            pat="ignoring unknown option|#10006|unrecognized command.line option"
            if grep -q -E "$pat" "$log"; then
                rest=${b#*=}
                if [ -n "${rest#*=}" ]; then
                    echo "ERROR: the compiler ignored an option of 'make $opts':"
                    grep -m3 -E "$pat" "$log"
                    rm -f "$wt/src/mcfost" ; exit 1
                fi
                echo "WARNING: the compiler ignored an option (see $log):"
                grep -m3 -E "$pat" "$log"
            fi
            echo "$opts" > "$wt/.build_options"
        elif [ -f "$wt/.build_options" ] && [ "$(cat "$wt/.build_options")" != "$opts" ]; then
            # a tag redefined with other options: never time a binary built differently
            echo "ERROR: $wt was built with 'make $(cat "$wt/.build_options")', not 'make $opts':"
            echo "use another tag, or remove $wt (git -C $base/repo worktree remove --force $wt)"
            exit 1
        else
            echo "Reusing $wt for $label"
        fi
        args+=(-b "$label=$wt/src/mcfost")
    done
    echo "ldd of the candidate (libraries must be reachable from the compute nodes):"
    ldd "$wt/src/mcfost" | grep -v -E "linux-vdso|ld-linux" || true

    # test data of the candidate, downloaded once per archive, in ../test_suite/test_data of the scripts
    name=$(sed -n 's/^TEST_DATA_FILE="\(.*\)\.tgz"/\1/p' "$wt/test_suite/get_test_data.sh")
    if [ ! -d "$base/test_data_cache/$name/test_data" ]; then
        echo "Downloading the test data $name"
        mkdir -p "$base/test_data_cache/$name"
        (cd "$base/test_data_cache/$name" && bash "$wt/test_suite/get_test_data.sh" && rm -f ./*.tgz)
    fi
    mkdir -p "$base/test_suite"
    rm -f "$base/test_suite/test_data"
    ln -s "$base/test_data_cache/$name/test_data" "$base/test_suite/test_data"

    # run-time environment of the job
    {
        echo "${!job_setup_var}"
        echo "export MCFOST_UTILS=$utils"
        echo "export BENCHMARK_COMPILER=$c"
    } > "$base/job_setup_$c.sh"

    cd "$base/performance_suite"
    if [ "$mode" = profile ]; then
        out=$base/results/profile_${stamp}_${c}_$labels
        mkdir -p "$out"
        # optimisation reports: same compile command as the build, in a copy of the worktree
        for b in "${pairs[@]}"; do
            label=${b%%=*}
            wt=$(build_dir "$b" "$c") ; opts=$(build_options "$b" "$c")
            tmp=$(mktemp -d)
            cp -a "$wt/src/." "$tmp/"
            for f in $report_files; do
                cmd=$(cd "$tmp" && eval "MCFOST_GIT=1 make -n -W $f.f90 $opts $f.o" 2> /dev/null | \
                      grep -E -- " -c .*[ /]$f\.f90( |$)" | grep -v make_depend | head -1)
                [ -n "$cmd" ] || { echo "WARNING: no compile command found for $f.f90 ($label)" ; continue ; }
                rpt=$out/optrpt_${label}_$f.txt
                case $c in
                    ifort|ifx) opt="-qopt-report=5 -qopt-report-phase=all -qopt-report-file=$rpt" ;;
                    *) opt="-fopt-info-all=$rpt" ;;
                esac
                (cd "$tmp" && eval "$cmd $opt") > "$out/optrpt_${label}_$f.log" 2>&1 || \
                    echo "WARNING: optimisation report of $f.f90 failed ($label), see $out/optrpt_${label}_$f.log"
            done
            rm -rf "$tmp"
        done
        echo "Optimisation reports in $out"
        # shellcheck disable=SC2086
        sbatch $sbatch_options --job-name=mcfost-profile --output="$base/logs/profile_%j.log" \
               --export=ALL,JOB_SETUP_FILE="$base/job_setup_$c.sh" \
               profile.sbatch "${args[@]}" -n "$repeats" -p "$packets" -o "$out"
        echo "Profiles will be written to $out"
    else
        results=$base/results/${stamp}_${c}_$labels.tsv
        # shellcheck disable=SC2086
        sbatch $sbatch_options --output="$base/logs/benchmark_%j.log" \
               --export=ALL,JOB_SETUP_FILE="$base/job_setup_$c.sh" \
               benchmark.sbatch "${args[@]}" -n "$repeats" -w "$workloads" -o "$results"
        echo "Results will be written to $results"
    fi
    )
done
