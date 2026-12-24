#!/bin/bash
# Shows the benchmark and profile jobs still queued on OzSTAR and copies the results
# (results files, profile directories) into results/ and the job and build logs into
# results/logs/, in a single ssh connection (run it yourself, needs ssh access).
# Settings in ozstar.conf.
# Then: ./compare_benchmark.py results/<file>.tsv

# pipefail: a failed ssh is an error, not an empty archive
set -eo pipefail

# shellcheck source=ozstar_common.sh
source "$(cd "$(dirname "$0")" && pwd)/ozstar_common.sh"

mkdir -p "$script_dir/results/logs"
# queue on stderr, archive on stdout
# shellcheck disable=SC2016
ozssh "echo 'Jobs on OzSTAR:' >&2 ; squeue -u \$USER -n mcfost-benchmark,mcfost-profile -o '%.10i %.14j %.8T %.10M %R' >&2 ; \
       cd $REMOTE_BASE && tar -cf - -C results . -C .. logs" | \
    tar -xf - -C "$script_dir/results"   # results/x -> results/x, logs/x -> results/logs/x (GNU and BSD tar)
echo "Results in $script_dir/results, job and build logs in $script_dir/results/logs (not under version control)"
ls -t "$script_dir/results" | grep -v '^logs$' | head -5
