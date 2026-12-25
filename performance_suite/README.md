# Wall-clock benchmark

Tracks the run time of mcfost per phase, to detect performance regressions and
measure optimisations. The physics benchmarks (Pascucci et al. 2004, Pinte et
al. 2009) are in `test_suite/benchmarks`. This directory is not part of the
pytest test suite; it uses the models of `test_suite/test_data`.

## Files

| File | Content |
|---|---|
| `run_benchmark.sh` | Runs the workloads with one or more binaries and writes a results file |
| `benchmark.sbatch` | Slurm job running `run_benchmark.sh` on a full node |
| `compare_benchmark.py` | Compares a baseline and a candidate binary from one or several results files |
| `submit_ozstar.sh`, `ozstar_remote.sh` | Build commits on the OzSTAR login node, once per compiler, and submit one job per compiler (run by you, one ssh connection) |
| `fetch_ozstar.sh` | Shows the queued jobs and copies the results, profiles and logs back (one ssh connection) |
| `ozstar_common.sh` | Settings and shared ssh connection of the two scripts above |
| `ozstar.conf.example` | Settings of the OzSTAR scripts, to copy to `ozstar.conf` (not under version control) |
| `results/` | Results files, one per job |
| `record_history.py` | Appends a results file to the history of a node type, `history/<machine>.csv` |
| `plot_history.py` | Time of each binary relative to the reference binary of the same job, over the jobs |
| `scaling.sbatch`, `plot_scaling.py` | Thread scaling of one binary on a full node: speed-up and efficiency per workload |
| `profile.sbatch` | Profile of W4 (`submit_ozstar.sh -P`): perf counters, perf samples per function and per instruction |
| `numa/` | NUMA test: the same binary with `numactl --interleave=all` and `OMP_PROC_BIND=spread` |
| `history/` | One CSV per node type (e.g. `nt-milan.csv`), under version control |

## History across jobs

A shared node varies from job to job, so absolute times of different jobs are not
compared. Every job also runs a fixed reference binary (e.g. the static binary of
release v4.1.17, kept at a fixed path), and the history records the time of each
binary relative to it in the same job:

    sbatch --cpus-per-task=64 --export=ALL,REFERENCE_BIN=<path>/mcfost_v4.1.17 \
        benchmark.sbatch -b main=<path>/mcfost -b new=<path>/mcfost -n 3
    ./record_history.py results/<file>.tsv --machine nt-milan
    ./plot_history.py --machine nt-milan [--phase mc_temperature]

The reference is added last with the label `ref`, so `compare_benchmark.py` still
compares the first two binaries. A line is added once per job, binary, workload
and phase (running `record_history.py` twice on a file adds nothing). Use one
`--machine` name per node type and keep the same reference binary for the whole
history; with a new reference, start a new history file. The same binary measured
against itself gives ratios within about 1.5 % for one repeat (laptop, W1 and W4),
which sets the smallest change the history resolves.

To measure an item of the performance review: one branch per item, a job with
`main`, the branch and the reference on a full node, `compare_benchmark.py` for
the gain, `record_history.py` to keep it, and the measured gain written next to
the estimate in `performance_review_2026-10.md` and `review_tracker.md`.

## Profiles

    ./submit_ozstar.sh -P [-c "ifort gfortran"] [-n 2] [-p 3e7] origin/main <commit> [...]

To locate a timing difference found by the benchmark. On the login node, the hot
source files of each commit (`dust_transfer`, `optical_depth`, `Voronoi`,
`radiation_field`) are compiled again with the flags of the build plus an
optimisation report (`-qopt-report=5` for ifort, `-fopt-info-all` for gfortran). The
job runs W4 (packets set by `-p`) twice per binary and repeat, interleaved: once under
`perf stat` (cycles, instructions, front-end and memory counters) and once under
`perf record` (samples per function; per instruction for the 8 hottest functions of
the first repeat). VTune hotspots replace perf if perf is not usable on the node.
Results in `results/profile_<date>_<compiler>_<labels>/`, copied back by
`fetch_ozstar.sh`. Use the same `--cpus-per-task` as the benchmark job that showed
the difference.

## Build variants

    ./submit_ozstar.sh -c ifort -w "W1 W4 W4L" -n 6 \
        -t jcc='FC="ifort -mbranches-within-32B-boundaries"' \
        origin/main origin/main+jcc <commit> <commit>+jcc

To time the same commit built with other compiler options, in the same job.
`-t <tag>='<make options>'` (repeatable) defines a variant; a reference written
`<ref>+<tag>` is built with the make options of the compiler plus those of the tag,
in `build/<sha>-<compiler>-<tag>`, label `<ref>-<short sha>-<tag>`. The options apply
to every compiler of the submission (use `-c` when they are compiler specific).
`FC="<compiler> <flags>"` adds flags to the compile and link commands without
changing the Makefile of the commit. The options are recorded in the build
directory: a tag reused with other options is an error (use a new tag). A build in
which the compiler ignored an option (ifort warning #10006) is an error, so a
variant is never silently identical to the default build. Works with `-P`.

## Thread scaling

    sbatch --cpus-per-task=64 --export=ALL,MCFOST_BIN=<path>/mcfost[,THREADS="1 2 4 8 16 32 64",WORKLOADS="W1 W4"] \
        scaling.sbatch
    ./plot_scaling.py results/scaling_<date>_<host>_<job>/

One results file per thread count; the speed-up is relative to the smallest
count. Threads are packed (`OMP_PROC_BIND=close`): the first socket fills first,
so a drop of efficiency when the second socket starts is a sign of NUMA effects.
With 2 repeats and W1 W4, the job takes about 30 minutes on 64 cores (the 1-thread
runs dominate). On an Apple M3 Max: W1 89 % efficiency at 8 threads.

The times come from `mcfost -timing`, which prints the wall-clock time of each
phase (`TIMING <phase> <seconds> <calls>`). Phases can be nested: `init` and
`step2_setup` include `dust_prop` and `opacity`, `total` includes everything.
`compare_benchmark.py` adds `other`: the part of `total` that no phase covers.

| Phase | Content |
|---|---|
| `setup` | Reading the parameters, data directories (before `init`) |
| `init` | Grid, density, dust properties and opacities of the first step |
| `dust_prop` | Grain properties (Mie, DHS, ...) |
| `opacity` | Opacities per cell |
| `mc_temperature` | Monte Carlo packets of the temperature step |
| `temperature` | Equilibrium temperatures (LTE and nLTE) |
| `temperature_nRE` | Stochastic heating: temperature probabilities and re-emission (`Temp_nRE`, `update_proba_abs_nRE`, `emission_nRE`) |
| `step2_setup` | Image or SED step before the packets: scattering matrices, dark zone and emission probabilities (per wavelength for SEDs), and for SEDs the wavelength grid, dust properties and opacities |
| `mc_step2` | Monte Carlo packets of the image or SED step |
| `source_fct` | Source functions of the ray tracing (including `calc_Jth`) |
| `ray_tracing` | Ray tracing of the images and SEDs (`dust_map`) |
| `output` | Writing the temperature, SED and image files of the dust transfer |
| `mol`, `atom` | Molecular and atomic line transfer |
| `mol_output` | Writing of the line cubes (gzip on close), within `mol` |
| `mol_scatt` | Dust scattered continuum of the lines: one Monte Carlo run and the source functions per ray-traced transition, within `mol` |

## Workloads

Built from the models of the test suite (`test_suite/get_test_data.sh`).

| ID | Model | Run | Main phases |
|---|---|---|---|
| W1 | `ref4.1_hydrostatic`, no hydrostatic equilibrium, 1.28e7 packets | temperature, `-no_SED` | `mc_temperature` |
| W2 | same | 1 um image | `mc_step2`, `source_fct`, `ray_tracing` |
| W3 | `ref3.0`, 100 velocity channels | `-mol -no_SED` | `mol` |
| W4 | `discF_00500` (Phantom, Voronoi mesh) | temperature, `-no_SED` | `init` (tessellation), `mc_temperature` |
| W5 | `ref4.1_PAH`, 10 PAH sizes, 1.28e6 packets | temperature and SED | `temperature_nRE`, `source_fct` |
| W1L | as W1, 1.28e8 packets | temperature, `-no_SED` | `mc_temperature` (full nodes: about 25 s of Monte Carlo on 64 cores) |
| W4L | as W4, 1e8 packets | temperature, `-no_SED` | `mc_temperature` (full nodes: about 60 s of Monte Carlo on 64 cores) |
| W6 | `discF_00500` (Phantom), 301 x 301 pixels, 4 views | 1 um images (after W4) | `mc_step2`, `ray_tracing` |
| W7 | `discF_00500` (Phantom), CO, 51 channels | temperature and line cubes, `-mol -no_SED` | `mc_temperature`, `mol`, `mol_output` |

On an Apple M3 Max with 8 threads: W1 8.5 s, W2 6 s, W3 2.5 s, W4 29 s, W5 6 s.

W3 and W7 include the dust scattered continuum of the lines since it is on by default
(`mol_scatt`): their `mol` times are not comparable with older binaries.
A pass with 3 repeats of two binaries takes about 10 minutes there.
On a full node (64 threads), W1 and W4 only have a few seconds of Monte Carlo: use W1L and W4L.
Each results file also records the number of NUMA nodes (`# numa_nodes`) and keeps the full
`lscpu` and `numactl --hardware` output in `<results>_logs/topology.txt`.

## Usage

Locally, e.g. a quick check on 4 threads with one repeat of the PAH workload:

    export MCFOST_UTILS=...
    ./run_benchmark.sh -t 4 -b main=../../mcfost_main/src/mcfost -b new=../src/mcfost -n 1 -w W5

On OzSTAR (copy `ozstar.conf.example` to `ozstar.conf` and edit it first):

    ./submit_ozstar.sh main pah_nre      # commits must be pushed to GitHub
    ./submit_ozstar.sh -c "ifort gfortran" -w "W1 W4" main pah_nre   # both compilers
    ./submit_ozstar.sh -c ifort -t jcc='FC="ifort -mbranches-within-32B-boundaries"' main main+jcc   # build variant
    ./fetch_ozstar.sh                    # once the jobs have finished
    ./compare_benchmark.py results/<file>.tsv

Each script makes a single ssh connection, and the connection is shared
(`OZSTAR_PERSIST`, default 30 minutes): a `submit` followed by a `fetch` within that
time needs one two-factor authentication. A compiler is a name of `COMPILERS` (or
`-c`), also used as `SYSTEM` for the Makefile, with its own `BUILD_SETUP_<compiler>`
and `JOB_SETUP_<compiler>` (defaults `BUILD_SETUP` and `JOB_SETUP`). The Makefile
takes the libraries of the compiler from `$MCFOST_INSTALL/lib/<SYSTEM>` (Fortran
modules in `include/<SYSTEM>`): the libraries of each compiler must be installed there
(`lib/install.sh <compiler>`). `MAKE_OPTIONS_<compiler>` sets the options of make (default
`static=yes`; for gfortran older than 13, which does not know `-static-libquadmath`,
the static link flags without it, libquadmath then stays dynamic). One job and one results file per compiler
(`results/<date>_<compiler>_<labels>.tsv`, header `# compiler`): timings are only
compared within a job.

`submit_ozstar.sh` resolves the references locally, copies the benchmark scripts
of this checkout, then on the login node builds each commit once per compiler in
`<REMOTE_BASE>/build/<sha>-<compiler>` (`make static=yes`, compute nodes have no
compiler; `build/<sha>`, from before the compiler option, is reused for ifort),
prints the `ldd` of the candidate (libraries must be reachable from the compute
nodes, see `JOB_SETUP`), installs the test data of the candidate (cached) and
submits `benchmark.sbatch`. Results and logs are in `<REMOTE_BASE>/results` and
`<REMOTE_BASE>/logs`.

The remote commands run in a login shell (`bash -l`), which reads
`~/.bash_profile` (or `~/.profile`), and `~/.bashrc` only if the profile sources
it. The shell is not interactive, so the part of `~/.bashrc` after a guard such
as `[[ $- != *i* ]] && return` is skipped. To check what the scripts will see:

    ssh ozstar 'bash -l -c "module list; which gfortran; echo \$MCFOST_INSTALL"'

If this shows the compiler and libraries used to build mcfost, `BUILD_SETUP` can
be empty. The job is submitted with `--export=ALL`, so it inherits this
environment (e.g. `LD_LIBRARY_PATH`) and `JOB_SETUP` is usually not needed.

On another slurm cluster, by hand from this directory:

    sbatch --account=<account> benchmark.sbatch -b main=<path>/mcfost -b new=<path>/mcfost -n 3

Binaries older than the `-timing` option (October 2026) only get the total
wall time of each workload, measured by the script.

Comparison:

    ./compare_benchmark.py [results/<file>.tsv] [--baseline main --candidate new]

Without a file, the latest one in `results/` is used. The baseline and candidate
default to the first two binaries of the file.

A phase is flagged `SLOWER` when the candidate median is slower by more than
10 % (`--threshold`) and by more than the spread of the repeats; phases shorter
than 0.5 s (`--min-seconds`) are never flagged. The exit status is 1 if any
phase is flagged.

## Rules for comparable timings

- Compare binaries in the same job: the repeats of the binaries are interleaved,
  so they see the same node.
- Same node type, compiler, flags and `OMP_NUM_THREADS` for every run that is
  compared; `compare_benchmark.py` warns when the host, CPU, modules or number of
  threads differ between files.
- No other job on the node: `--exclusive` where allowed (not on OzSTAR), otherwise
  `--cpus-per-task` equal to the number of cores of a node. Threads pinned
  (`OMP_PROC_BIND=close`, `OMP_PLACES=cores`).
- Timings of a binary built from a modified tree are marked `-dirty` in the results.
- Each run has its own working directory, so that cached dust properties or
  Voronoi tessellations are never reused by another binary. The mcfost output of
  the first repeat is kept in `results/<file>_logs/` (not under version control).
