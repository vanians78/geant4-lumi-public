#!/bin/bash
#===============================================================================
# Run the slim simulation across several cores on one machine and merge it.
#
# This is the grid submission done locally: the same executable, the same slim
# per-bucket output, the same seed scheme, just without a batch system.  It is
# for a Mac, or for a gpvm under screen when a grid turnaround is more trouble
# than the job is worth.  It does not replace submit_production_v3.sh, which is
# still the way to get real statistics.
#
# One Geant4 event is one RF bucket of about 9830 protons, so the protons on
# target are NJOBS x BUCKETS x 9830.
#
# Each worker gets its own directory, because the output file names are fixed,
# and its own RNG seeds, because otherwise every worker simulates the identical
# beam and the merged file is one run counted N times.  The seeds use the same
# formula as run_grid_job.sh, so local worker j and grid job j are the same beam.
#
# ON A GPVM: these are shared interactive nodes.  Two or three workers is
# neighbourly; six is not, and a long multi-core run belongs on the grid.
#
# COST, measured 2026-10-27 rather than guessed: 2.30 s per bucket on one
# idle core of this Mac (120 buckets, three runs, 4.8% spread), which is
# 0.234 ms per 120 GeV proton at 9830 protons a bucket.  Eight workers on
# twelve cores run at about 61% CPU efficiency, so
#
#     wall clock ~ BUCKETS_PER_JOB x 2.3 s / 0.61
#
# and 8 x 15000 takes 19 hours, not the 70 minutes this header used to claim
# for the same 120k buckets.  That figure was never measured and was wrong by
# a factor of eight; it is the reason several runs were planned to finish in
# an evening and landed the next afternoon.  Cost scales with PROTONS, not
# buckets, so halving /beam/meanProtonsPerBucket halves the run.
#
# The 16-deep G4SubtractionSolid chain in the cup wall was the prime suspect
# for years.  Measured: removing all 16 slots changes the runtime by less than
# the run-to-run noise.  It is not the bottleneck; the bottleneck is simply
# tracking ten thousand 120 GeV proton showers per event.
#
# Usage: ./run_local_parallel.sh <NJOBS> <BUCKETS_PER_JOB> [OUTDIR] [OVERRIDES]
#   ./run_local_parallel.sh 8 2000                     # Mac, ~2 h, 1.6e8 POT
#   ./run_local_parallel.sh 8 15000                    # Mac, ~19 h, 1.2e9 POT
#   ./run_local_parallel.sh 2 4000 x configs/nd3.mac   # gpvm, ~3 h, ND3
#===============================================================================
set -u

NJOBS=${1:?usage: run_local_parallel.sh <NJOBS> <BUCKETS_PER_JOB> [OUTDIR]}
BUCKETS=${2:?usage: run_local_parallel.sh <NJOBS> <BUCKETS_PER_JOB> [OUTDIR]}
OUTDIR=${3:-local_$(date +%Y%m%d_%H%M%S)}
# Optional file of extra macro commands, spliced in just before
# /run/initialize so it overrides anything macro_slim.in already set.  This is
# how a target configuration is varied without touching the committed macro.
EXTRA=${4:-}
# Resolved to an absolute path, and checked, BEFORE the cd into OUTDIR below.
# A relative path silently resolved to nothing from inside the run directory,
# and awk's getline fails quietly, so the overrides were dropped and the run
# looked fine -- the same silent no-op that made CupMat "kelF" cost a week.
if [ -n "${EXTRA}" ]; then
    if [ ! -r "${EXTRA}" ]; then
        echo "ERROR: cannot read override file '${EXTRA}'" >&2; exit 1
    fi
    EXTRA="$(cd "$(dirname "${EXTRA}")" && pwd)/$(basename "${EXTRA}")"
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BUILD="${SCRIPT_DIR}/Hadr01/build"

if [ ! -x "${BUILD}/Hadr01" ]; then
    echo "ERROR: no executable at ${BUILD}/Hadr01" >&2
    echo "       cd Hadr01/build && cmake .. && make -j4" >&2
    exit 1
fi
if [ ! -f "${BUILD}/macro_slim.in" ]; then
    echo "ERROR: ${BUILD}/macro_slim.in missing -- re-run cmake so it is copied" >&2
    exit 1
fi
if ! command -v hadd >/dev/null 2>&1; then
    echo "ERROR: hadd not on PATH -- source the ROOT/Geant4 environment first" >&2
    echo "       (on the gpvm that is your source_local.sh)" >&2
    exit 1
fi

mkdir -p "${OUTDIR}" || exit 1
cd "${OUTDIR}" || exit 1

# Snapshot the executable into the run directory and run THAT, not the one in
# the build tree.  Two reasons, both learned the hard way:
#
#   - A rebuild while workers are live replaces build/Hadr01 underneath them.
#     The pages are mmap'd, so on macOS the running workers die with SIGBUS or
#     "Killed: 9" (invalid code signature) hours into a run.  Copying first
#     means the build tree is free the moment the job has started.
#   - It records what actually produced the numbers.  A results directory that
#     carries its own binary and its own git commit can be re-run later; one
#     that points at a build tree six commits further on cannot.
#
# The rpaths in the binary are absolute (/usr/local/geant4/lib and the ROOT
# Cellar), so the copy runs from anywhere without DYLD games.
EXE="$(pwd)/Hadr01.snapshot"
cp "${BUILD}/Hadr01" "${EXE}" || { echo "ERROR: could not snapshot the executable" >&2; exit 1; }
chmod +x "${EXE}"
cp "${BUILD}/macro_slim.in" ./macro_slim.snapshot.in 2>/dev/null
( cd "${SCRIPT_DIR}" && git rev-parse HEAD 2>/dev/null && git status --porcelain 2>/dev/null ) > git_provenance.txt

POT=$(( NJOBS * BUCKETS * 9830 ))
echo "workers        ${NJOBS}"
echo "buckets each   ${BUCKETS}"
echo "protons        ${POT}"
echo "output         $(pwd)"
echo "executable     $(pwd)/Hadr01.snapshot (rebuild-proof copy)"
if [ -n "${EXTRA}" ]; then echo "overrides      ${EXTRA}"; cat "${EXTRA}" | sed "s/^/                 /"; fi
echo "started        $(date)"
echo ""

for (( j=0; j<NJOBS; j++ )); do
    mkdir -p "w${j}"
    S1=$(( 1000003 + j * 7919 ))
    S2=$(( 2000003 + j * 7919 ))
    # awk rather than sed: inserting a line before a match is spelled
    # differently by BSD and GNU sed, and this has to run on both.
    awk -v b="${BUCKETS}" -v s1="${S1}" -v s2="${S2}" -v tag="w${j}" -v x="${EXTRA}" '
        /^\/run\/beamOn/                { print "/run/beamOn " b; next }
        /^\/run\/initialize/            { if (x != "") { while ((getline l < x) > 0) print l; close(x) }
                                          print "/random/setSeeds " s1 " " s2
                                          print $0; next }
        /^\/testhadr\/histo\/fileName/  { print "/testhadr/histo/fileName output_" tag; next }
        { print }
    ' ./macro_slim.snapshot.in > "w${j}/macro.in"

    if [ -n "${EXTRA}" ] && ! cmp -s <(grep -v '^#' "${EXTRA}" | grep -c .) <(echo 0); then
        want=$(grep -v '^#' "${EXTRA}" | grep -c . || true)
        got=$(grep -cFxf <(grep -v '^#' "${EXTRA}" | grep .) "w${j}/macro.in" || true)
        if [ "${got}" -lt "${want}" ]; then
            echo "ERROR: only ${got}/${want} override lines reached w${j}/macro.in" >&2
            exit 1
        fi
    fi

    ( cd "w${j}" && "${EXE}" macro.in FTFP_BERT > sim.log 2>&1
      rc=$?
      # 138/139 are the known Geant4/ROOT teardown crash, which happens after
      # every file is written and closed.  Anything else is a real failure.
      if [ $rc -ne 0 ] && [ $rc -ne 139 ] && [ $rc -ne 138 ]; then
          echo "worker ${j} FAILED with exit ${rc} -- see ${OUTDIR}/w${j}/sim.log" >&2
      fi ) &
done

echo "waiting for ${NJOBS} workers..."
wait
echo "finished       $(date)"
echo ""

FOUND=$(ls w*/lumi.root 2>/dev/null | wc -l | tr -d ' ')
echo "workers that produced lumi.root: ${FOUND}/${NJOBS}"
if [ "${FOUND}" -eq 0 ]; then
    echo "ERROR: nothing to merge -- check w0/sim.log" >&2
    exit 1
fi
if [ "${FOUND}" -ne "${NJOBS}" ]; then
    echo "WARNING: merging ${FOUND} of ${NJOBS} workers; the POT below counts"
    echo "         only what merged, so the normalisation stays correct."
fi

hadd -f lumi.root w*/lumi.root > hadd.log 2>&1 \
    && echo "merged -> $(pwd)/lumi.root"
hadd -f output.root w*/output_w*.root >> hadd.log 2>&1 \
    && echo "merged -> $(pwd)/output.root"
ls -lh lumi.root output.root 2>/dev/null

# The macros take their input path as an argument and put the plots in
# sim_plots/<this run's name>/, so nothing needs copying anywhere.
RUN_NAME="$(basename "$(pwd)")"
echo ""
echo "next -- move or link this run under sim_root/, then from the repo root:"
echo "  root -l -b -q 'sim_ana/AnaLumi.cc(\"sim_root/${RUN_NAME}/lumi.root\")'"
echo "  plots land in sim_plots/${RUN_NAME}/"
