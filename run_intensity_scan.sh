#!/bin/bash
#===============================================================================
# Intensity scan: one worker per beam intensity, to compare against the
# commissioning data's counts-per-POT vs POT-per-spill plot.
#
# The data's x axis is not integrated POT, it is instantaneous intensity: a
# spill lasts ~4.4 s whatever its POT, so a 2.2e12 spill delivers protons
# twice as fast as a 1.1e12 one.  Saturation responds to rate.  The simulation
# knob for that is /beam/meanProtonsPerBucket, and
#
#     protons per bucket = POT_per_spill / 2.34e8          (4.4 s / 18.8 ns)
#
# so the data's 0.1 - 2.2e12 maps onto roughly 430 - 9400 protons per bucket.
#
# One job per intensity, NOT a loop of /run/beamOn inside one job:
# HistoManager::EndOfRun closes lumi.root and nulls the tree pointer, so a
# second beamOn in the same job fills nothing and says nothing about it.
#
# Buckets per worker are chosen so every worker simulates the same number of
# PROTONS.  That equalises both the statistical precision and the runtime,
# since cost scales with protons tracked, not with buckets.
#
# Twenty-two points, 0.1 to 2.2e12 in steps of 0.1e12, matching the spread of
# the commissioning spills.
#
# POT_PER_POINT sets the statistics AND the cost: total work is 22 x that.
# Start small, look at the trend, then scale up.
#
# Usage: ./run_intensity_scan.sh <POT_PER_POINT> [MAXPAR] [OUTDIR]
#   ./run_intensity_scan.sh 1e6      # smoke test, ~15 min, is the plumbing right
#   ./run_intensity_scan.sh 5e6      # ~1 h, trend visible, error ~10% on B4
#   ./run_intensity_scan.sh 5e7      # ~11 h, error ~3% on B4, publication grade
#
# MAXPAR caps concurrent jobs (default 8).  There are 22 points and far fewer
# cores, so they are run in waves rather than all at once; launching 22 at a
# time on 12 cores just makes every one of them slower.
#===============================================================================
set -u

POT_PER_POINT=${1:?usage: run_intensity_scan.sh <POT_PER_POINT> [MAXPAR] [OUTDIR]}
MAXPAR=${2:-8}
OUTDIR=${3:-scan_$(date +%Y%m%d_%H%M%S)}

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BUILD="${SCRIPT_DIR}/Hadr01/build"
BUCKETS_PER_SPILL=234000000

# POT per spill, in units of 1e12: 0.1 .. 2.2 in steps of 0.1.
SPILL_POT=()
for i in $(seq 1 22); do SPILL_POT+=( "$(awk -v i=$i 'BEGIN{printf "%.1f", i/10}')" ); done

for cmd in "${BUILD}/Hadr01" "${BUILD}/macro_slim.in"; do
    [ -e "$cmd" ] || { echo "ERROR: missing $cmd" >&2; exit 1; }
done
command -v hadd >/dev/null 2>&1 || { echo "ERROR: source the ROOT/Geant4 env first" >&2; exit 1; }

mkdir -p "${OUTDIR}" && cd "${OUTDIR}" || exit 1

# Run a snapshot of the executable, not the build tree's copy, so a rebuild
# during the scan cannot kill live workers.  See run_local_parallel.sh for why.
EXE="$(pwd)/Hadr01.snapshot"
cp "${BUILD}/Hadr01" "${EXE}" || { echo "ERROR: could not snapshot the executable" >&2; exit 1; }
chmod +x "${EXE}"
cp "${BUILD}/macro_slim.in" ./macro_slim.snapshot.in
( cd "${SCRIPT_DIR}" && git rev-parse HEAD 2>/dev/null && git status --porcelain 2>/dev/null ) > git_provenance.txt
echo "scan of ${#SPILL_POT[@]} points, ${POT_PER_POINT} protons each, ${MAXPAR} at a time"
echo "total protons: $(awk -v n=${#SPILL_POT[@]} -v p=$POT_PER_POINT 'BEGIN{printf "%.2e", n*p}')"
echo ""
echo "point   POT/spill   p/bucket   buckets      protons"
for (( j=0; j<${#SPILL_POT[@]}; j++ )); do
    PPB=$(awk -v s="${SPILL_POT[j]}" -v n="$BUCKETS_PER_SPILL" 'BEGIN{printf "%.0f", s*1e12/n}')
    NB=$(awk -v p="$POT_PER_POINT" -v b="$PPB" 'BEGIN{printf "%.0f", (b>0)? p/b : 0}')
    [ "$NB" -lt 1 ] && NB=1
    printf "p%-6d %-11s %-10s %-10s %.3e\n" "$j" "${SPILL_POT[j]}e12" "$PPB" "$NB" \
           "$(awk -v a="$NB" -v b="$PPB" 'BEGIN{print a*b}')"

    mkdir -p "p${j}"
    S1=$(( 1000003 + j * 7919 ))
    S2=$(( 2000003 + j * 7919 ))
    awk -v b="$NB" -v s1="$S1" -v s2="$S2" -v ppb="$PPB" -v tag="p${j}" '
        /^\/run\/beamOn/                { print "/beam/meanProtonsPerBucket " ppb
                                          print "/run/beamOn " b; next }
        /^\/run\/initialize/            { print "/random/setSeeds " s1 " " s2
                                          print $0; next }
        /^\/testhadr\/histo\/fileName/  { print "/testhadr/histo/fileName output_" tag; next }
        { print }
    ' ./macro_slim.snapshot.in > "p${j}/macro.in"

    # Record the intensity next to the output so the analysis never has to
    # guess which point a file is.  n_proton in the tree carries it too.
    echo "${SPILL_POT[j]} ${PPB} ${NB}" > "p${j}/intensity.txt"

    ( cd "p${j}" && "${EXE}" macro.in FTFP_BERT > sim.log 2>&1
      rc=$?
      if [ $rc -ne 0 ] && [ $rc -ne 139 ] && [ $rc -ne 138 ]; then
          echo "point ${j} FAILED exit ${rc} -- see ${OUTDIR}/p${j}/sim.log" >&2
      fi ) &

    # Hold at MAXPAR concurrent jobs.  `wait -n` returns as soon as any one
    # finishes, so a slot is reused the moment it frees rather than waiting
    # for a whole wave to drain.
    # Poll rather than 'wait -n': macOS ships bash 3.2, which has no -n, and
    # there it returned an error immediately, the || break fired, and all 22
    # points launched at once onto 12 cores.
    while [ "$(jobs -rp | wc -l)" -ge "$MAXPAR" ]; do sleep 5; done
done

echo ""
echo "waiting for ${#SPILL_POT[@]} points..."
wait
echo "finished  $(date)"
FOUND=$(ls p*/lumi.root 2>/dev/null | wc -l | tr -d ' ')
echo "points that produced lumi.root: ${FOUND}/${#SPILL_POT[@]}"
echo ""
echo "Each p*/lumi.root is ONE point on the data's x axis -- do not hadd them."
echo "n_proton in each tree gives that point's intensity directly."
