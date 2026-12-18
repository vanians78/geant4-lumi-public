#!/bin/bash

#===============================================
# Submit a production run to FermiGrid.
#
# Usage: ./submit_production_v3.sh <NUM_JOBS> <BUCKETS_PER_JOB> <RUN_NAME> \
#                                 <START_JOB_ID> [USE_TIMESTAMP] [CONFIG] \
#                                 [PROTONS_PER_BUCKET] [DETAILED]
#
# One Geant4 event is one RF bucket, so POT = NUM_JOBS x BUCKETS_PER_JOB x
# PROTONS_PER_BUCKET.  USE_TIMESTAMP=no keeps the run in a directory named
# exactly RUN_NAME, which is what you want when adding jobs to an existing
# run; yes appends a timestamp.  CONFIG and PROTONS_PER_BUCKET pass straight
# through to run_grid_job.sh.
#
#   # output goes to  <RUNS_BASE>/<RUNGROUP>/<RUN_NAME>/output/ , with
#   # RUNGROUP defaulting to today's date:
#   RUNGROUP=2026-11-06 ./submit_production_v3.sh 40 4000 lumi_nh3 0 no nh3 9830
#
#   # the five-config subtraction ladder
#   for c in nh3 nd3 empty_cell_lhe no_cell empty_cell; do
#       ./submit_production_v3.sh 40 4000 lumi_$c 0 no $c 9830
#   done
#
#   # add 20 more jobs to a run that already has 0..39
#   ./submit_production_v3.sh 20 4000 lumi_nh3 40 no nh3 9830
#
# SIZING.  The wall-clock request is LIFETIME, 8h by default; set it in the
# environment to change it.  SINCE THE NEUTRON-TIME FIX the dense targets cost
# roughly twice what they did, so 3.93e7 protons a job no longer fits in 8h:
# at that size ND3 lost 70-82% of its jobs to the wall and NH3 10-75%, while
# the helium and vacuum configs lost almost none.  Budget by config, or raise
# LIFETIME, or do both:
#
#   LIFETIME=23h ./submit_production_v3.sh ...     # ask for more wall clock
#
# Held jobs: read the hold reason first.  An 8h elapsed time on every one is
# the lifetime wall, and releasing those just burns another 8h for nothing --
# they need resubmitting smaller, not releasing.  Held jobs: read the hold reason
# before releasing, since a lifetime overrun just hits the same wall again.
#
# DETAILED=true also writes tree.root, the per-hit trees.  MEASURED at 7.09 MB
# per bucket, so this is a diagnostic run at low statistics, not production:
# the script sizes --disk from that number and refuses what cannot fit.
#
#   # a detailed NH3 run at 4000 protons a bucket: 2.69 GB of tree per job
#   ./submit_production_v3.sh 20 1000 detail_nh3 0 no nh3 4000 true
#
# Note that tree size and runtime both scale with PROTONS TRACKED, so halving
# the protons per bucket buys no extra data -- it buys twice the buckets
# holding the same POT, at lower occupancy, which makes per-hit ancestry
# cleaner.  Scale EVENTS_PER_JOB up to keep the statistics.
#
# See WORKFLOW.md.
#===============================================

# Default parameters
NUM_JOBS=${1:-100}
EVENTS_PER_JOB=${2:-100000}
RUN_NAME=${3:-"production"}
START_JOB_ID=${4:-0}
USE_TIMESTAMP=${5:-"yes"}
# Target configuration and beam intensity, passed through to run_grid_job.sh.
# CONFIG is one of nh3 nd3 empty_cell_lhe no_cell empty_cell (see configs/README.md).
CONFIG=${6:-nh3}
PROTONS_PER_BUCKET=${7:-9830}
DETAILED=${8:-false}
# Wall-clock request.  Hardcoded at 8h until 2026-11-06, when the neutron-time
# fix made the dense targets much slower: tracking neutrons in every bucket
# instead of the first 532 roughly doubled the cost for NH3 and ND3, and 208
# jobs hit the 8h wall and held.  The light configs were untouched, which is
# the tell -- runtime now scales with how much material is in the cell.
LIFETIME=${LIFETIME:-8h}
# Where output lands on dCache.  Runs are filed under a group directory --
# today's date by default -- because the flat runs/ directory had accumulated
# every run ever made and it was no longer possible to tell which set a
# directory belonged to.  Use the SAME group name under sim_root/ when you
# copy down: PlotDir.h mirrors whatever sits below sim_root into sim_plots,
# so the grouping carries through to the figures by itself.
RUNS_BASE=${RUNS_BASE:-/pnfs/e1039/scratch/users/vansari/g4lumitar/runs}
RUNGROUP=${RUNGROUP:-$(date +%Y-%m-%d)}
case "${DETAILED}" in
  true|false) ;;
  *) echo "ERROR: DETAILED must be true or false, got '${DETAILED}'" >&2; exit 1 ;;
esac

# Disk request.  Production needs little: lumi.root is ~73 bytes a bucket.  A
# detailed run also writes tree.root, which records every step of every proton,
# so its size scales with PROTONS TRACKED, not with buckets.
#
# MEASURED 2026-10-29: 70,935,488 bytes of tree for 10 buckets at 9830 protons
# per bucket = 721.6 bytes per proton.  A disk budget is therefore a POT
# budget: halving the protons per bucket does not buy more data, it buys more
# buckets holding the same total.
TREE_B_PER_PROTON=721.6
DISK_GB=10
if [ "${DETAILED}" = "true" ]; then
    TREE_GB=$(awk -v n="${EVENTS_PER_JOB}" -v p="${PROTONS_PER_BUCKET}" -v b="${TREE_B_PER_PROTON}" 'BEGIN { printf "%.2f", n * p * b / 1073741824 }')
    # Twice the tree plus 4 GB covers the source build and the staged copy.
    DISK_GB=$(awk -v t="${TREE_GB}" 'BEGIN { d = t * 2 + 4; if (d < 10) d = 10; printf "%d", (d == int(d) ? d : int(d) + 1) }')
    TOTAL_GB=$(awk -v t="${TREE_GB}" -v n="${NUM_JOBS}" 'BEGIN { printf "%.1f", t * n }')
    POT=$(awk -v n="${EVENTS_PER_JOB}" -v p="${PROTONS_PER_BUCKET}" -v j="${NUM_JOBS}" 'BEGIN { printf "%.3g", n * p * j }')
    echo ""
    echo "DETAILED output requested:"
    echo "  protons per job     ${EVENTS_PER_JOB} buckets x ${PROTONS_PER_BUCKET} protons"
    echo "  tree.root per job   ${TREE_GB} GB  (at ${TREE_B_PER_PROTON} bytes per proton)"
    echo "  disk requested      ${DISK_GB} GB per job"
    echo "  total on /pnfs      ${TOTAL_GB} GB across ${NUM_JOBS} jobs"
    echo "  total POT           ${POT}"
    # A worker that cannot hold its own output wastes the whole run, so stop
    # now rather than discover it hours later.
    if awk -v t="${TREE_GB}" 'BEGIN { exit !(t > 15) }'; then
        echo ""
        echo "ERROR: ${TREE_GB} GB of tree per job is too much for a grid worker."
        echo "       Lower EVENTS_PER_JOB or PROTONS_PER_BUCKET and take the"
        echo "       statistics from more jobs instead."
        exit 1
    fi
    echo ""
fi

# VO group to submit under.  spinquest is the working default (a hand-run
# jobsub_submit -G spinquest is accepted and runs).  Kept as a variable rather
# than hardcoded in three places so it can be switched without editing:
#   JOBSUB_GROUP=seaquest ./submit_production_v3.sh ...
JOBSUB_GROUP="${JOBSUB_GROUP:-spinquest}"

# Generate RUN_ID with or without timestamp
if [ "$USE_TIMESTAMP" = "no" ] || [ "$USE_TIMESTAMP" = "NO" ] || [ "$USE_TIMESTAMP" = "n" ]; then
    RUN_ID="${RUN_NAME}"
    echo "NOTE: Using fixed run name without timestamp - multiple batches will share same directory"
else
    TIMESTAMP=$(date +%Y%m%d_%H%M%S)
    RUN_ID="${RUN_NAME}_${TIMESTAMP}"
fi

echo "========================================="
echo "Production Run Submission"
echo "========================================="
echo "Run ID:          $RUN_ID"
echo "Number of jobs:  $NUM_JOBS"
echo "Job ID range:    $START_JOB_ID to $((START_JOB_ID + NUM_JOBS - 1))"
echo "Events per job:  $EVENTS_PER_JOB"
echo "Target config:   $CONFIG"
echo "Protons/bucket:  $PROTONS_PER_BUCKET"
echo "Detailed output: $DETAILED"
echo "Total events:    $((NUM_JOBS * EVENTS_PER_JOB))"
echo "========================================="
echo ""

# Create run directory structure
# Each run gets its own output directory for organization
RUN_DIR="${RUNS_BASE}/${RUNGROUP}/${RUN_ID}"
OUTPUT_DIR="${RUN_DIR}/output"
METADATA_DIR="${RUN_DIR}/metadata"

echo "Creating directory structure..."
mkdir -p "${OUTPUT_DIR}"
mkdir -p "${METADATA_DIR}"

# Record job ID range for this run
FIRST_JOB_ID=$START_JOB_ID
LAST_JOB_ID=$((START_JOB_ID + NUM_JOBS - 1))

# Save run configuration
CONFIG_FILE="${METADATA_DIR}/run_config.txt"
cat > "${CONFIG_FILE}" <<EOF
========================================
Run Configuration: ${RUN_ID}
========================================
Timestamp:        ${TIMESTAMP}
Number of jobs:   ${NUM_JOBS}
Events per job:   ${EVENTS_PER_JOB}
Total events:     $((NUM_JOBS * EVENTS_PER_JOB))
Job ID range:     ${FIRST_JOB_ID} to ${LAST_JOB_ID}
Output directory: ${OUTPUT_DIR}

Beam Configuration:
  Energy:         120 GeV
  Particle:       proton
  RF Structure:   53.104 MHz (18.8 ns period)
  Bunch Length:   6.0 ns RMS
  Protons/bucket: 9830 (Poisson mean)
  Beam Size:      2 mm × 2 mm (sigma)
  Divergence:     0.1 mrad RMS
  Momentum Spread: 0.1% RMS

Detector Configuration:
  Target:         NH3 (Ammonia)
  Lumi Detector:  NaI (Sodium Iodide)
  Magnetic Field: 5.0 Tesla
  Uniform Region: 5 cm radius
  Decay Length:   10 cm

Physics:
  Physics List:   FTFP_BERT
  Production Cut: 1 mm

Submission Details:
  Submitted by:   $(whoami)
  Hostname:       $(hostname)
  Date:           $(date)
========================================
EOF

echo "✓ Configuration saved"
echo ""

# Create or reuse tarball
TARBALL_DIR="/pnfs/e1039/scratch/users/vansari/g4lumitar"
# The group is in the tarball name too.  Without it, resubmitting a run name
# in a new group would find the old group's tarball and either reuse stale
# sources or stop with the "sources have CHANGED" warning for no good reason.
TARBALL_PATH="${TARBALL_DIR}/geant4-lumi_${RUNGROUP}_${RUN_ID}.tar.gz"

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

# Fingerprint of everything that reaches the worker node.  All batches of one
# production must run identical code, so an existing tarball is still reused --
# but only after confirming it was built from the sources we have right now.
# Reusing a stale tarball silently shipped old code to the grid.
if command -v sha1sum >/dev/null 2>&1; then HASHER=sha1sum; else HASHER=shasum; fi
FINGERPRINT_FILE="${TARBALL_PATH}.fingerprint"
SOURCE_FINGERPRINT=$(cat "${SCRIPT_DIR}"/Hadr01/src/*.cc \
                         "${SCRIPT_DIR}"/Hadr01/include/*.hh \
                         "${SCRIPT_DIR}"/Hadr01/Hadr01.cc \
                         "${SCRIPT_DIR}"/Hadr01/CMakeLists.txt \
                         "${SCRIPT_DIR}"/run_grid_job.sh 2>/dev/null \
                     | ${HASHER} | awk '{print $1}')

BUILD_TARBALL="yes"

if [ -f "${TARBALL_PATH}" ]; then
    STORED_FINGERPRINT=$(cat "${FINGERPRINT_FILE}" 2>/dev/null)

    if [ "${STORED_FINGERPRINT}" = "${SOURCE_FINGERPRINT}" ]; then
        echo "Tarball already exists: ${TARBALL_PATH}"
        echo "Size: $(ls -lh ${TARBALL_PATH} | awk '{print $5}')"
        echo "Sources unchanged since it was built - reusing it for this run"
        BUILD_TARBALL="no"
    else
        echo "========================================="
        echo "WARNING: tarball exists but the sources have CHANGED"
        echo "========================================="
        echo "  Tarball:     ${TARBALL_PATH}"
        echo "  Built from:  ${STORED_FINGERPRINT:-<unknown - predates fingerprinting>}"
        echo "  Sources now: ${SOURCE_FINGERPRINT}"
        echo ""
        echo "Submitting as-is would run the OLD code on the grid."
        echo "Choose explicitly and re-run:"
        echo "  TARBALL=rebuild $0 ...   # repackage current sources (new code version)"
        echo "  TARBALL=reuse   $0 ...   # keep old tarball (more batches of an existing production)"
        echo "========================================="

        case "${TARBALL}" in
            rebuild)
                echo "TARBALL=rebuild: repackaging current sources"
                rm -f "${TARBALL_PATH}" "${FINGERPRINT_FILE}"
                BUILD_TARBALL="yes"
                ;;
            reuse)
                echo "TARBALL=reuse: keeping the existing tarball"
                BUILD_TARBALL="no"
                ;;
            *)
                echo "ERROR: refusing to submit until you choose. Nothing was submitted."
                exit 1
                ;;
        esac
    fi
    echo ""
fi

if [ "${BUILD_TARBALL}" = "yes" ]; then
    echo "Creating fresh tarball..."
    cd "${SCRIPT_DIR}"

    # dCache is write-once: an existing file must be removed before rewriting
    rm -f "${TARBALL_PATH}"

    # The Hadr01/make_plots exclude matches nothing in a current checkout --
    # that directory moved to sim_ana/ in the reorganisation.  It stays because
    # this script also runs from a checkout predating that move, where
    # Hadr01/make_plots is 3.4 GB and would land in the tarball.
    tar -czf "${TARBALL_PATH}" \
        --exclude='Hadr01/build/CMakeFiles' \
        --exclude='Hadr01/build/CMakeCache.txt' \
        --exclude='Hadr01/build/cmake_install.cmake' \
        --exclude='Hadr01/build/Makefile' \
        --exclude='Hadr01/build/Hadr01' \
        --exclude='Hadr01/build/*.root' \
        --exclude='Hadr01/build/*.log' \
        --exclude='Hadr01/build/results_*' \
        --exclude='Hadr01/build/output.*' \
        --exclude='Hadr01/build/tree.*' \
        --exclude='Hadr01/build/*.png' \
        --exclude='Hadr01/build/*.txt' \
        --exclude='Hadr01/make_plots' \
        --exclude='Grid_output' \
        --exclude='.git' \
        --exclude='*.tar.gz' \
        Hadr01/

    if [ $? -ne 0 ]; then
        echo "ERROR: Tarball creation failed"
        exit 1
    fi

    echo "${SOURCE_FINGERPRINT}" > "${FINGERPRINT_FILE}"

    echo "✓ Tarball created: $(ls -lh ${TARBALL_PATH} | awk '{print $5}')"
    echo "  Source fingerprint: ${SOURCE_FINGERPRINT}"
fi
echo ""

# Get worker script path
WORKER_SCRIPT="${SCRIPT_DIR}/run_grid_job.sh"

if [ ! -f "${WORKER_SCRIPT}" ]; then
    echo "ERROR: Worker script not found: ${WORKER_SCRIPT}"
    exit 1
fi

# Submit jobs in loop (proven method)
echo "Submitting ${NUM_JOBS} jobs to grid..."
echo ""

SUBMIT_LOG="${METADATA_DIR}/submit.log"
JOB_IDS_FILE="${METADATA_DIR}/job_ids.txt"

# Clear previous logs
> "${SUBMIT_LOG}"
> "${JOB_IDS_FILE}"

SUBMITTED_COUNT=0
FAILED_COUNT=0

for JOB_ID in $(seq $START_JOB_ID $((START_JOB_ID + NUM_JOBS - 1))); do
    echo -n "Submitting job ${JOB_ID} ($(($JOB_ID - $START_JOB_ID + 1))/${NUM_JOBS})..."

    jobsub_submit \
        -G ${JOBSUB_GROUP} \
        --memory=2000MB \
        --disk=${DISK_GB}GB \
        --expected-lifetime=${LIFETIME} \
        --resource-provides=usage_model=DEDICATED,OPPORTUNISTIC \
        -l '+SingularityImage="/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-wn-sl7:latest"' \
        -f ${TARBALL_PATH} \
        -d OUTPUT ${OUTPUT_DIR} \
        file://${WORKER_SCRIPT} \
        ${JOB_ID} \
        ${EVENTS_PER_JOB} \
        ${CONFIG} \
        ${PROTONS_PER_BUCKET} \
        ${DETAILED} >> "${SUBMIT_LOG}" 2>&1

    if [ $? -eq 0 ]; then
        echo " ✓"
        SUBMITTED_COUNT=$((SUBMITTED_COUNT + 1))

        # Extract job ID from last submission
        CLUSTER_ID=$(tail -20 "${SUBMIT_LOG}" | grep -oP "Use job id \K[0-9]+\.[0-9]+@.*\.fnal\.gov" | tail -1)
        if [ -n "${CLUSTER_ID}" ]; then
            echo "${CLUSTER_ID}" >> "${JOB_IDS_FILE}"
        fi
    else
        echo " ✗ FAILED"
        FAILED_COUNT=$((FAILED_COUNT + 1))
    fi

    # Small delay to avoid overwhelming scheduler
    sleep 0.2
done

echo ""
echo "========================================="
echo "Submission Summary"
echo "========================================="
echo "Submitted:   ${SUBMITTED_COUNT}/${NUM_JOBS}"
echo "Failed:      ${FAILED_COUNT}/${NUM_JOBS}"
echo ""

if [ ${SUBMITTED_COUNT} -eq 0 ]; then
    echo "ERROR: No jobs submitted successfully"
    echo "Check log: ${SUBMIT_LOG}"
    exit 1
fi

echo "Run ID:      ${RUN_ID}"
echo ""
echo "Monitor jobs:"
echo "  jobsub_q --user vansari -G ${JOBSUB_GROUP}"
echo ""
echo "Check output:"
echo "  ls ${OUTPUT_DIR}/"
echo ""
echo "Logs:"
echo "  ${SUBMIT_LOG}"
echo "  ${JOB_IDS_FILE}"
echo "========================================="

# Create monitoring script
MONITOR_SCRIPT="${METADATA_DIR}/monitor.sh"
cat > "${MONITOR_SCRIPT}" <<EOF
#!/bin/bash
echo "========================================="
echo "Run: ${RUN_ID}"
echo "========================================="
echo "Job ID range: ${FIRST_JOB_ID} to ${LAST_JOB_ID}"
echo ""
echo "Output Files for this run:"
# Count files matching our job ID range
FOUND_FILES=0
for id in {${FIRST_JOB_ID}..${LAST_JOB_ID}}; do
    if [ -f "${OUTPUT_DIR}/output_job_\${id}.root" ]; then
        FOUND_FILES=\$((FOUND_FILES + 1))
    fi
    if [ -f "${OUTPUT_DIR}/tree_job_\${id}.root" ]; then
        FOUND_FILES=\$((FOUND_FILES + 1))
    fi
done
EXPECTED_FILES=$((NUM_JOBS * 2))
echo "Found: \${FOUND_FILES} / \${EXPECTED_FILES} files"
echo ""
echo "Sample files from this run:"
ls -lh ${OUTPUT_DIR}/output_job_{${FIRST_JOB_ID}..${LAST_JOB_ID}}.root 2>/dev/null | head -5
echo ""
if [ "\${FOUND_FILES}" -ge "\${EXPECTED_FILES}" ]; then
    echo "Status: ✓ COMPLETE"
else
    echo "Status: ⚙ IN PROGRESS (\${FOUND_FILES}/\${EXPECTED_FILES} files)"
fi
echo "========================================="
EOF

chmod +x "${MONITOR_SCRIPT}"

echo ""
echo "Monitor this run:"
echo "  ${MONITOR_SCRIPT}"
echo ""

exit 0
