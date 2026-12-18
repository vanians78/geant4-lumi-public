#!/bin/bash

#===============================================
# Grid Job Script for Geant4 Luminosity Simulation
#===============================================

JOB_ID=$1
EVENTS_PER_JOB=$2
# Target configuration, one of the names in configs/ : nh3 (the default and
# the polarised running condition), nd3, empty_cell_lhe, no_cell, empty_cell.
# See configs/README.md.
CONFIG=${3:-nh3}
# Mean protons per RF bucket.  9830 is 2.3e12 over a 4.4 s spill; the
# commissioning data's POT-weighted mean is 6165, and the intensity scan
# sweeps this.  Counter occupancy is 0.5-12%, so a fixed MeV threshold is
# only weakly sensitive to it, but the absolute rate is not.
PROTONS_PER_BUCKET=${4:-9830}
# Detailed output: write the per-hit trees (tree.root) as well as lumi.root.
# MEASURED 2026-10-29: tree.root is 7.09 MB per RF bucket, because it records
# every step of all PROTONS_PER_BUCKET protons -- so the cost is 0.72 kB per
# proton and a disk budget is really a POT budget.  Production leaves this off;
# it is for per-hit diagnostics at low statistics.
DETAILED=${5:-false}
case "${DETAILED}" in
  true|false) ;;
  *) echo "ERROR: DETAILED must be true or false, got '${DETAILED}'" >&2; exit 1 ;;
esac

echo "========================================="
echo "Starting Grid Job"
echo "Job ID: $JOB_ID"
echo "Events per job: $EVENTS_PER_JOB"
echo "Target config: $CONFIG"
echo "Protons/bucket: $PROTONS_PER_BUCKET"
echo "Detailed output: $DETAILED"
echo "Node: $(hostname)"
echo "Date: $(date)"
echo "Working directory: $(pwd)"
echo "========================================="

#===============================================
# Setup CVMFS environment
#===============================================

echo ""
echo "Setting up Geant4/ROOT environment from CVMFS..."

if [ ! -f /cvmfs/larsoft.opensciencegrid.org/products/setup ]; then
    echo "ERROR: Cannot find CVMFS LArSoft products"
    exit 1
fi

source /cvmfs/larsoft.opensciencegrid.org/products/setup
echo "✓ CVMFS setup script sourced"

#===============================================
# Setup Geant4 with diagnostics
#===============================================

echo ""
echo "Attempting to setup Geant4 v4_11_1_p01ba -q e20:prof..."
setup geant4 v4_11_1_p01ba -q e20:prof

# Check if setup actually worked by checking environment variables
if [ -z "$GEANT4_DIR" ] && [ -z "$GEANT4_FQ_DIR" ]; then
    echo "WARNING: GEANT4_DIR not set after v4_11_1_p01ba setup"
    echo "Trying fallback: v4_10_6_p01f -q e20:prof..."
    setup geant4 v4_10_6_p01f -q e20:prof

    if [ -z "$GEANT4_DIR" ] && [ -z "$GEANT4_FQ_DIR" ]; then
        echo "ERROR: GEANT4_DIR still not set"
        echo "Trying to list available versions..."
        ups list -aK+ geant4 | head -20
        exit 1
    fi
fi

echo "✓ Geant4 setup succeeded"
echo "  GEANT4_DIR: $GEANT4_DIR"
echo "  GEANT4_FQ_DIR: $GEANT4_FQ_DIR"

#===============================================
# Setup ROOT
#===============================================

echo ""
echo "Setting up ROOT..."
setup root v6_28_12 -q e20:p3915:prof
if [ $? -ne 0 ]; then
    echo "WARNING: ROOT v6_28_12 setup failed, trying any version with e20..."
    setup root -q e20:prof
fi
echo "✓ ROOT setup complete"

#===============================================
# Setup CMake
#===============================================

echo ""
echo "Setting up CMake..."
setup cmake v3_27_4
if [ $? -ne 0 ]; then
    echo "WARNING: CMake v3_27_4 not available, trying latest..."
    setup cmake
fi
echo "✓ CMake setup complete"

#===============================================
# Verify environment
#===============================================

echo ""
echo "========================================="
echo "Environment Verification:"
echo "========================================="
echo "cmake:          $(which cmake 2>/dev/null || echo 'NOT FOUND')"
echo "root:           $(which root 2>/dev/null || echo 'NOT FOUND')"
echo "geant4-config:  $(which geant4-config 2>/dev/null || echo 'NOT FOUND')"
echo ""
echo "PATH excerpt (first 500 chars):"
echo "${PATH:0:500}"
echo ""
echo "GEANT4 environment variables:"
env | grep GEANT4 || echo "  (none set)"
echo "========================================="

# Final check
if ! command -v geant4-config &> /dev/null; then
    echo ""
    echo "ERROR: geant4-config not found in PATH"
    echo ""
    echo "Attempting manual PATH fix..."

    # Try to manually add Geant4 bin directory to PATH
    if [ -n "$GEANT4_FQ_DIR" ]; then
        export PATH="$GEANT4_FQ_DIR/bin:$PATH"
        echo "Added $GEANT4_FQ_DIR/bin to PATH"
    elif [ -n "$GEANT4_DIR" ]; then
        # Try common subdirectories
        for bindir in "$GEANT4_DIR/bin" "$GEANT4_DIR/*/bin"; do
            if [ -d "$bindir" ]; then
                export PATH="$bindir:$PATH"
                echo "Added $bindir to PATH"
                break
            fi
        done
    fi

    # Check again
    if ! command -v geant4-config &> /dev/null; then
        echo "ERROR: Still cannot find geant4-config after manual fix"
        echo ""
        echo "Directory structure of GEANT4_DIR:"
        if [ -n "$GEANT4_DIR" ]; then
            ls -la "$GEANT4_DIR" || echo "Cannot list $GEANT4_DIR"
        fi
        exit 1
    fi
fi

echo ""
echo "✓ All required tools verified"
echo "geant4-config version: $(geant4-config --version 2>/dev/null)"

#===============================================
# Verify extracted files and prepare build
#===============================================

echo ""
echo "========================================="
echo "Extracting source code..."
echo "========================================="

# jobsub delivers the source in one of two ways, and both have to work:
#
#   -f <tarball>              the .tar.gz itself is transferred to the worker
#                             (what submit_production_v3.sh uses)
#   --tar_file_name=dropbox:  jobsub publishes it to CVMFS via RCDS and sets
#                             INPUT_TAR_DIR_LOCAL to the ALREADY-EXTRACTED
#                             tree -- there is no tarball on the worker at all
#
# Only the first was handled before, so any dropbox:// submission died here
# with "geant4-lumi*.tar.gz not found".

if [ -n "${INPUT_TAR_DIR_LOCAL}" ] && [ -d "${INPUT_TAR_DIR_LOCAL}/Hadr01" ]; then
    echo "✓ Source pre-extracted by jobsub at: ${INPUT_TAR_DIR_LOCAL}"
    # That path is on CVMFS and read-only, so copy into the job scratch area
    # before building.
    cp -r "${INPUT_TAR_DIR_LOCAL}/Hadr01" ./
    if [ $? -ne 0 ]; then
        echo "ERROR: Failed to copy source from ${INPUT_TAR_DIR_LOCAL}"
        exit 1
    fi
    echo "✓ Source copied into $(pwd)"
else
    # Search for any geant4-lumi*.tar.gz file (supports timestamped tarballs)
    TARBALL_SEARCH_DIRS=(
        "."
        "./no_xfer/0/TRANSFERRED_INPUT_FILES"
        "${CONDOR_DIR_INPUT}"
        "${INPUT_TAR_DIR_LOCAL}"
    )

    TARBALL_PATH=""
    for search_dir in "${TARBALL_SEARCH_DIRS[@]}"; do
        if [ -n "$search_dir" ] && [ -d "$search_dir" ]; then
            FOUND_TARBALL=$(find "$search_dir" -maxdepth 1 -name "geant4-lumi*.tar.gz" 2>/dev/null | head -1)
            if [ -n "$FOUND_TARBALL" ] && [ -f "$FOUND_TARBALL" ]; then
                TARBALL_PATH="$FOUND_TARBALL"
                echo "✓ Found tarball at: $TARBALL_PATH"
                break
            fi
        fi
    done

    if [ -z "$TARBALL_PATH" ]; then
        echo "ERROR: source not found - no pre-extracted tree and no geant4-lumi*.tar.gz"
        echo ""
        echo "INPUT_TAR_DIR_LOCAL = '${INPUT_TAR_DIR_LOCAL}'"
        echo "CONDOR_DIR_INPUT    = '${CONDOR_DIR_INPUT}'"
        echo ""
        echo "Searched directories:"
        for dir in "${TARBALL_SEARCH_DIRS[@]}"; do
            echo "  - $dir"
        done
        echo ""
        echo "All .tar.gz files found:"
        find . -name "*.tar.gz" 2>/dev/null
        exit 1
    fi

    echo "Extracting tarball..."
    tar -xzf "$TARBALL_PATH"
    if [ $? -ne 0 ]; then
        echo "ERROR: Failed to extract tarball"
        exit 1
    fi
    echo "✓ Source code extracted successfully"
fi

if [ ! -d Hadr01 ]; then
    echo "ERROR: Hadr01/ not present after source setup"
    exit 1
fi

echo ""
echo "Extracted files in Hadr01/:"
ls -la Hadr01/

# Create build directory (or use existing one)
mkdir -p Hadr01/build

cd Hadr01/build || {
    echo "ERROR: Cannot cd to Hadr01/build"
    exit 1
}

echo "✓ Tarball extracted"
echo ""
echo "========================================="
echo "Building Geant4 simulation..."
echo "========================================="

cmake .. -DCMAKE_BUILD_TYPE=Release
if [ $? -ne 0 ]; then
    echo "ERROR: CMake configuration failed"
    exit 1
fi

make -j4
if [ $? -ne 0 ]; then
    echo "ERROR: Compilation failed"
    exit 1
fi

echo "✓ Build successful"

#===============================================
# Modify macro for this job
#===============================================

echo ""
echo "========================================="
echo "Preparing simulation macro..."
echo "========================================="

# Deterministic, job-specific random seeds derived from the job id.
# Guarantees no two jobs share an event stream (time(0) seeding collided
# whenever two jobs reached the executable in the same second) and lets any
# single job be reproduced exactly for debugging.
SEED1=$((1000003 + JOB_ID * 7919))
SEED2=$((2000003 + JOB_ID * 7919))
echo "Random seeds for job ${JOB_ID}: ${SEED1} ${SEED2}"

# Create job-specific macro
# Target configuration.  Written as macro lines here rather than read from
# configs/ so the job is self-contained in the tarball.  Keep in step with
# configs/*.mac -- that directory is the documented copy.
case "${CONFIG}" in
  nh3)      TGT="/testhadr/TargetMat         Ammonia" ;;
  nd3)      TGT="/testhadr/TargetMat         ND3" ;;
  # Cup on the beam with its KelF wall, full of helium instead of beads.
  # lhe and cell_lhe are earlier names, kept so older commands still run.
  empty_cell_lhe|lhe|cell_lhe)
            TGT="/testhadr/TargetMat         LiquidHelium" ;;
  # The insert is out of the beam, so EVERY volume mounted inside the nose is
  # helium -- not just the cell.  Until 2026-11-19 this case set only the cell
  # and its bath, leaving the aluminium lid and foil, nine NMR coils, the
  # ladder, the steel screws and the copper horn standing in a nose that was
  # otherwise pure helium; the lid alone carried 6.6% of B3.  The cryostat
  # itself stays -- Nose and AlCover are the vessel, not the insert.
  # all_lhe is the previous name.
  no_cell|all_lhe)
            TGT="/testhadr/TargetMat         LiquidHelium
/testhadr/CupMat            LiquidHelium
/testhadr/TargetTopMat      LiquidHelium
/testhadr/TargetBotMat      LiquidHelium
/testhadr/CupLidMat         LiquidHelium
/testhadr/CupFoilMat        LiquidHelium
/testhadr/ScrewMat          LiquidHelium
/testhadr/LadderMat         LiquidHelium
/testhadr/NMRMat            LiquidHelium
/testhadr/HornMat           LiquidHelium
/testhadr/NoseLHeMat        LiquidHelium" ;;
  # The cell on the beam with nothing in it: structure stays, helium goes.
  # CupMat is deliberately NOT set, so the KelF wall remains -- before
  # 2026-11-08 it was set to vacuum here too, which removed the cup as well
  # and made this a bare hole rather than an empty cell.
  empty_cell)
            TGT="/testhadr/TargetMat         G4_Galactic
/testhadr/TargetTopMat      G4_Galactic
/testhadr/TargetBotMat      G4_Galactic
/testhadr/NoseLHeMat        G4_Galactic" ;;
  # The old behaviour, kept under its old name so the 2026-11-06 runs can be
  # reproduced: nothing in the nose at all, KelF wall included.
  vacuum)
            TGT="/testhadr/TargetMat         G4_Galactic
/testhadr/TargetTopMat      G4_Galactic
/testhadr/TargetBotMat      G4_Galactic
/testhadr/CupMat            G4_Galactic
/testhadr/NoseLHeMat        G4_Galactic" ;;
  *) echo "ERROR: unknown CONFIG '${CONFIG}'" >&2; exit 1 ;;
esac

cat > macro_job_${JOB_ID}.in <<EOF
# Auto-generated macro for grid job ${JOB_ID}, config ${CONFIG}
#
# This must stay in step with Hadr01/macro_slim.in, which is the reference.
# It drifted once -- CupMat was still the misspelled "kelF" that silently
# left the cup walls aluminium, sigmaX/Y were 2 mm instead of the measured
# 3.5/2.5, and the bunch length was 6 ns instead of 1 -- and every grid run
# made in that window is wrong.  If you change one, change both.
/control/verbose 0
/run/verbose 0
/tracking/verbose 0

# Detector configuration
/testhadr/TargetMat         Ammonia
/testhadr/TargetTopMat      LiquidHelium
/testhadr/TargetBotMat      LiquidHelium
/testhadr/LumiMat           EJ200
/testhadr/NoseLHeMat        LiquidHelium
/testhadr/NoseMat           StainlessSteel
/testhadr/AlCoverMat        G4_Al
/testhadr/StCoverMat        StainlessSteel
/testhadr/StDiscMat         StainlessSteel
/testhadr/NMRMat            CopperCladSteelWithSilver
/testhadr/HornMat           G4_Cu
/testhadr/LadderMat         Al6061
/testhadr/CupMat            KelF

# Target configuration for this job, overriding the lines above.
${TGT}

# Beam.  Spot and divergence are the measured spill-monitor numbers; the
# bunch length is the RF bucket's, not the 6 ns that was here before.
/beam/sigmaX 3.5 mm
/beam/sigmaY 2.5 mm
/beam/divergence 0.1 mrad
/beam/useRFStructure true
/beam/rfPeriod 18.8 ns
/beam/bunchLength 1.0 ns
/beam/meanProtonsPerBucket ${PROTONS_PER_BUCKET}
/beam/momentumSpread 0.001

# Physics
# Electromagnetic secondaries are tracked (the default).  Stated explicitly so
# the choice is visible in every job log: with them killed the luminosity
# monitor records ~12x fewer hits.
/testhadr/KillEMSecondaries false
/testhadr/CutsAll          1 mm
/testhadr/Physics          FTFP_BERT

# Output
# lumi.root is one row per RF bucket: 60.2 bytes raw, ~10 on disk after
# merging, so 160k buckets is ~1.6 MB.
#
# DetailedOutput adds tree.root, the per-hit trees, MEASURED at 7.09 MB per
# bucket -- 0.72 kB per proton tracked.  At 1e12 POT that is 720 TB, so it is
# off for production and on only for low-statistics diagnostics.
/testhadr/DetailedOutput   ${DETAILED}
/testhadr/histo/fileName output_job_${JOB_ID}

# Random seeds (deterministic from job id; overrides the fallback in Hadr01.cc)
/random/setSeeds ${SEED1} ${SEED2}

# Initialize and run
/run/initialize
/gun/particle proton
/gun/energy 120. GeV
/run/beamOn ${EVENTS_PER_JOB}
EOF

echo "✓ Macro created: macro_job_${JOB_ID}.in"
echo "  Events: ${EVENTS_PER_JOB}"

#===============================================
# Run simulation
#===============================================

echo ""
echo "========================================="
echo "Running simulation..."
echo "========================================="
echo "Start time: $(date)"

./Hadr01 macro_job_${JOB_ID}.in > simulation_${JOB_ID}.log 2>&1
SIMULATION_EXIT_CODE=$?

echo "End time: $(date)"
echo ""

# Copy simulation log (always, for debugging)
cp simulation_${JOB_ID}.log /srv/out_OUTPUT/ 2>/dev/null

# Check exit code - proceed if 0 (success) or 139 (cleanup segfault)
if [ $SIMULATION_EXIT_CODE -eq 0 ]; then
    echo "✓ Simulation completed successfully (exit code 0)"
elif [ $SIMULATION_EXIT_CODE -eq 139 ]; then
    echo "WARNING: Simulation exited with code 139 (segmentation fault)"
    echo "This is a known Geant4/ROOT cleanup crash that occurs after file writing."
    echo "Checking if ROOT files were created..."
    echo ""
    echo "Last 50 lines of simulation log:"
    tail -50 simulation_${JOB_ID}.log
else
    echo "ERROR: Simulation failed with exit code $SIMULATION_EXIT_CODE"
    echo ""
    echo "Last 50 lines of simulation log:"
    tail -50 simulation_${JOB_ID}.log
    exit $SIMULATION_EXIT_CODE
fi

#===============================================
# Copy output files (for exit code 0 or 139)
#===============================================

echo ""
echo "========================================="
echo "Copying output files to OUTPUT directory..."
echo "========================================="

# Move rather than copy.  /srv/out_OUTPUT is on the same filesystem as the
# working directory, so a move is a rename: instant, and it does not need a
# second copy of the file on the worker's scratch disk.  Copying doubled peak
# disk usage -- at 1000 events the 2.4-2.9 GB tree needed ~5.9 GB of headroom,
# and at 5000 events the copy alone would be ~28 GB.
# Sizes are captured before the move, since the source is gone afterwards.
if [ -f "output_job_${JOB_ID}.root" ]; then
    OUTPUT_SIZE=$(ls -lh output_job_${JOB_ID}.root | awk '{print $5}')
    mv output_job_${JOB_ID}.root /srv/out_OUTPUT/
    echo "✓ Moved output_job_${JOB_ID}.root (${OUTPUT_SIZE})"
else
    echo "ERROR: output_job_${JOB_ID}.root not found!"
    exit 1
fi

# lumi.root is the product of a production job and its absence is fatal.
if [ -f "lumi.root" ]; then
    LUMI_SIZE=$(ls -lh lumi.root | awk '{print $5}')
    mv lumi.root /srv/out_OUTPUT/lumi_job_${JOB_ID}.root
    echo "✓ Moved lumi.root (${LUMI_SIZE})"
else
    echo "ERROR: lumi.root not found!"
    exit 1
fi

# tree.root only exists when /testhadr/DetailedOutput is on, which production
# jobs leave off.  Missing is the normal case, not a failure.
if [ -f "tree.root" ]; then
    TREE_SIZE=$(ls -lh tree.root | awk '{print $5}')
    mv tree.root /srv/out_OUTPUT/tree_job_${JOB_ID}.root
    echo "✓ Moved tree.root (${TREE_SIZE})"
else
    echo "  (no tree.root -- slim output, as expected for a production job)"
fi

echo ""
echo "Files in OUTPUT directory:"
ls -lh /srv/out_OUTPUT/

echo ""
echo "✓ Output files moved successfully"

echo ""
echo "========================================="
echo "Grid job completed successfully"
echo "Job ID: $JOB_ID"
echo "========================================="

exit 0
