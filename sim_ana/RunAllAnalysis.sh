#!/bin/bash

# RunAllAnalysis.sh - Run all comprehensive analysis scripts
#
# Usage: ./RunAllAnalysis.sh <RUN_ID>
# Example: ./RunAllAnalysis.sh final_test_20260113_130807

RUN_ID=$1

if [ -z "${RUN_ID}" ]; then
    echo "Usage: $0 <RUN_ID>"
    echo ""
    echo "Available runs:"
    ls -1 /pnfs/e1039/scratch/users/vansari/g4lumitar/runs/ 2>/dev/null | head -10
    exit 1
fi

RUNS_DIR="/pnfs/e1039/scratch/users/vansari/g4lumitar/runs"
MERGED_DIR="${RUNS_DIR}/${RUN_ID}/merged"
TREE_FILE="${MERGED_DIR}/tree_merged.root"
OUTPUT_FILE="${MERGED_DIR}/output_merged.root"

echo "============================================================"
echo "         COMPREHENSIVE GEANT4 ANALYSIS SUITE               "
echo "============================================================"
echo "Run ID: ${RUN_ID}"
echo "Merged directory: ${MERGED_DIR}"
echo ""

# Check if merged directory exists
if [ ! -d "${MERGED_DIR}" ]; then
    echo "ERROR: Merged directory not found: ${MERGED_DIR}"
    echo "Run merge_production.sh first!"
    exit 1
fi

# Check if ROOT files exist
if [ ! -f "${TREE_FILE}" ]; then
    echo "ERROR: tree_merged.root not found!"
    echo "Run merge_production.sh first!"
    exit 1
fi

if [ ! -f "${OUTPUT_FILE}" ]; then
    echo "WARNING: output_merged.root not found!"
    echo "Some histogram analysis will be skipped."
fi

echo "Starting comprehensive analysis..."
echo "This may take a few minutes depending on data size."
echo ""

# Plots go under the repository's sim_plots/, one directory per run, rather
# than beside the merged files on /pnfs.
SELF_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(dirname "${SELF_DIR}")"
RESULTS_DIR="${REPO_ROOT}/sim_plots/${RUN_ID}"
mkdir -p "${RESULTS_DIR}"

# Create symbolic links to the merged files in results directory
# Absolute, so the links work wherever RESULTS_DIR is.
cd "${RESULTS_DIR}"
ln -sf "${TREE_FILE}" tree.root
ln -sf "${OUTPUT_FILE}" output.root
cd -

# Where the analysis macros are, independent of the caller's cwd.
SCRIPT_DIR="${SELF_DIR}"

# Run all analysis from the results directory
cd "${RESULTS_DIR}"

echo "=== STEP 1: Histogram Analysis ==="
if [ -f "output.root" ]; then
    root -l -b -q ${SCRIPT_DIR}/AnaHistograms.cc > analysis_log_histograms.txt 2>&1
    if [ $? -eq 0 ]; then
        echo "✓ Histogram analysis completed successfully"
    else
        echo "✗ Histogram analysis failed - check ${RESULTS_DIR}/analysis_log_histograms.txt"
    fi
else
    echo "⚠ Skipping histogram analysis - output.root not found"
fi

echo "=== STEP 2: Volume-Specific Analysis ==="
root -l -b -q ${SCRIPT_DIR}/AnaTree4.cc > analysis_log_tree4.txt 2>&1
if [ $? -eq 0 ]; then
    echo "✓ Volume analysis completed successfully"
else
    echo "✗ Volume analysis failed - check ${RESULTS_DIR}/analysis_log_tree4.txt"
fi

echo "=== STEP 3: Primary Particle Analysis ==="
root -l -b -q ${SCRIPT_DIR}/AnaTreePrimary.cc > analysis_log_primary.txt 2>&1
if [ $? -eq 0 ]; then
    echo "✓ Primary analysis completed successfully"
else
    echo "✗ Primary analysis failed - check ${RESULTS_DIR}/analysis_log_primary.txt"
fi

echo "=== STEP 4: Secondary Particle Flow Analysis ==="
root -l -b -q ${SCRIPT_DIR}/SecondaryAnalysis.cc > analysis_log_secondary.txt 2>&1
if [ $? -eq 0 ]; then
    echo "✓ Secondary analysis completed successfully"
else
    echo "✗ Secondary analysis failed - check ${RESULTS_DIR}/analysis_log_secondary.txt"
fi

echo "=== STEP 5: Coincidence Analysis ==="
root -l -b -q ${SCRIPT_DIR}/AnaCoincidence.cc > analysis_log_coincidence.txt 2>&1
if [ $? -eq 0 ]; then
    echo "✓ Coincidence analysis completed successfully"
else
    echo "✗ Coincidence analysis failed - check ${RESULTS_DIR}/analysis_log_coincidence.txt"
fi

echo "=== STEP 6: Luminosity Analysis ==="
root -l -b -q ${SCRIPT_DIR}/AnaLuminosity.cc > analysis_log_luminosity.txt 2>&1
if [ $? -eq 0 ]; then
    echo "✓ Luminosity analysis completed successfully"
else
    echo "✗ Luminosity analysis failed - check ${RESULTS_DIR}/analysis_log_luminosity.txt"
fi

echo "=== STEP 7: Master Cross-Correlation Analysis ==="
root -l -b -q ${SCRIPT_DIR}/AnaComplete.cc > analysis_log_complete.txt 2>&1
if [ $? -eq 0 ]; then
    echo "✓ Master analysis completed successfully"
else
    echo "✗ Master analysis failed - check ${RESULTS_DIR}/analysis_log_complete.txt"
fi

# Return to script directory
cd "${SCRIPT_DIR}"

echo
echo "============================================================"
echo "                  ANALYSIS COMPLETE!                       "
echo "============================================================"

echo "Results are organized in: ${RESULTS_DIR}/"
echo
echo "Key outputs:"
echo "  • result_histograms/         - All 37 histogram plots + summary"
echo "  • result_tree4/              - Volume-specific hit analysis"
echo "  • result_primary/            - Primary beam characteristics"
echo "  • result_secondary_analysis/ - Secondary particle flow & efficiency"
echo "  • result_coincidence/        - PMT coincidence analysis"
echo "  • result_luminosity/         - Comprehensive luminosity study"
echo "  • result_complete/           - Master dashboard + correlations"
echo
echo "Quick view commands:"
echo "  ls -la ${RESULTS_DIR}/"
echo "  find ${RESULTS_DIR}/ -name '*.png' | head -10"
echo "  cat ${RESULTS_DIR}/result_complete/master_analysis_summary.txt"
echo "============================================================"

# Create quick summary
echo "Creating quick summary..."
SUMMARY_FILE="${RESULTS_DIR}/ANALYSIS_SUMMARY.txt"

echo "=== GEANT4 ANALYSIS RESULTS SUMMARY ===" > $SUMMARY_FILE
echo "Run ID: ${RUN_ID}" >> $SUMMARY_FILE
echo "Generated: $(date)" >> $SUMMARY_FILE
echo >> $SUMMARY_FILE

# Count files created
HIST_COUNT=$(find ${RESULTS_DIR}/result_histograms -name "*.png" 2>/dev/null | wc -l)
TREE4_COUNT=$(find ${RESULTS_DIR}/result_tree4 -name "*.png" 2>/dev/null | wc -l)
PRIMARY_COUNT=$(find ${RESULTS_DIR}/result_primary -name "*.png" 2>/dev/null | wc -l)
SECONDARY_COUNT=$(find ${RESULTS_DIR}/result_secondary_analysis -name "*.png" 2>/dev/null | wc -l)
COINC_COUNT=$(find ${RESULTS_DIR}/result_coincidence -name "*.png" 2>/dev/null | wc -l)
LUMI_COUNT=$(find ${RESULTS_DIR}/result_luminosity -name "*.png" 2>/dev/null | wc -l)
COMPLETE_COUNT=$(find ${RESULTS_DIR}/result_complete -name "*.png" 2>/dev/null | wc -l)

echo "ANALYSIS MODULES COMPLETED:" >> $SUMMARY_FILE
echo "  Histograms: $HIST_COUNT plots generated" >> $SUMMARY_FILE
echo "  Volume Analysis: $TREE4_COUNT plots generated" >> $SUMMARY_FILE
echo "  Primary Analysis: $PRIMARY_COUNT plots generated" >> $SUMMARY_FILE
echo "  Secondary Flow: $SECONDARY_COUNT plots generated" >> $SUMMARY_FILE
echo "  Coincidence: $COINC_COUNT plots generated" >> $SUMMARY_FILE
echo "  Luminosity Analysis: $LUMI_COUNT plots generated" >> $SUMMARY_FILE
echo "  Master Analysis: $COMPLETE_COUNT plots generated" >> $SUMMARY_FILE
echo >> $SUMMARY_FILE

TOTAL_PLOTS=$((HIST_COUNT + TREE4_COUNT + PRIMARY_COUNT + SECONDARY_COUNT + COINC_COUNT + LUMI_COUNT + COMPLETE_COUNT))
echo "TOTAL PLOTS CREATED: $TOTAL_PLOTS" >> $SUMMARY_FILE
echo >> $SUMMARY_FILE

echo "RESULTS LOCATION:" >> $SUMMARY_FILE
echo "  ${RESULTS_DIR}/" >> $SUMMARY_FILE
echo >> $SUMMARY_FILE

echo "LOG FILES:" >> $SUMMARY_FILE
echo "  analysis_log_histograms.txt" >> $SUMMARY_FILE
echo "  analysis_log_tree4.txt" >> $SUMMARY_FILE
echo "  analysis_log_primary.txt" >> $SUMMARY_FILE
echo "  analysis_log_secondary.txt" >> $SUMMARY_FILE
echo "  analysis_log_coincidence.txt" >> $SUMMARY_FILE
echo "  analysis_log_luminosity.txt" >> $SUMMARY_FILE
echo "  analysis_log_complete.txt" >> $SUMMARY_FILE
echo >> $SUMMARY_FILE

echo "Quick summary saved to: $SUMMARY_FILE"
echo
echo "Analysis suite complete! Check ${RESULTS_DIR}/ for all outputs."
