# Geant4 Luminosity Simulation

GEANT4-based Monte Carlo simulation for luminosity monitor studies in a 120 GeV proton beam experiment with RF beam structure and magnetic field effects.

## Quick Start

### Building the Code

```bash
cd Hadr01
mkdir -p build && cd build
cmake ..
make -j4
```

### Running Locally

```bash
# Interactive mode with visualization
./Hadr01

# Batch mode with macro file
./Hadr01 macro.in FTFP_BERT
```

### Running on Fermilab Grid

```bash
# Source your own ROOT/Geant4 environment first (source_local.sh on the gpvm)

# Submit a run: 40 jobs x 4000 RF buckets, NH3, 9830 protons per bucket
./submit_production_v3.sh 40 4000 lumi_nh3 0 no nh3 9830

# Watch them
jobsub_q -G spinquest --user vansari

# Merge when they land -- plain hadd, there is no merge script
RUNS=/pnfs/e1039/scratch/users/vansari/g4lumitar/runs
hadd -f lumi.root $RUNS/lumi_nh3/output/lumi_job_*.root
```

See [WORKFLOW.md](WORKFLOW.md) for the whole pipeline, local and grid.

## Simulation Configuration

- **Beam**: 120 GeV protons with RF structure (53.104 MHz, 18.8 ns period)
- **Target**: NH₃ (Ammonia) cylindrical target
- **Detector**: NaI (Sodium Iodide) luminosity monitor
- **Magnetic Field**: 5.0 Tesla uniform field
- **Physics List**: FTFP_BERT hadronic physics
- **Events**: Each event = 1 RF bucket (~9830 protons, Poisson distributed)

## Code Structure

### Hadr01/ - Main Simulation Code

**Core Components:**
- `Hadr01.cc` - Main application entry point
- `DetectorConstruction.{cc,hh}` - Geometry definition (target, detector, world volume)
- `CustomMagneticField.{cc,hh}` - Magnetic field implementation
- `PrimaryGeneratorAction.{cc,hh}` - RF beam structure and particle generation
- `EventAction.{cc,hh}` - Per-event data processing and RF bucket handling
- `RunAction.{cc,hh}` - Run initialization and termination
- `SteppingAction.{cc,hh}` - Step-by-step particle tracking

**Sensitive Detectors:**
- `LumiSD.{cc,hh}` - Luminosity monitor (NaI detector) hit processing
- `CheckVolumeSD.{cc,hh}` - Target volume scoring

**Data Output:**
- `HistoManager.{cc,hh}` - ROOT histogram management
- Output: `output.root` (histograms), `tree.root` (event-by-event data)

**Macro Files:**
- `macro.in` - Standard batch execution macro
- `vis.mac`, `vis_part.mac` - Visualization macros
- `init_vis.mac` - Visualization initialization

### Grid Workflow Scripts

Four scripts, and they are the only ones. Earlier generations were deleted
rather than left to be mistaken for live; `git log` has them.

- `run_local_parallel.sh` - one run across several cores on one machine, merged
- `run_intensity_scan.sh` - one worker per beam intensity
- `submit_production_v3.sh` - submit a run to FermiGrid
- `run_grid_job.sh` - what a grid worker runs; never called by hand
- `configs/` - target macro fragments forming the subtraction ladder

### Analysis

- `sim_ana/` - ROOT analysis macros (run from the repository root)
- `sim_root/` - simulated run output, one directory per run
- `sim_plots/` - every plot the macros draw

## Output Files

- `lumi.root` - production output: one row per RF bucket (`bucket_id`,
  `n_proton`, `edep[4]`, `edep_target[4]`, `nhit[4]`, `target_edep`). The
  discriminator threshold is applied offline on the per-bucket summed `edep`,
  so one run answers every threshold.
- `output.root` - histograms (energy deposition, particle spectra)
- `tree.root` - per-hit TTree (energy, position, time, particle type)

## Documentation

- [WORKFLOW.md](WORKFLOW.md) - running locally, on the grid, merging, analysing
- [README2.md](README2.md) - repository layout and the analysis macros
- [configs/README.md](configs/README.md) - the target subtraction ladder
