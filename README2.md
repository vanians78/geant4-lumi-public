# README2.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a Geant4-based Monte Carlo simulation project for luminosity monitoring in particle physics experiments. The main simulation is located in the `Hadr01/` directory, which is a modified version of the Geant4 hadronic physics example for beam-target interaction studies.

## Build System

The project uses CMake with ROOT and Geant4 dependencies. Build commands:

```bash
cd Hadr01/build
cmake ..
make
```

The build produces the `Hadr01` executable in the build directory.

## Running Simulations

### Interactive Mode
```bash
cd Hadr01/build
./Hadr01
```

### Batch Mode
```bash
cd Hadr01/build
./Hadr01 macro.in [PHYSICS_LIST]
```

Example with physics list:
```bash
./Hadr01 macro.in FTFP_BERT
```

### Physics Lists
Available physics lists can be viewed with `/testhadr/ListPhysics` command. Common ones include:
- `FTFP_BERT` (default in macro.in)
- `QGSP_BERT`
- `QBBC`

## Architecture

### Core Components

- **DetectorConstruction**: Complex multi-component detector geometry including:
  - Target (ammonia with elliptical shape)
  - Luminosity detector (sodium iodide)
  - NMR coils, horns, ladders
  - Various covers and structural elements

- **PrimaryGeneratorAction**: Proton beam generation with configurable energy and beam parameters

- **Sensitive Detectors**:
  - `LumiSD`: Luminosity detector for particle energy deposition
  - `TargetSD`: Target region hit collection

- **Physics**: Modular physics lists with hadronic and electromagnetic processes

- **Analysis**: ROOT-based histogramming via `HistoManager`

### Key Geometry Features
- Elliptical target geometry with multiple material components
- Complex NMR coil arrangements
- Detailed nose cone and cover structures
- Luminosity detector positioned downstream

## Configuration

### Materials
Set via macro commands in `macro.in`:
- `/testhadr/TargetMat Ammonia`
- `/testhadr/LumiMat G4_SODIUM_IODIDE`
- `/testhadr/NMRMat CopperCladSteelWithSilver`

### Beam Parameters
- `/gun/particle proton`
- `/gun/energy 120. GeV`
- `/beam/sigmaX 1 mm` (beam spread)
- `/beam/POT 1` (protons on target)

### Output
- ROOT files: `output.root`, `tree.root`
- Histograms normalized to number of events
- Energy deposition profiles and particle spectra

## File Structure

Everything the simulation reads lives under `Hadr01/`; everything it produces
lives in one of the three `sim_*` directories at the repository root.

- `Hadr01/Hadr01.cc`: main application
- `Hadr01/src/`, `Hadr01/include/`: source files and headers
- `Hadr01/macro.in`: full simulation configuration
- `Hadr01/macro_slim.in`: production configuration, one row per RF bucket
- `Hadr01/vis*.mac`: visualization macros
- `Hadr01/build/`: cmake build tree and the `Hadr01` executable
- `configs/`: macro fragments for the target subtraction ladder (`nd3`,
  `empty_cell_lhe`, `no_cell`, `empty_cell`), passed as the override argument to the
  run scripts
- `sim_root/`: every simulated run's ROOT output, one directory per run
- `sim_ana/`: the ROOT analysis macros
- `sim_plots/`: every plot the macros draw
- `*.sh` at the root: run, submission and merge scripts

`sim_root/` and `sim_plots/` are gitignored -- they are regenerated, never
committed. Nothing is edited on the gpvm; it is a pull-and-build target.

### Two conventions, and they are not negotiable

**`Hadr01/` is pure simulation.** Geant4 sources, headers, macros and the build
tree, and nothing else. No plots, no PDFs, no analysis scripts, no ROOT output.
Analysis macros live in `sim_ana/`, run output in `sim_root/`, plots in
`sim_plots/`. `.gitignore` enforces this for `.png`, `.pdf`, `.eps`, `.root`
and `result_*/` under `Hadr01/`, so a stray file cannot be committed there by
accident. Every `.mac` and `.in` that must reach the build directory has to be
listed in `Hadr01_SCRIPTS` in `Hadr01/CMakeLists.txt` -- one left out is not
copied, and a hand-copied build copy then goes stale silently, which looks
exactly like a geometry change not having happened.

**Where a plot goes is decided by `sim_ana/PlotDir.h`, not by each macro.**
Two rules, chosen by how many runs a macro reads:

| the macro reads | plots go to | helper |
|---|---|---|
| one run | `sim_plots/<its whole path below sim_root>/` | `PlotDirForRun(path)` |
| several runs | `sim_plots/<their group>/<comparison>_<date drawn>/` | `PlotDirForCompare(tag, refInput)` |

Both mirror whatever sub-directory the runs are filed under, so
`sim_root/2026_11_05/lumi_nh3_p4273/` plots to
`sim_plots/2026_11_05/lumi_nh3_p4273/` and a ladder over that set lands in
`sim_plots/2026_11_05/ladder_<date>/`. Pass `PlotDirForCompare` one of the
input paths so it can find the group; without it the comparison goes to the
top level as before.

Mirroring suits a single run: the run directory's name is already unique and
already carries its date. A comparison has no one name to mirror, so it takes
the comparison's name plus the day it was drawn -- comparisons get redone as
more data lands, and the figure that went into a talk must not be overwritten
by a later, different one.

### Two POTs, and they are different numbers

`RunInfo.h` reports both, and a plot or table must say which it means.

- **simulated POT** -- `sum(n_proton)` over the buckets in the file. What was
  actually generated. Every rate per proton divides by this.
- **beam-equivalent POT** -- `mean protons per bucket x 2.340e8`, the POT one
  real 4.4 s spill delivers at that intensity. 9830 protons a bucket is
  2.30e12 a spill. This is the number the commissioning data is quoted
  against, and it is what makes a simulated intensity comparable to a measured
  `G2SEM`.

Their ratio is the fraction of a single spill a run covers, and it is small:
the 8973 runs are 6.7e-4 of one spill.

### POT comes from the file, never from the name

Exposure is `sum(n_proton)` over the buckets in `lumi.root`, which
`sim_ana/RunInfo.h` reads. It is never `buckets x nominal`, for two reasons:
`n_proton` is a Poisson draw, and a merged run holds only the jobs that came
back. A held job removes its buckets and says nothing; a nominal POT then
overstates the exposure and quietly inflates every rate per proton. Rates stay
correct when the POT is read from the same file as the counts -- the run simply
has less exposure, and larger errors, than its name suggests. `bucket_id`
restarts per job, so counting its restarts counts the jobs that landed.

Every comparison directory also carries an `inputs.txt` naming the runs that
went in, their bucket counts and the threshold, written as the inputs are read
so a partial set is recorded as partial. A comparison plot without that record
cannot be reproduced. Use `PlotInputsReset` and `PlotInput` for it.

## Analysis Scripts

Run these from the repository root, so the default `sim_root/` input and
`sim_plots/` output paths resolve:

- `sim_ana/AnaLadder.C`: the target subtraction ladder. Attributes counter rate
  to the ammonia beads, the KelF cell walls, the LHe bath and the irreducible
  floor, by differencing consecutive configs.
  `root -l -b -q 'sim_ana/AnaLadder.C'`, or pass a pattern and a threshold.
- `sim_ana/AnaRunList.C`: what every run actually delivered -- jobs present,
  buckets, and POT summed from `n_proton` in the file. Run this first after a
  grid run lands: it is the only thing that shows a run short of jobs.
  `root -l -b -q 'sim_ana/AnaRunList.C("sim_root/lumi_*", 40)'`
- `sim_ana/AnaIntensity.C`: the protons-per-bucket scan. Takes a GLOB, not a
  `%d` pattern, and discovers its scan points from the runs that exist; the
  axis is the intensity each run delivered, not the one in its name. Prints raw
  counts and their Poisson error FIRST, because the low-intensity points carry
  much less exposure than the high ones -- a trend there is noise until the
  counts say otherwise.
  `root -l -b -q 'sim_ana/AnaIntensity.C("sim_root/lumi_nh3_p*", 0.10)'`
- `sim_ana/AnaRatioVsThreshold.C`: B3/B2 and B4/B2 against discriminator
  threshold for several geometries, with the measured band.
- `sim_ana/AnaDataVsSim.C`, `sim_ana/AnaCut.C`: single-run comparisons.
- `sim_ana/RunAllAnalysis.sh <RUN_ID>`: the legacy batch over a merged grid run;
  writes into `sim_plots/<RUN_ID>/`.
- `sim_ana/lumi_data/`: the measured commissioning data with its own macros,
  self-contained -- run those from inside that directory.
- `sim_ana/magnetic_field_map/`: the COMSOL field map and its python analysis.

## Dependencies

- Geant4 (with UI and visualization drivers)
- ROOT (for histogramming and analysis)
- CMake (minimum version 2.6)

