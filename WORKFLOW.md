# Workflow

Three generations of submission script used to live here; this describes the
only one that is live. Four scripts do everything:

| script | where it runs | what it does |
|---|---|---|
| `run_local_parallel.sh` | Mac or gpvm | one run across several cores, merged |
| `run_intensity_scan.sh` | Mac or gpvm | one worker per beam intensity |
| `submit_production_v3.sh` | gpvm | submits a run to FermiGrid |
| `run_grid_job.sh` | grid worker | builds and runs one job (never called by hand) |

Nothing is edited on the gpvm. It is a pull-and-build target: edit on the Mac,
push, pull there.

## The unit of simulation

One Geant4 event is one RF bucket: 18.8 ns holding a Poisson-distributed mean
of `/beam/meanProtonsPerBucket` protons, 9830 at design intensity. A 4.4 s
spill is 2.34e8 buckets. Protons on target are therefore

    POT = sum of n_proton over the buckets in the file

read out of `lumi.root`, not `buckets x nominal`. The nominal is wrong twice
over: `n_proton` is a Poisson draw about the requested mean, and a merged run
holds only the jobs that came back. Intensity matters too -- a scan point at
1000 protons per bucket delivers a tenth of the exposure of one at 9830 for the
same number of buckets -- but that is already in the sum.

Production writes `lumi.root`: one row per bucket, with `bucket_id`,
`n_proton`, `edep[4]`, `edep_target[4]`, `nhit[4]` and `target_edep`. About 10
bytes per bucket once merged. **The discriminator threshold is applied offline**
on the per-bucket summed `edep`, so one run answers every threshold.

## Local runs

    ./run_local_parallel.sh <NJOBS> <BUCKETS_PER_JOB> [OUTDIR] [OVERRIDES]

    ./run_local_parallel.sh 8 2000                      # Mac, ~2 h
    ./run_local_parallel.sh 2 4000 x configs/nd3.mac    # gpvm, ND3

Each worker gets its own directory and its own RNG seeds, by the same formula
`run_grid_job.sh` uses, so local worker *j* and grid job *j* are the same beam.
The run directory takes a snapshot of the executable (`Hadr01.snapshot`), so
**rebuilding while a run is live is safe**.

Cost, measured rather than guessed: 2.30 s per bucket on one idle Mac core.
Eight workers on twelve cores run at ~61% CPU efficiency, so

    wall clock ~ BUCKETS_PER_JOB x 2.3 s / 0.61

On a gpvm these are shared interactive nodes: two or three workers is
neighbourly, six is not, and a long multi-core run belongs on the grid.

`OVERRIDES` is a macro fragment from `configs/`, spliced in just before
`/run/initialize` so it wins over `macro_slim.in`. The five form a subtraction
ladder -- see `configs/README.md`.

## Intensity scan

    ./run_intensity_scan.sh <POT_PER_POINT> [MAXPAR] [OUTDIR]

Buckets per worker are chosen so every point simulates the same number of
protons, which equalises both precision and runtime.

## Grid

    ./submit_production_v3.sh <NUM_JOBS> <BUCKETS_PER_JOB> <RUN_NAME> \
                              <START_JOB_ID> [USE_TIMESTAMP] [CONFIG] \
                              [PROTONS_PER_BUCKET]

    # the five-config ladder, 40 jobs x 4000 buckets each
    for c in nh3 nd3 empty_cell_lhe no_cell empty_cell; do
        ./submit_production_v3.sh 40 4000 lumi_$c 0 no $c 9830
    done

`USE_TIMESTAMP=no` keeps the run in a directory named exactly `RUN_NAME`;
`yes` appends a timestamp. `CONFIG` and `PROTONS_PER_BUCKET` pass straight
through to the worker.

The script builds its own tarball inline -- the tarball holds `Hadr01/` and
nothing else -- and hands `run_grid_job.sh` to jobsub as `file://`. Jobs go out
under group `spinquest` with `--memory=2000MB --disk=10GB
--expected-lifetime=8h`.

**Sizing against that 8 h cap.** 4000 buckets gives a budget of 7.2 s per
bucket, against 2.30 s measured on a Mac, so a job only fails if the worker is
more than 3.1x slower. At 2.5x slower it finishes in 6.4 h. If jobs come back
held, check the reason before releasing: a lifetime overrun will simply hit the
same wall again, and wants resubmitting at 2500 buckets instead.

    jobsub_q -G spinquest --user vansari            # running
    jobsub_q -G spinquest --user vansari --hold     # and why they are held
    jobsub_release -G spinquest --user vansari

Output lands in

    /pnfs/e1039/scratch/users/vansari/g4lumitar/runs/<RUN_ID>/output/lumi_job_<id>.root

## Merging

Plain `hadd`; there is no merge script, and the old ones merged a file format
production no longer writes.

    mkdir -p ~/ana && cd ~/ana
    RUNS=/pnfs/e1039/scratch/users/vansari/g4lumitar/runs
    for c in nh3 nd3 empty_cell_lhe no_cell empty_cell; do
        mkdir -p lumi_$c && hadd -f lumi_$c/lumi.root $RUNS/lumi_$c/output/lumi_job_*.root
    done

Then copy the merged files down into `sim_root/` on the Mac. They are a few MB
each, so `scp` is fine.

## Analysis

Macros live in `sim_ana/`, are run **from the repository root**, read from
`sim_root/` and write plots to `sim_plots/`. See the analysis section of
`CLAUDE.md`.

    root -l -b -q 'sim_ana/AnaRunList.C("sim_root/lumi_*", 40)'   # do this first
    root -l -b -q 'sim_ana/AnaLadder.C'
    root -l -b -q 'sim_ana/AnaIntensity.C("sim_root/lumi_nh3_p*", 0.10)'
    root -l -b -q 'sim_ana/AnaRatioVsThreshold.C'

`AnaRunList` reports what each run actually delivered: jobs present, buckets,
and POT summed from `n_proton`. Held jobs are simply absent from a merge and
nothing in the file says how many were submitted, so this is the only place a
short run shows up. Every macro normalises by the POT it reads from the file,
so a short run gives correct rates with larger errors -- never a wrong rate.

## Rebuilding on the gpvm

    cd ~/geant4-lumi && git pull origin <branch>
    cd Hadr01/build && cmake .. && make

`cmake` as well as `make`, because CMake copies the macros from `Hadr01/` into
`build/` -- a `make` alone leaves a stale `macro_slim.in` behind.
