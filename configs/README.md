# Target configurations

Each file is a set of macro overrides spliced in just before `/run/initialize`,
so it wins over whatever `macro_slim.in` set.  Pass one as the 4th argument:

    ./run_local_parallel.sh 8 15000 nd3_20261027 configs/nd3.mac

`nh3` has no file: it is the `macro_slim.in` default, and the config name is
accepted so the five-config loops read uniformly.

They form a subtraction ladder.  Each step removes one thing, so the
difference between consecutive runs is that thing's contribution to the
counter rate:

    nh3              14 g NH3 beads + 2.46 g LHe in the voids, KelF cup,
                     bath, hall -- Run_Class 1
    nd3              14 g ND3 beads + 2.83 g LHe -- same bead MASS, denser
                     beads, so less bead volume and more helium around them
                     -- Run_Class 4
    empty_cell_lhe   beads out, cup and its KelF wall still on the beam, cell
                     full of helium, bath still there -- Run_Class 2
    no_cell          cup moved off the beam, so the whole nose is helium:
                     wall, flange, contents, spare cups and bath
                     -- Run_Class 3
    empty_cell       nothing in the target region at all, KelF wall included.
                     No measured counterpart -- this is the ladder's floor

They were renamed on 2026-11-05: `vacuum` -> `empty_cell`,
`all_lhe` -> `no_cell`, `lhe` -> `empty_cell_lhe`.  `run_grid_job.sh` still
accepts every old name, and the analysis macros fall back to them, so runs
made before the rename still read.

With all five the ladder separates things it could not before:

    nh3            - empty_cell_lhe = the cup filling, net of its helium
    empty_cell_lhe - no_cell        = the KelF cup wall and flange
    no_cell        - empty_cell     = all the liquid helium
    empty_cell                      = steel, aluminium, magnet, hall

The aluminium cup lid and foil are in every config, because `fLidMaterial`
and `fFoilMaterial` have no macro command, so they sit in the floor.


