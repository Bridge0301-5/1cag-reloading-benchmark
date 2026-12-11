# 1CAG paired reloading benchmark

Python scripts, archived model parameters and derived simulation data for comparing local deformation and loading-history resolution in a collagen-like triple helix. The five preparations share an initial crystal structure. Each preparation has two reloading histories. Both histories are stretched during reloading. Each displacement is measured from the corresponding branch's own reloading start.

## Reproduce the scores

The checks below were tested with Python 3.12 and NumPy 2.3.5. From the repository root run

```sh
python -m pip install -r requirements.txt
python scores/recompute.py
```

The script recalculates Table 2, the common-mode fraction and the grouped learning-curve scores. The outputs are written to `scores/computed/`. Archived comparison tables are in `scores/expected/`. Lengths and displacement RMSEs in the score tables are in nm.

## Reproduce the force check

```sh
python -m zipfile -e models/fold_parameters.zip models
python models/verify_static.py
```

The ZIP contains the five fold-specific directories with training selections, normalization statistics and weights. The script checks 60 held-out static force-MSE entries using the archived coordinates, force labels and model parameters. These checks require NumPy. To use the optional rod propagator also install SciPy.

## Contents and scope

- `scores/` holds the scoring code, AA and CG geometry series, structural review records, and the archived scores by preparation, branch and random stream.
- `models/` holds the P0 parameters, fitted rod parameters, P19 and Tiny56 weights, mapped force labels, and code for the numerical checks.
- `seeds/` lists the AA momentum seeds, executed CG random streams and network initializations. F0 covers all five preparations for fixed P0 and Tiny56. R1 and R2 cover preparations 3 and 5. The five-fold training-budget comparison uses F0 alone.

This repository contains the derived data and code for those checks. The full explicit-solvent trajectories, LAMMPS restarts, third-party force-field files and manuscript submission materials are outside its scope. No new training or dynamics is needed for the two checks above.
