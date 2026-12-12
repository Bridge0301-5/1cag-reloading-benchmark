# 1CAG paired reloading benchmark

This repository compares deformable cross-section rods and three-chain coarse-grained models on five pairs of all-atom reloading paths. It scores changes within each branch and differences between loading histories over 1–10 ps.

## Reproduce the complete Table 2

Download the [programs and benchmark data](1CAG_Reloading_Reproducibility_Programs.zip) and extract them into a **new directory**. Run the following commands from the directory containing `reproduce_manuscript_results.py`. See the [reproduction guide](Reviewer_Reproducibility_Guide.md) for the other checks.

```sh
python -m pip install -r requirements.txt
python check_files.py
python reproduce_manuscript_results.py scores
```

Open `scores/computed/table2_complete.csv` for the ten rows of Table 2 and the six bootstrap standard errors. The calculation uses archived data and requires no new molecular dynamics. The standalone `scores/recompute.py` from the earlier distribution covers the original subset. Use the extracted program archive for all current results.

## What the updated comparison covers

- **Table 2 and Figure 4.** Ten streams matched across P0 and Tiny56 give 200 trajectories over five preparations and two histories. The programs average deformations before scoring and resample entire stream indices 20,000 times. The reference paths remain fixed.
- **Initial gap.** Instantaneous reset accounts for 90.89% of the central-edge contrast RMSE reduction from holding the initial shapes fixed to using the coupled rod. The rod improves on reset by 2.80% in pooled RMSE.
- **Learning curves.** The 16- and 48-frame retraining comparisons use F0 alone. The ten-stream fixed-model analysis is separate.
- **Optional check.** To verify the map from protein atom forces to free-node labels, download [the force data](1CAG_Atomic_Force_Projection.zip) and place its `force_mapping/` directory alongside `models/` in the extracted program folder.

The main download includes scripts and data to draw all seven manuscript figures and the table of contents. It omits full explicit-solvent trajectories and LAMMPS restart files.

## SHA-256

```text
2590bae88dfb6b4b716bb54fbd79d6dabe0e98ecabb8250db714cfd232a0b2ec  1CAG_Reloading_Reproducibility_Programs.zip
23fed34a6da673344553719f2c57e7f1b5cb1079713f72dbec386e725b241b1c  1CAG_Atomic_Force_Projection.zip
```
