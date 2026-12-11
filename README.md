# 1CAG paired reloading benchmark

This repository accompanies the comparison of deformable cross-section rods, an 88-node physical baseline, and learned residual potentials for a collagen-like triple helix. All five preparations start from the same crystal structure. Holding and loading identify each branch's earlier history. Both branches are pulled during reloading.

## Download and run

1. Download [Reproducibility programs and benchmark inputs](1CAG_Reloading_Reproducibility_Programs.zip) and extract the ZIP into a new directory.
2. To check the mapping of atomic forces, also download [Atomic forces and node-label verification](1CAG_Atomic_Force_Projection.zip). Extract its `force_mapping/` directory beside `models/` from the first ZIP. The second ZIP is optional for all other checks.
3. Start with the [Reviewer guide](Reviewer_Reproducibility_Guide.md). From the extracted directory, run:

```sh
python -m pip install -r requirements.txt
python reproduce_manuscript_results.py scores
```

The programs also refit the three rod models, refit P19 and Tiny56, replay archived trajectories, and redraw Figures 1–6. Local generalized forces, hydration and backbone NMR coupling checks have their own inputs and scripts. Each directory documents its input, units, comparison window, and expected results. The original `models/`, `scores/`, and `seeds/` remain available in the repository.

The accompanying manuscript review archive is a single ZIP. It additionally includes the ten explicit-solvent reloading start states and the corresponding LAMMPS/Colvars inputs. The GitHub download omits those files. Neither distribution contains the full explicit-solvent production trajectories.
