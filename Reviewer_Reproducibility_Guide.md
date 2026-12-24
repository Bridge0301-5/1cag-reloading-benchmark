# Reproducing the 1CAG paired reloading benchmark

**Model Rankings Reverse across Prediction Targets in Collagen-Like Triple-Helix Reloading**  
Guanyu Wu and Xun Wang

## 1. Choose the archive

Use [Zenodo · 10.5281/zenodo.25591580](https://doi.org/10.5281/zenodo.25591580) to obtain `JCIM_1CAG_Data_and_Software.zip` (78,620,330 bytes). The Supporting Information ZIP has the same SHA-256 digest, `fddfc6a0246270b50c5a0a86572bbefeb52eee8e7dd33ea612029872fa57f485`. Either copy suffices for the benchmark checks below. Keep any earlier GitHub downloads in a separate folder.

Extract into an empty directory, then run the commands below from the folder containing `check_files.py`. Use the requirements file in that folder. We verified the score calculation with Python 3.12 and NumPy 2.3.5. The rod fit also requires SciPy. Plotting dependencies are documented in `figures/README.md`.

```sh
python -m pip install -r requirements.txt
python check_files.py
python reproduce_manuscript_results.py scores
python aa_representatives/verify.py --solvent aa_solvent
```

## 2. Check the outputs

| Check | Expected result |
| --- | --- |
| File integrity | 371 packaged files verified against the checksum list. |
| Full Table 2 | Ten rows in `scores/computed/table2_complete.csv`. The last three columns contain bootstrap standard errors where defined. All distances are in nm. |
| Figure 4 | 200 fixed-model trajectories and 20,000 matched-stream bootstrap draws. The 36 previously reported trajectories are counted once. |
| Representative structures | 110 protein frames and 20 water/ion joins. Each reconstructed system has 33,945 atoms. |
| Figure 5b | Six frames per branch at 5–10 ps. See `same_configuration_forces/archived_branch_mean_forces.csv` for all ten branch means. |
| Figure 7 | The experimental comparison concerns the initial holding ensemble. All-atom simulations provide the paired reloading references. |

The two stochastic models share noise within each branch. Each prediction is averaged across the ten streams before its error is calculated. The bootstrap quantifies Monte Carlo uncertainty conditional on five fixed all-atom pairs. The separate 16- and 48-frame retraining experiments use F0 alone.

## Find the calculation behind a result

| Manuscript result | Run from the package root | What is compared |
| --- | --- | --- |
| Table 2, common-mode fraction and learning curves | `python reproduce_manuscript_results.py scores` | Compares ten original files, all sensitivity CSVs and the full table. Independently checks 176 RMSEs from absolute distances. |
| Figure 4, matched streams and initial gap | `python sensitivity/score.py` followed by `python sensitivity/verify_scores.py --results sensitivity/computed` | Two fixed models, five preparations, two histories and ten streams. Seeds, bootstrap and derivations (`sensitivity/README.md`). |
| Fixed model, any of 200 runs | `python sensitivity/replay/replay_one.py --stream R9 --pair 5 --branch load --model Tiny56` | Checks 44 distances over 10 ps. Replay instructions (`sensitivity/replay/README.md`). |
| Five-station rod calibration and forward prediction | `python reproduce_manuscript_results.py rod-models` | Three rod models, five held-out preparations, 15 selected fits, and 48 rows of three RMSEs in the two scoring windows. |
| Which holding configurations defined rest lengths and descriptor normalization? | `python reproduce_manuscript_results.py preprocessing` | Fixed parameters and five held-out training sets reconstructed from coordinates. |
| Force labels on the 79 free nodes | `python force_mapping/verify_atom_to_node_force_mapping.py` | Applies the residue force mapping to archived physical atomic forces on 750 configurations. Checks every one of the 177,750 force components. See `force_mapping/README.md` for inputs and units. |
| Held-out force MSE | `python reproduce_manuscript_results.py static-forces` | Recalculates 60 static score entries from mapped forces and deposited weights. No optimizer or forward integration is used. |
| Fitted P19 and Tiny56 parameters | `python reproduce_manuscript_results.py training` | Refits 40 grouped and four fixed weight vectors from coordinates and force labels. Includes the coefficient-cap rejection. Single-fit commands (`calibration/README.md`). |
| A complete 10 ps trajectory | `python forward/replay_reloading_trajectory.py --case fixed_F0_fixed_p1_P0_hold` | Integrates from the branch's own initial coordinates and random seed. Coordinates after the start are used only to check the output. |
| The P19 stopping event | `python forward/replay_reloading_trajectory.py --case fixed_F0_fixed_p1_P19_hold` | Fixed P19, Pair 1, held history. The original structural gate stops the replay at 6.049 ps. |
| Initial steps and selected full CG trajectories | `python reproduce_manuscript_results.py trajectory-starts` or `python reproduce_manuscript_results.py trajectory-examples` | First 0.01 ps for 106 original cases, or four cases through their respective endpoints. Full catalog and optional complete replay (`forward/README.md`). |
| Figure 5, same-configuration force on central AB | `python same_configuration_forces/recompute_central_AB_generalized_forces.py` | Signed generalized force on 60 archived AA configurations, including both histories of Pair 3. Coordinate and atomic-force inputs (`same_configuration_forces/README.md`). |
| Figure 5, two-link stiffness fits and Figure 7, hydration and NMR | `python reproduce_manuscript_results.py local-diagnostics` | Two-link refits and held force comparisons in pN. Crystal distances, frame-level hydration counts and chain-specific scalar couplings. Force diagnostics (`local_force_diagnostics/README.md`) · Experimental comparison (`experimental_validation/README.md`). |
| Graphics | `python reproduce_manuscript_results.py figures` | Redraws Figures 1–7 and the TOC. The figure guide (`figures/README.md`) maps original data names to the current figure numbers. |

## 3. Check the all-atom inputs

- `aa_reload/README.txt` describes the ten binary restarts, Colvars state files, LAMMPS inputs and 0–75 ps distance series. These CSV distances are in angstroms.
- `aa_representatives/README.md` explains how to reconstruct the observables using `protein.npz`. At 0 ps use `raw0_A` for the end distance and the production frame for the three central edges. Use the production frames for the remaining times. The PDB files are rounded for viewing.
- `aa_solvent/README.md` describes the water and ion coordinates supplied for two medoids per branch. The [Zenodo record](https://doi.org/10.5281/zenodo.25591580) also provides full-system dumps for every branch in `1CAG_pair1_full_system.zip` through `1CAG_pair5_full_system.zip`. See `README_Trajectories.md` for the time origin and restart conventions.
- For a new simulation, rebuild the CHARMM36m CMAP table using `THIRD_PARTY.md`. Numerical verification of the deposited scores does not require this step.
- The MIT License in `LICENSE-CODE.txt` covers the authors’ original Python code in the archive only. See `THIRD_PARTY.md` for sources and terms.

## Earlier GitHub distribution

[Commit 290c06b](https://github.com/Bridge0301-5/1cag-reloading-benchmark/tree/290c06bb8ecf321075a64f323c73e9651f08da8e) contains the [programs](1CAG_Reloading_Reproducibility_Programs.zip) and [force mapping](1CAG_Atomic_Force_Projection.zip) in separate files. For the earlier calculation, [read the guide from that commit](https://github.com/Bridge0301-5/1cag-reloading-benchmark/blob/290c06bb8ecf321075a64f323c73e9651f08da8e/Reviewer_Reproducibility_Guide.md). The repository-level model, score and seed folders belong to an earlier distribution. Use the Zenodo ZIP above to check the selected structures and restart inputs.

```text
2590bae88dfb6b4b716bb54fbd79d6dabe0e98ecabb8250db714cfd232a0b2ec  1CAG_Reloading_Reproducibility_Programs.zip
23fed34a6da673344553719f2c57e7f1b5cb1079713f72dbec386e725b241b1c  1CAG_Atomic_Force_Projection.zip
```


## Full-system time series

Read `Trajectory_sources.csv` to locate the original files. Filter `Trajectory_frames.csv` by branch and `use_for_unique_timeline = 1`, then sort by numeric step. Each branch has 206 times spanning 0–205 ps. Subtract 130 ps to obtain the reloading time in the paper. The index keeps the incoming file at 75, 125 and 130 ps. For `p3_load`, use the first reloading dump through step 732000 and the continuation starting at 736000. Both raw records at the restart remain available. See `SHA256SUMS.txt` for checksums of all nine other record files.
