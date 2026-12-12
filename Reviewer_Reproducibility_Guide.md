# 1CAG paired reloading benchmark | Reproduction guide

Download [the main ZIP](1CAG_Reloading_Reproducibility_Programs.zip) and extract it into a fresh directory. All paths below refer to that directory. [The optional force ZIP](1CAG_Atomic_Force_Projection.zip) is only needed to verify atom-to-node force mapping.

Start with Table 2 (`scores/expected/table2_complete.csv`). Its three RMSE columns distinguish branchwise central-edge deformation, the central-edge contrast between loading histories and the end-distance contrast. The last three columns give matched-stream bootstrap standard errors for the two mean predictions. All six columns use nm. The commands below regenerate the table and check both sets of runs.

```sh
python -m pip install -r requirements.txt
python check_files.py
python reproduce_manuscript_results.py scores
```

Run from the extracted archive root. Python 3.12 and NumPy 2.3.5 were used for score verification. The rod fit also needs SciPy. An environment with NumPy alone is sufficient for the scores. For graphics, see the plotting guide (`figures/README.md`). After dependencies are installed, all checks run offline. The file check covers this program archive. The separate force-mapping download includes its own checksums.

The regenerated full table (`scores/expected/table2_complete.csv`) is written to `scores/computed/table2_complete.csv`. The `scores/` directory also retains the six-row subset plotted in Figure 3, with the original F0 predictions. Figure 4 (`sensitivity/sensitivity.pdf`) compares those predictions with the ten-stream means and the initial-gap controls. The figure uses pm (1 pm = 0.001 nm). Blanks indicate either an unavailable P19 score, an observable outside the definition of a contrast-only predictor, or a row without a stream standard error.

## Find the calculation behind a result

| Manuscript result | Run from the package root | What is compared |
| --- | --- | --- |
| Table 2, common-mode fraction and learning curves | `python reproduce_manuscript_results.py scores` | Compares ten original files, all sensitivity CSVs and the full table. Independently checks 176 RMSEs from absolute distances. |
| Figure 4, matched streams and initial gap | `python sensitivity/score.py` followed by `python sensitivity/verify_scores.py --results sensitivity/computed` | Two fixed models, five preparations, two histories and ten streams. Seeds, bootstrap and derivations (`sensitivity/README.md`). |
| Fixed model, any of 200 runs | `python sensitivity/replay/replay_one.py --stream R9 --pair 5 --branch load --model Tiny56` | Checks 44 distances over 10 ps. Replay instructions (`sensitivity/replay/README.md`). |
| Five-station rod calibration and forward prediction | `python reproduce_manuscript_results.py rod-models` | Three rod models, five held-out preparations, 15 selected fits, and 48 rows of three RMSEs in the two scoring windows. |
| Which holding configurations defined rest lengths and descriptor normalization? | `python reproduce_manuscript_results.py preprocessing` | Fixed parameters and five held-out training sets reconstructed from coordinates. |
| Force labels on the 79 free nodes (optional second ZIP) | `python force_mapping/verify_atom_to_node_force_mapping.py` | Applies the residue force mapping to archived physical atomic forces on 750 configurations. Checks every one of the 177,750 force components. Extract `1CAG_Atomic_Force_Projection.zip` here first. See `force_mapping/README.md` for inputs and units. |
| Held-out force MSE | `python reproduce_manuscript_results.py static-forces` | Recalculates 60 static score entries from mapped forces and deposited weights. No optimizer or forward integration is used. |
| Fitted P19 and Tiny56 parameters | `python reproduce_manuscript_results.py training` | Refits 40 grouped and four fixed weight vectors from coordinates and force labels. Includes the coefficient-cap rejection. Single-fit commands (`calibration/README.md`). |
| A complete 10 ps trajectory | `python forward/replay_reloading_trajectory.py --case fixed_F0_fixed_p1_P0_hold` | Integrates from the branch's own initial coordinates and random seed. Coordinates after the start are used only to check the output. |
| The P19 stopping event | `python forward/replay_reloading_trajectory.py --case fixed_F0_fixed_p1_P19_hold` | Fixed P19, Pair 1, held history. The original structural gate stops the replay at 6.049 ps. |
| Initial steps and selected full CG trajectories | `python reproduce_manuscript_results.py trajectory-starts` or `trajectory-examples` | First 0.01 ps for 106 original cases, or four cases through their respective endpoints. Full catalog and optional complete replay (`forward/README.md`). |
| Figure 5, same-configuration force on central AB | `python same_configuration_forces/recompute_central_AB_generalized_forces.py` | Signed generalized force on 60 archived AA configurations, including both histories of Pair 3. Coordinate and atomic-force inputs (`same_configuration_forces/README.md`). |
| Figure 5, two-link stiffness fits and Figure 7, hydration and NMR | `python reproduce_manuscript_results.py local-diagnostics` | Two-link refits and held force comparisons in pN. Crystal distances, frame-level hydration counts and chain-specific scalar couplings. Force diagnostics (`local_force_diagnostics/README.md`) · Experimental comparison (`experimental_validation/README.md`). |
| Graphics | `python reproduce_manuscript_results.py figures` | Redraws Figures 1–7 and the TOC. The figure guide (`figures/README.md`) maps original data names to the current figure numbers. |

## What has been checked

The 44 force-model fits reproduced the archived coefficients on the validation system. The grouped fits include the rejected model, which contributed no trajectory. The 15 selected rod fits and all 144 reported rod RMSE values passed their checks. The 150 fixed-model normalization frames and 225 fixed-model P0 intrachain reference-length frames were independently recovered. Each of the five grouped conditions used 300 holding frames from the four training preparations for both statistics.

The original trajectory check replayed the first ten integration steps for all 106 cases in `forward/`. Four cases were also integrated to their recorded endpoints. Three reached 10 ps and the fourth triggered the P19 review. The largest absolute coordinate difference at the checked times was zero on the validation system. The separate replay in `sensitivity/` checks end distance and three central edges. For R1, Pair 1, held history, P0 and R9, Pair 5, loaded history, Tiny56, the replay matched the 44 reference values per case exactly.

The 60 same-configuration force projections and ten branch means matched their references. The hydration, crystal and NMR tables matched the original files byte for byte. For the ten-stream analysis, the independent check of 176 RMSEs gave a maximum absolute deviation below 2 × 10⁻¹⁵ nm on the validation system. The 36 trajectories shared between the original and expanded comparisons were matched by seed, case and trajectory hash.

## Sample coverage and distribution

The five preparations share an initial structure and have one AA trajectory per loading history. Both histories undergo reloading. Displacements use each branch’s own starting geometry. For fixed P0 and Tiny56, `sensitivity/data/provenance.csv` covers 200 trajectories. These include the 36 runs also documented in `forward/` (F0 for all pairs, R1/R2 for Pairs 3 and 5) and 164 additional runs. The 36 shared cases count once. The training-budget comparison uses only F0.

In Figure 3, both fixed CG models give larger end-distance contrast RMSEs than hold start under F0. Figure 4 shows the change after averaging. P0 and Tiny56 give 0.04514 and 0.04565 nm, respectively, below 0.04710 nm for hold start. The diagonal rod gives 0.03031 nm. The central-edge rank reversal between P0 and the coupled rod persists. The shared fraction of the squared Tiny56 correction is 94.29% for F0 and 94.28% for the mean prediction. All stream uncertainty estimates condition on the same AA reference paths.

This download contains derived observables and simulation inputs for the reduced models. The LAMMPS binary restarts, raw explicit-solvent trajectories and external force-field files are outside this download. The ten-stream analysis uses the existing reference paths.
