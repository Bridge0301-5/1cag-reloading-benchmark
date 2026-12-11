# Reviewer guide to the 1CAG paired reloading benchmark

Download the [reviewer programs](1CAG_Reloading_Reproducibility_Programs.zip) and, for atom-to-node checks, the [atomic-force supplement](1CAG_Atomic_Force_Projection.zip). Paths below refer to files inside the extracted archives.

Start with Table 2. It gives separate errors for deformation along each branch and for the difference between loading histories. The first command below recalculates the table from archived time series. The trajectory and training examples then let you test how the predictions were generated.

```sh
python -m pip install -r requirements.txt
python reproduce_manuscript_results.py scores
```

Run commands from the extracted package root. Use Python 3.12 for the numerical checks. NumPy is required throughout. The rod model also uses SciPy. For figures, see the separate plotting environment (`figures/README.md`). `python check_files.py` verifies the distributed file checksums before a run. Each program reads paths relative to the archive. No GitHub account, private author directory or online simulation service is needed once the files have been downloaded.

## Find the calculation behind a result

| Manuscript result | Run from the package root | What is compared |
| --- | --- | --- |
| Table 2, branch errors, loading-history contrasts, common-mode fraction and learning curves | `python reproduce_manuscript_results.py scores` | Ten output tables/files against the archived results. Length errors use nm. |
| Five-station rod calibration and forward prediction | `python reproduce_manuscript_results.py rod-models` | Three rod models, five held-out preparations, 15 selected fits, and 48 rows of three RMSEs in the two scoring windows. |
| Which holding configurations defined rest lengths and descriptor normalization? | `python reproduce_manuscript_results.py preprocessing` | Fixed parameters and five held-out training sets reconstructed from coordinates. |
| Force labels on the 79 free nodes | `python force_mapping/verify_atom_to_node_force_mapping.py` | Applies the residue force mapping to archived physical atomic forces on 750 configurations. Checks every one of the 177,750 force components. Inputs and units (`force_mapping/README.md`). |
| Held-out force MSE | `python reproduce_manuscript_results.py static-forces` | Recalculates 60 static score entries from mapped forces and deposited weights. No optimizer or forward integration is used. |
| Fitted P19 and Tiny56 parameters | `python reproduce_manuscript_results.py training` | Refits 40 grouped and four fixed weight vectors from coordinates and force labels. Includes the coefficient-cap rejection. Single-fit commands (`calibration/README.md`). |
| A complete 10 ps trajectory | `python forward/replay_reloading_trajectory.py --case fixed_F0_fixed_p1_P0_hold` | Integrates from the branch's own initial coordinates and random seed. Coordinates after the start are used only to check the output. |
| The P19 stopping event | `python forward/replay_reloading_trajectory.py --case fixed_F0_fixed_p1_P19_hold` | Fixed P19, Pair 1, held history. The original structural gate stops the replay at 6.049 ps. |
| Initial steps and selected full CG trajectories | `python reproduce_manuscript_results.py trajectory-starts` or `trajectory-examples` | First 0.01 ps for 106 stored cases, or four cases through their respective endpoints. Full catalog and optional complete replay (`forward/README.md`). |
| Figure 4, same-configuration force on central AB | `python same_configuration_forces/recompute_central_AB_generalized_forces.py` | Signed generalized force on 60 archived AA configurations, including both histories of Pair 3. Coordinate and atomic-force inputs (`same_configuration_forces/README.md`). |
| Figure 4, two-link stiffness fits; Figure 6, hydration and NMR | `python reproduce_manuscript_results.py local-diagnostics` | Two-link refits and held force comparisons in pN. Crystal distances, frame-level hydration counts and chain-specific scalar couplings. Force diagnostics (`local_force_diagnostics/README.md`) · Experimental comparison (`experimental_validation/README.md`). |
| Graphics | `python reproduce_manuscript_results.py figures` | Redraws all six manuscript figures and the TOC from archived inputs. The figure guide (`figures/README.md`) gives the two original rendering environments for exact visual matching. |

## What has been checked

The 44 force-model fits reproduced the archived coefficients on the validation system. The grouped fits include the rejected model, which contributed no trajectory. The 15 selected rod fits and all 144 reported rod RMSE values passed their checks. The 150 fixed-model normalization frames and 225 fixed-model P0 intrachain reference-length frames were independently recovered. Each of the five grouped conditions used 300 holding frames from the four training preparations for both statistics.

The trajectory check replayed the first ten integration steps for all 106 archived cases. Four cases were also integrated to their recorded endpoints. Three reached 10 ps and the fourth triggered the P19 review. The largest absolute coordinate difference at the checked times was zero on the validation system. The other 102 cases were not replayed to completion in preparing this archive. Expected differences from an alternative build or math library are addressed by the numerical tolerances in the programs.

The 60 same-configuration force projections and ten branch means matched their references. The hydration, crystal and NMR tables matched the original files byte for byte. Six figures and the TOC matched the archived artwork pixel for pixel at 300 dpi with the original rendering environments.

## Sample coverage and distribution

The five preparations share an initial structure. Each has two reloading histories, both pulled during the scored interval. Displacements are relative to each history's own initial geometry. Fixed P0 and Tiny56 have F0 for all five preparations and R1/R2 for Pairs 3 and 5. The grouped training-budget comparison uses F0 only. The fixed-weight common-mode fraction and the grouped training-budget results describe distinct comparisons.

The submission ZIP includes the AA restart and Colvars state for each reloading branch, the LAMMPS inputs and the ten AA geometry series in `aa_reload/`. The smaller repository download omits those restart and force-field assets. Download and extract the separate atomic force projection ZIP beside `models/` to enable the force-mapping check in that version. Full explicit-solvent production trajectories are outside both distributions. No new all-atom trajectories were run for these checks.
