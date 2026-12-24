# 1CAG paired reloading benchmark

**Model Rankings Reverse across Prediction Targets in Collagen-Like Triple-Helix Reloading**  
Guanyu Wu and Xun Wang · Shenyang Jianzhu University

[Download the study archive from Zenodo](https://doi.org/10.5281/zenodo.25591580) · [Reproduction guide](Reviewer_Reproducibility_Guide.md) · [Starting structure, PDB 1CAG](https://doi.org/10.2210/pdb1CAG/pdb)

Use **`JCIM_1CAG_Data_and_Software.zip`** from the [dataset record, DOI 10.5281/zenodo.25591580](https://doi.org/10.5281/zenodo.25591580) or the identical Supporting Information ZIP. This single archive combines the programs and force-mapping data from [commit 290c06b](https://github.com/Bridge0301-5/1cag-reloading-benchmark/tree/290c06bb8ecf321075a64f323c73e9651f08da8e) with reloading inputs, restart files and selected coordinates for all ten branches.

## Reproduce Table 2

Extract the ZIP into an empty directory. Open a terminal in the extracted directory containing `reproduce_manuscript_results.py` and use the `requirements.txt` supplied there. Python 3.12 is recommended.

```sh
python -m pip install -r requirements.txt
python check_files.py
python reproduce_manuscript_results.py scores
python aa_representatives/verify.py --solvent aa_solvent
```

Open `scores/computed/table2_complete.csv`. The score checks run offline after dependency installation. They use archived trajectories and require no new molecular dynamics simulations.

## What changes when the prediction target changes?

The same distances are scored in two ways over 1–10 ps. One score measures the change in each branch. The other measures the difference between changes after two loading histories. An error common to both branches cancels in the second score.

| Predictor | Branchwise RMSE (nm) | History-contrast RMSE (nm) |
| --- | ---: | ---: |
| Hold each starting shape fixed | 0.02765 | 0.04227 |
| P0, mean of ten streams | 0.02846 | 0.03547 |
| Coupled rod | 0.03722 | 0.03211 |

The pooled ordering of P0 and the coupled rod reverses across targets in all ten streams. For the mean prediction, two of the five pairs show the reversal individually. The five all-atom pairs remain fixed throughout the stream analysis.

## Archive scope and reuse

The ZIP contains ten all-atom geometry series over 0–75 ps, 110 protein frames over 0–10 ps and 20 representative structures with solvent and ions. The [same Zenodo record](https://doi.org/10.5281/zenodo.25591580) provides five separate pair ZIPs containing full-system coordinates with solvent and ions every 1 ps across all five stages, from 0 to 205 ps. See `README_Trajectories.md` for the stage boundaries and the Pair 3 restart. Download `SHA256SUMS.txt` to verify the files. To run new all-atom simulations, follow `THIRD_PARTY.md` in the archive to rebuild the CMAP grids from CHARMM36m.

`LICENSE-CODE.txt` in the ZIP applies the MIT License only to the authors’ original Python code in that archive. Data, simulation inputs, weights, coordinates, figures and third-party materials fall outside this grant.

**SHA-256 of the compact SI ZIP**

```text
fddfc6a0246270b50c5a0a86572bbefeb52eee8e7dd33ea612029872fa57f485  JCIM_1CAG_Data_and_Software.zip
```

## Earlier GitHub distribution

The [earlier program ZIP](1CAG_Reloading_Reproducibility_Programs.zip) and [force-mapping ZIP](1CAG_Atomic_Force_Projection.zip) remain here for reproducibility. Together they provide the earlier analysis package. The additional all-atom restart files and selected coordinates are in the Zenodo ZIP. Keep the distributions in separate directories. The repository-level `scores/recompute.py` covers an earlier subset of Table 2. See the [guide](Reviewer_Reproducibility_Guide.md) for the full calculation and legacy checksums.
