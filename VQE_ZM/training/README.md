# Example 1 · Replaying the processor feedback

This component covers the two searches in the methods of r34. It replays the choice of angles **from recorded hardware scores**. It also evaluates the ideal two-state problem in Equation (5) at the nominal selected angles. The main package runner supplies the four projected matrices.

To run this component separately, pass the path to the generated or archived matrix file. Run the following command from the package root.

```bash
python -B training/run.py --models model/checkpoints/projected_from_vqe.json --out work/training
```

## What the records contain

The ten JSON files in `runs/` preserve the original bytes and relative names under the merged archive's `SOEC_4Q/runs/` directory. Geometry labels use `untreated` for the bare surface and `treated` for the SrO coating. IS denotes the reference geometry. TS designates the prescribed displacement of 0.360 angstrom in the file names. The calculation does not establish a transition state.

| Input directory | Sessions 1–3 | Session 4 |
|---|---|---|
| `mainline_closed_loop` | 76 scores for four geometries | Four pre-retraining energy estimates and paired statistics |
| `treated_ts_holdout_confirmation/retrain` | 19 scores for stretched SrO | Four early post-retraining energy estimates and paired statistics |

The exports include the SHA-256 digest of each original counts file. The underlying histograms and submitted gate instructions for these eight sessions were absent from the source package. The stored scores can be used to check the winner of every round. They cannot establish which gates were executed, reproduce the scores from individual shots or independently validate the early bootstrap intervals. These early evaluations are separate from the three final runs in Table 3, whose measured counts are replayed elsewhere in the package.

## Procedure

1. For each active geometry, start with all nine pairs from alpha in {0.20, 0.52, 0.84} and beta in {0.18, 0.46, 0.74} radians.
2. Select the minimum recorded hardware energy. For the second round, retain that pair and explore each coordinate separately at plus or minus 0.15 rad.
3. Repeat around the second winner with steps of 0.06 rad in alpha and 0.08 rad in beta. At the lower boundary reached in the search, clip alpha to zero. Check all candidate pairs against the archived grid, then compare the selected pair to the recorded choice.
4. Keep the first three geometries fixed during the second search. For stretched SrO, repeat the three-round procedure using the ordinary left-pair measurement for selection. The initial search used the two-phase measurement for that geometry. These measurement descriptions follow the experimental record.
5. For the nominal ideal check, set the first column of a 4 by 2 matrix to the first unit vector. The second column is (0, cos alpha, sin alpha cos beta, sin alpha sin beta). Project K onto these columns, take its lowest eigenvalue and subtract the lowest eigenvalue of the original 4 by 4 K. Hardware scores alone determine the selected angles. The model evaluation follows the selection.

## Expected checks

| Search | Stretched SrO angles (rad) | Excess above the four-state minimum (meV) | Nominal ideal contrast (meV) | Early session 4 contrast from archived estimates (meV) |
|---|---|---:|---:|---:|
| Initial | (0.84, 0.89) | 0.611118 | 60.580834 | 61.201629 |
| Retraining | (0.20, 0.54) | 0.039482 | 61.152470 | 60.734212 |

The contrast is the stretching cost of the bare film minus that of the coated film. The code uses unrounded energies in eV and multiplies by 1,000. The two checks above depend on nominal angles and archived early estimates. They do not alter any final hardware result.

## Files written

- `training_candidates.csv` lists all 95 candidates, hardware scores, nominal model energies and winner flags. Candidate indices start at 1 for each geometry and round.
- `training_rounds.csv` lists the 15 winners and the score gaps to the next candidates.
- `training_endpoints.csv` lists the eight archived session 4 estimates and their model comparisons.
- `training_provenance.csv` lists the original file references and the eight digest values for the missing counts files.
- `training_summary.json` contains round 3 angles for both searches, the contrasts and the stretched SrO energy checks.
