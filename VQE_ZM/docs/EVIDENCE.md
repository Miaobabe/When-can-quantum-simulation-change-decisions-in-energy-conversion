# Evidence for each manuscript result

The control values in the paper were checked against two calculations. The main run builds the Hamiltonians from the deposited structures and restores the original optimized state parameters. The second run starts from the prescribed random seed and repeats the four classical fits before processing the same hardware observations. Checkpoint and refit routes returned identical numerical comparison tables in the tested environments.

## Reproduction at a glance

| Manuscript location | Starting record | What can be checked |
|---|---|---|
| Page 13, Eq. (4) | Two original VESTA structures and phenomenological parameters | Ligand choice, hopping coefficients, exact energies at the reference and displaced coordinates, and the effect of changing the displacement |
| Pages 13–14, classical preparation | Model settings, seed 19 and four optimizer checkpoints | A fresh optimization of 168 parameters per geometry, overlap with the exact ground state, basis orthogonality and projected matrices |
| Pages 13–15, Example 1 feedback | Stored scores, round winners and SHA-256 values of missing files | Selection from 95 candidates, 15 winners and early four-geometry contrasts. Per-shot training scores cannot be reconstructed |
| Eq. (5), Table 3 and Figure 4B | Three sets of 16-bin histograms with native gate instructions, calibration histograms and matrix elements | All four measured energy means, differences, the mean across sessions, the Student interval and separate replays of the nominal angles and the stored gates |
| Example 1 per-run limits | Original reported percentiles and observed counts | Original percentiles used in the figure. Independent resampling tests agreement because the original random seed is unavailable |
| Eq. (6), Table 3 and Figure 4C | Two-orbital coefficients and all 436 hardware histograms | Fourier updates, final training angles, raw and calibrated estimates, shot standard error and three 95% intervals |
| Page 15, simulation controls | Noise-free grid, local counts and cloud-simulator counts | Three sweeps per geometry in each mode, followed by noiseless evaluation of the selected angles |
| Figures 4 and 5 | Full-precision estimates | New plotting code generates Figure 4 and isolates the four VQE energy scales and physical-qubit count in Figure 5 |
| Supplementary Methods S1–S3 | Run logs and device extracts | Job-level checks for the three runs, empirical assignment rates, raw counts outside the encoded sector and dated device characteristics |

### How to interpret the checks

The comparison code contains the printed table entries as targets. It computes each energy from the inputs before comparing the result with a half-unit tolerance in the final displayed decimal. The model code checks saved reference energies and matrices after construction. The summary also checks agreement of the two independent calculations of the four hopping coefficients. Deriving the printed values from the stored records establishes numerical reproducibility. It does not measure hardware drift or validate the underlying material model.

**Example 1.** The three sessions gave 60.753149, 60.781852 and 60.764662 meV. Their mean is 60.766554 meV with a 95% Student interval of [60.730671, 60.802437] meV. The 0.381375 meV distance to the full-model solution is 10.63 times the interval half-width. The sessions share a calibration tag. The interval measures repeatability within this period and excludes any common systematic error. With 5,000 independent multinomial draws per run, the maximum difference from an archived shot-bootstrap endpoint was 0.002786 meV or less.

The two phase probes for stretched SrO encode a different preparation from the population and other pair settings in 24 of 204 endpoint jobs. The nominal and stored-circuit calculations differ by 0.104085 meV in the absence of noise. No such offset was added to measured energies. The instruction-level evidence is available in [the discrepancy list](../results/example1/qcis_discrepancies.csv). The earlier four-geometry sensitivity tests, folded circuits and held-out settings have no weight in the Table 3 mean.

**Example 2.** The raw contrast is 45.210729 meV with standard error 63.794072 meV. The pre-run and post-run calibrations yield 75.927393 and 66.530902 meV. Their 95% bootstrap intervals are [−62.398, 202.622] and [−80.417, 193.319] meV. All three estimates use the same 48,000 final shots. The raw interval uses the normal approximation. The calibrated bootstrap uses 500 draws with seed 20261121 and reproduces all 68 archived endpoints to within 0.00001 meV. These intervals condition on the selected angles. They exclude variability across new training runs.

The projection to 1.128 million final shots assumes fixed single-shot variance. It estimates the shots needed to reduce the raw standard error to 13.16 meV. A larger shot count alone cannot eliminate systematic errors.

## Limits of the experimental record

- Eight earlier Example 1 counts files are referenced only by their digests. [The inventory](../results/training/training_provenance.csv) identifies each of the six feedback sessions and two earlier endpoints. The scores and archive records remain intact. No simulated measurement replaces a missing record.
- The 66-qubit device snapshots dated November 25 and 26 are historical. The actual runs have their own calibration counts. Simultaneous gate fidelities and coherence times at acquisition are unavailable. Raw outcome fractions outside the four encoded labels include assignment errors.
- Example 2 lacks the production platform identifiers, exact acquisition timestamp, calibration-cycle label and native payloads. The local circuit identifiers map to reconstructed QCIS settings. The reconstructed code serves as a reproducibility aid. The export cannot establish the pulses actually delivered.
- The timing fields in the original classical runs do not identify net QPU time or total end-to-end preparation time. For the four geometries the stored VQE fitting calls total 167.319 s when summed individually. The earlier compressed-model build took 0.780 s in aggregate, or 1.334 s including reference solves. These are separate measurements.
- The statistical evidence concerns the two electronic models. The calculations contain no periodic saddle-point optimization or experimental demonstration of electrode-area savings.

## File provenance

The three final acquisition plans, count records, checksums and intermediate result files are preserved byte for byte from the r34 hardware archive. The associated independent control and the ten score and statistics files are kept under their experimental identifiers. The second example retains the original measurement objects, with a reduced manifest of the selected code and data. The classical input files include additional original structures and optimizer logs recovered from the electronic-structure project. [The input inventory](inputs.csv) identifies unmodified source records, selected extracts and numerical reference material by file and digest.

The archive retains platform job identifiers for the first example. They identify the research records. No credentials or platform submission tools are required. The device extracts restrict the historical configuration to the four selected sites and three coupling edges. The source files and attribution for the public geometry data are documented in [model](../model/README.md#model-and-data-provenance). The [methods supplement](Supplementary_Methods.pdf) and its [LaTeX source](Supplementary_Methods.tex) describe the procedures in the manuscript.

## Tested environment

The analysis used CPython 3.12.16, NumPy 2.5.0, SciPy 1.17.1, Matplotlib 3.10.8 and threadpoolctl 3.6.0 on Linux. The separate fresh fit used NumPy 2.3.5 and SciPy 1.17.0. All four classical runs reached the iteration cap. The [refit comparison](refit_comparison.json) reports the number of angle and trace entries and their maximum differences. A changed numerical environment can alter both the optimizer trajectory and the multinomial random stream. See the [alternative environment check](../model/checkpoints/alternate_environment_check.csv).
