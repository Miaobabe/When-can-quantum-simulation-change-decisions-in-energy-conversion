# When can quantum simulation change decisions in energy conversion?

**Data and code for two four-qubit experiments on cobalt–oxygen bond stretching**

[Supplementary Methods S1–S3](docs/Supplementary_Methods.pdf) · [Table 3](results/figures/table3.pdf) · [Figure 4](results/figures/figure4.pdf) · [VQE entries in Figure 5](results/figures/figure5_vqe.pdf) · [Data dictionary](docs/Data_Dictionary.md)

How much more energy does it take to stretch a cobalt–oxygen bond on a bare film than beneath an SrO overlayer? This deposit contains the experimental records, electronic models and offline analyses used for the two variational quantum eigensolver (VQE) examples in the accompanying manuscript. Both used Q58, Q64, Q59 and Q65 on the QuantumCTek processor `gd_qc1`.

The upper oxygen atom moves 0.360 Å along the surface normal. The reported contrast is the stretching cost on the bare surface minus that on the SrO-covered surface. Positive values imply a lower stretching cost beneath SrO within the specified model. The imposed displacement has no verified saddle-point assignment. Neither experiment establishes a reaction barrier, an area saving or a quantum advantage.

## Start here

Extract the entire ZIP and open a terminal in the folder containing this file. The integrity check uses only the Python standard library.

```sh
python -B reproduce.py --verify-only
```

The full analysis uses **CPython 3.12**. No cloud account, hardware connection or access token is required. After the dependencies are installed the analysis runs offline. Use an empty output folder for each run.

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py --out recomputed
```

**Linux and macOS**

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B reproduce.py --out recomputed
```

Compare `recomputed/checks.json` with [the reference summary](results/checks.json). The report checks the 59 numerical entries and six confidence limits in Table 3 at the printed precision. It also checks 45 quantities in the Methods and supplement. The [device checks](results/device_checks.csv) cover a further 134 entries. Failed numerical or integrity checks stop execution. The results folder contains a complete reference run.

To shorten the run, add `--quick` and choose another output folder. This option recomputes all point estimates and the Example 1 intervals, and reads the two Example 2 calibrated interval pairs from the archived values. The default recomputes both pairs using 500 joint resamples. Use the pinned versions to reproduce the bootstrap streams.

## Where to find each result

| Manuscript item | Starting data | Analysis | Recomputed output |
|---|---|---|---|
| Equation (4), initial states and subspace projection | [Slab coordinates](model/sources/) and [saved fits](model/checkpoints/) | [Model and optional refit](model/README.md) | [Krylov sequence](results/model/krylov.csv) and [displacement scan](results/model/displacements.csv) |
| Example 1 feedback and Equation (5) | [Job records](records/example1_jobs.csv) and [candidate scores](records/training_scores.csv) | [Example 1](analysis/analysis_one.py) | [Selections](results/example1_training.csv), [matrix elements](results/example1_eq5.csv) and [contrasts](results/example1_contrasts.csv) |
| Example 1 intervals | [Final and calibration histograms](records/example1_jobs.csv) | [Bootstrap and Student interval](analysis/intervals_one.py) | [Confidence limits](results/example1_intervals.csv) |
| Equation (6), training and readout | [Job records](records/example2_jobs.csv) and [model](records/two_orbital_model.json) | [Example 2](analysis/analysis_two.py) | [Updates](results/example2_updates.csv), [energies](results/example2_energies.csv) and [intervals](results/example2_intervals.csv) |
| Page 15 simulation controls | [Local and cloud counts](records/simulator_training.csv) | [Simulator replay](analysis/controls.py) | [Selected angles and energies](results/simulator_controls.csv) |
| Circuits, calibration and timing | [Shot streams](records/shots.csv), [circuit index](records/circuit_index.csv) and [device records](records/device_snapshots.csv) | [Record checks](analysis/verify_records.py) and [device checks](analysis/check_device.py) | [Gate counts and depths](results/circuit_resources.csv), [angle differences](results/angle_discrepancies.csv) and [device checks](results/device_checks.csv) |
| Table 3 and figures | Recomputed quantities above | [Numerical comparison](analysis/report.py) and [plotting](analysis/figures.py) | [Point estimates](results/table3_points.csv), [intervals](results/table3_intervals.csv) and [figure files](results/figures/) |

The default run rebuilds the Hamiltonians and projected states from the coordinates and the 168 stored angles for each geometry. It solves the fixed-spin reference problem independently. A separate [historical fit environment](model/README.md#repeat-the-168-parameter-optimization) repeats the original classical optimisation from seed 19. The four original fits reached their iteration cap. Keeping the original angles in the default run preserves the model actually used for the processor measurements.

## Reading the comparisons

All entries below are contrasts in meV. Complete active space configuration interaction (CASCI) supplies an independent reference for each model.

| Evaluation | Example 1 | Example 2 |
|---|---:|---:|
| CASCI within the specified model | 61.147929 | 70.432924 |
| Noiseless calculation at the nominal or trained angles in Table 3 | 61.152470 | 51.416082 |
| Noiseless replay of the recorded circuit settings | 61.048385 | 51.416082 |
| Reported measurement | 60.766554, mean of three runs | 45.210729, raw counts |
| 95% interval for that measurement | 60.730671 to 60.802437 | −79.825651 to 170.247109 |

**Example 1.** The processor measured a four-dimensional projection of an 11-orbital, 16-electron model. The first-pair probes for stretched SrO used different preparation angles in 24 of 204 final measurement jobs. The two noiseless calculations above quantify the consequence for the estimator. No offset was applied to the measurements. The three runs shared one calibration cycle, so the Student interval describes repeatability within that cycle.

**Example 2.** The model retains two electrons in two orbitals. The pre-run and post-run corrections give 75.927393 and 66.530902 meV. These exploratory analyses use the same 48,000 final shots. All three intervals include zero. The data leave the sign of the contrast unresolved.

![Figure 4. Surface geometries and the measured and reference stretching-cost contrasts.](results/figures/figure4.png)

## Cloud scheduling

Cloud jobs may queue while the processor is shared, and recalibration can occur at irregular intervals. Use job identifiers to match measurements to circuits. The [device records](docs/Data_Dictionary.md#device-records-and-timing) describe the calibration labels and timestamp checks.

## Scope and credit

The deposit covers the two VQE examples, Table 3, Figure 4, the VQE quantities in Figure 5 and Supplementary Methods S1–S3. The figures are independently redrawn from the numerical outputs. Other energy-system and literature analyses in the article lie outside this deposit.

The [data dictionary](docs/Data_Dictionary.md) gives job selection, bit order, units, resampling conventions and limitations. When reusing this work, cite the accompanying article. The two slab files were supplied by Siebenhofer and colleagues via [Materials Cloud Archive 2023.190](https://doi.org/10.24435/materialscloud:7k-h3) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [source attribution and model derivation](model/README.md#model-and-data-provenance).
