# Example 1 · Four-qubit measurement of a projected Hamiltonian

[Supplementary Methods S1 and S3](../docs/Supplementary_Methods.pdf) define the rotations, the two-by-two energy estimator and the device records. The [model code](../model/README.md) produces the projected matrices. [Feedback selection](../training/README.md) uses archived scores. This component works directly with experimental histograms.

## Run independently

From the package root after installing the main dependencies, run the following commands.

```bash
python -B model/run.py --out work/model
python -B example1/run.py --models work/model --out work/example1 --intervals
```

## Which observations enter Table 3?

The three directories under [four_geometry_all_zne](runs/four_geometry_all_zne/) retain the archived JSON plans, histograms and hash receipts. Each counts file has 16-bin histograms, physical wire order, native QCIS instructions, platform job identifiers and UTC record timestamps. The digest checks establish continuity with the supplied files. The shared calibration tag has no time zone in the export. Import job identifiers as strings to retain all digits.

Select records with fold equal to 1 and role equal to endpoint, treating an absent role as endpoint. For each run, four blocks cover four settings for each of the first three geometries and five for stretched SrO. Each circuit contributes 2,000 shots. The other circuits remain in the original files so the raw input hashes can be checked.

| Role | Jobs across three sessions | Shots | Used for Table 3 |
|---|---:|---:|---|
| Original-depth endpoints | 204 | 408,000 | Yes |
| Bracketing readout calibrations | 96 | 384,000 | Yes, for calibration |
| Other depths and held-out settings | 476 | 544,000 | No |
| Total | 776 | 1,336,000 | |

Each 16-bin outcome has the binary order Q65, Q59, Q64, Q58 from most to least significant bit. The one-excitation bins are 1, 2, 4 and 8. For every run, form two assignment matrices from the 16 input states and average them. Pool blocks within each geometry and setting, solve the linear response system, restrict to the four encoded bins and divide by their sum. The resulting weights enter Eq. (5) as detailed on S1. The raw fraction outside the code includes readout errors.

The run mean uses equal weights across three runs. Its two-sided Student interval uses two degrees of freedom and describes repeatability during one calibration cycle. The stored per-run bootstrap limits are retained in Figure 4B. The independent check resamples each 16-bin histogram at its own shot count. Within each draw all four energies share the resampled calibration. The original bootstrap seed is unavailable. The new run uses seed 20261224 and 5,000 draws per session. The differences are reported explicitly.

## What the instruction audit measures

The gate simulator reads each stored QCIS string and independently constructs the intended probability distribution from the labels. The two methods agree for 180 of the 204 original-depth endpoint jobs. In 24 jobs the positive and negative left-pair probes for stretched SrO encode (0.31, 0.18) rad, although their labels give (0.20, 0.54) rad. The same discrepancy affects 24 folded and 32 held-out jobs. The 24 native jobs remain in the reported estimate. No shots were replaced.

The nominal noiseless column of Table 3 evaluates the labels. The separate QCIS replay simulates the instructions stored with those measurements. Since the interferometric and population settings differ, the resulting energy estimate for stretched SrO combines two preparations. The narrower interval across runs cannot resolve this shared discrepancy or support an attribution of the full nominal-to-measured gap to processor noise. A separate single-left-setting control on S3 uses 64 jobs from the saved [retraining control](runs/treated_ts_holdout_confirmation/retrain/session5/) and excludes its eight phase probes. This control contributes no data to Table 3.

## Outputs

- [Summary](../results/example1/summary.json) lists all energies, raw fractions, assignment checks and the two noiseless references. The legacy field locked_ideal uses angle labels.
- [Equation 5](../results/example1/eq5_by_run.csv) lists the populations, coherences, matrix elements and energies. [Basis weights](../results/example1/basis_weights.csv) includes the per-setting CZ count and retained weight. [Readout matrices](../results/example1/readout_matrices.csv) uses rows for observed bins.
- [Job index](../results/example1/jobs.csv), [QCIS differences](../results/example1/qcis_discrepancies.csv) and [QCIS summary](../results/example1/qcis_summary.json) preserve the distinction between the three acquisition roles.
- [Independent interval check](../results/example1/bootstrap_check.json) compares new and archived percentiles. [Separate control](../results/example1/separate_control.json) records the matched direct-left estimate.
- [Device snapshots](device_snapshots.json) give the four qubits and three edges from the two earlier device exports, including original source digests and update dates. The production assignment frequencies come from each run's calibrations. Net processor time and pulse sequences are unavailable.
