# Reproducing the two four-qubit VQE examples

**When can quantum simulation change decisions in energy conversion?**  
Companion data and code for manuscript r34 · Table 3, Figure 4, the VQE entries in Figure 5 and the associated methods

[Recomputed Table 3](results/figures/table3.pdf) · [Figure 4](results/figures/figure4.pdf) · [Figure 5, VQE entries](results/figures/figure5_vqe.pdf) · [Supplementary Methods](docs/Supplementary_Methods.pdf) · [Evidence and limitations](docs/EVIDENCE.md)

The two calculations ask how much more it costs to stretch a Co–O bond on the bare film than beneath SrO. Both use four physical qubits on gd_qc1. Example 1 uses four vectors derived classically from an eleven-orbital, sixteen-electron Hamiltonian. Example 2 keeps two orbitals and two electrons. The upper oxygen displacement of 0.360 Å is prescribed. Its energy has no verified interpretation as a transition-state barrier.

## Run the analysis

Extract the entire archive to a short writable path. Open a terminal in the directory containing this README. The analysis runs offline after installation. It does not require platform credentials or submit cloud jobs.

**Linux and macOS**

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B reproduce.py --out recomputed
```

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py --out recomputed
```

The default run verifies checksums, rebuilds the electronic structure and CASCI references from coordinates and stored variational angles, replays angle selection and hardware measurements, resamples the endpoint histograms, checks the paper values and draws the figures. Use a new, empty output folder on each run. Reference results are already available under [results](results/).

After activating the environment, use `python -B reproduce.py --verify-only` for file integrity or `python -B reproduce.py --quick --out quick` to skip both bootstrap loops. Quick mode keeps the archived calibrated limits and labels their source. The default run takes longer because example 2 refits constrained distributions for each draw.

## Repeat the original classical optimization

For a full fit starting from the random seed, use a second Python 3.12 environment for the original optimizer. The historical numerical libraries affect the L-BFGS-B trajectory. The main environment uses the versions that recover the separate example 2 bootstrap stream. On Linux and macOS run the following from the same package root.

```bash
python3.12 -m venv .venv-fit
.venv-fit/bin/python -m pip install -r model/requirements-fit.txt
.venv/bin/python -B reproduce.py --fit-python .venv-fit/bin/python --workers 4 --out refitted
```

On Windows use `py -3.12` to create the second environment and replace the two interpreter paths with `.\.venv-fit\Scripts\python.exe` and `.\.venv\Scripts\python.exe`. Use one worker to reduce concurrent memory use. The fresh fit checks 672 angles and 2,564 energy trace entries against four original solver files. The four fits reached the specified 640-iteration limit. The deposited checkpoints retain the actual status and gradients. [Model documentation](model/README.md) reports the sensitivity to numerical versions.

## Check the results

| Comparison | Result (meV) | Evidence |
|---|---:|---|
| Example 1, full-sector CASCI | 61.147929 | Rebuilt from the two slab structures |
| Four-dimensional Krylov solution | 61.123845 | Lowest eigenvalue in each projected space |
| Nominal final angles, noiseless | 61.152470 | Table 3 nominal-angle evaluation |
| Stored instructions, noiseless | 61.048385 | Additional gate-level replay |
| Mean of three hardware runs | 60.766554 | 408,000 native-depth shots plus separate calibrations |
| Example 2, reduced-model CASCI | 70.432924 | Exact diagonalization |
| Hardware-trained angles, noiseless | 51.416082 | Evaluation at full precision |
| Raw, pre-run and post-run calibration | 45.210729, 75.927393, 66.530902 | Same 48,000 endpoint shots |

The geometry order is bare, bare stretched, SrO, SrO stretched. The reported difference in meV is 1,000 times the signed sum of the energies in eV with coefficients −1, +1, +1, −1. All calculations use unrounded values. The [point comparison](results/table3_points.csv) checks 59 entries at their printed precision. Five additional control rows identify the QCIS calculation. The [interval comparison](results/table3_intervals.csv) checks all six Table 3 limits. The [methods checks](results/methods_checks.csv) cover 38 additional quantities. [Numerical summary](results/checks.json) gives the differences and interval checks.

**Limits of reconstruction.** Example 1 has complete endpoint histograms and saved scores for the two feedback searches. The earlier search histograms are unavailable. The three endpoint runs retain 24 jobs in which the stored native gate angles differ from the labels. The measurement estimate combines preparations. No angle correction has been applied. Example 2 includes all 436 hardware histograms. Its native circuit files are reconstructions from the experimental settings. The original backend payloads and production job identifiers are unavailable. Both examples are offline analyses of previous acquisitions.

## Where to look

| Component | Inputs and code | Main outputs |
|---|---|---|
| Geometry, Hamiltonian, classical VQE and CASCI | [model](model/README.md) | [Seed checks](results/model/seed_checks.csv), [Krylov sequence](results/model/krylov.csv), [displacements](results/model/displacements.csv) |
| Example 1 selection and retraining | [training](training/README.md) | [95 candidate scores](results/training/training_candidates.csv), [15 selections](results/training/training_rounds.csv) |
| Example 1 measurements | [example1](example1/README.md) | [Equation 5](results/example1/eq5_by_run.csv), [jobs](results/example1/jobs.csv), [interval check](results/example1/bootstrap_check.json) |
| Example 2 measurements and simulations | [example2](example2/README.md) | [Updates](results/example2/updates.csv), [energy estimates](results/example2/energies.csv), [circuits](results/example2/circuits.csv), [bootstrap](results/example2/bootstrap.csv) |
| Table and plot generation | [comparison](scripts/check_table3.py), [numerical checks](scripts/report.py), [graphics](scripts/figures.py) | [Source data for Figure 4](results/figure4bc.csv), [VQE source data for Figure 5](results/figure5_vqe.csv) |

The supplied plotting routines redraw the VQE material from the computed values. The unrelated literature, battery and systems analyses in the article are outside the scope of this deposit. Cite the accompanying article and credit the two slab structures as detailed in [the data provenance](model/README.md#model-and-data-provenance).
