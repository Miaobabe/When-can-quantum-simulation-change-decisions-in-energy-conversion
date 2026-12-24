# When can quantum simulation change decisions in energy conversion?

[Reproduction guide](VQE_ZM/README.md) · [Table 3](VQE_ZM/results/figures/table3.pdf) · [Figure 4](VQE_ZM/results/figures/figure4.pdf) · [VQE data for Figure 5](VQE_ZM/results/figures/figure5_vqe.pdf) · [Supplementary Methods](VQE_ZM/docs/Supplementary_Methods.pdf)

How much does a strontium oxide (SrO) overlayer change the energy needed to stretch a cobalt–oxygen bond at a solid oxide electrolysis cell oxygen electrode? The two four-qubit variational quantum eigensolver (VQE) experiments in this repository test how accurately a quantum processor can resolve that difference.

Both experiments used Q58, Q64, Q59 and Q65 on the QuantumCTek processor `gd_qc1`. In each model the upper oxygen atom moves 0.360 Å along the surface normal. We subtract the stretching cost beneath SrO from the cost on the bare surface. **A positive difference means that the stretch costs less energy beneath SrO.** The displaced geometry has no verified saddle-point assignment. The model alone cannot establish a reaction barrier or predict a reduction in cell area.

[![Figure 4. Local geometry and stretching-cost differences from the two processor experiments.](VQE_ZM/results/figures/figure4.png)](VQE_ZM/results/figures/figure4.pdf)

## What the measurements show

Each model has its own complete active space configuration interaction (CASCI) reference. All values below are in meV.

| Experiment | CASCI | Measurement | 95% interval |
|---|---:|---:|---:|
| 1 · 16 electrons in 11 spatial orbitals, projected onto four Krylov vectors | 61.148 | 60.767, three-run mean | 60.731 to 60.802 |
| 2 · 2 electrons in 2 orbitals | 70.433 | 45.211, raw counts | −79.826 to 170.247 |

**Example 1.** The three runs agreed closely within a single calibration cycle. Their mean was 0.381 meV below the full-model reference. For stretched SrO, 24 of the 204 final measurement circuits used first-pair preparation angles that differed from their labels. Noiseless evaluation gives 61.152 meV at the nominal angles and 61.048 meV with the recorded gates. The [comparison](VQE_ZM/results/example1_contrasts.csv) preserves the measured counts and reports both evaluations.

**Example 2.** The pre-run and post-run readout calibrations gave 75.927 and 66.531 meV from the same 48,000 final shots. [All three intervals](VQE_ZM/results/example2_intervals.csv) include zero, leaving the sign of the difference unresolved.

## Reproduce the paper results

Download the repository using **Code → Download ZIP** or clone it with Git. From the repository root, run the following commands in a clean Python 3.12 environment.

```sh
cd VQE_ZM
python -B reproduce.py --verify-only
python -m pip install -r requirements.txt
python -B reproduce.py --out recomputed
```

The analysis runs offline after installation and requires no quantum cloud account. Use an empty output folder for each run. Compare `recomputed/checks.json` with the [reference summary](VQE_ZM/results/checks.json). The [full guide](VQE_ZM/README.md) covers Windows, Linux and macOS, including the optional classical optimisation from the original seed.

## Explore the experimental record

The self-contained [VQE_ZM directory](VQE_ZM/) covers the two VQE examples, Table 3, Figure 4, the VQE entries in Figure 5 and Supplementary Methods S1–S3. The 1,907 selected jobs contain 2,431,000 individual shots, including training, calibration and controls. The measurement totals used for the reported energies are smaller.

| To inspect | Open |
|---|---|
| Classical model, coordinates and solver checks | [Model guide](VQE_ZM/model/README.md) · [Projected energies](VQE_ZM/results/model/krylov.csv) |
| Job selection, bit order and shot counts | [Data dictionary](VQE_ZM/docs/Data_Dictionary.md) · [Example 1](VQE_ZM/records/example1_jobs.csv) · [Example 2](VQE_ZM/records/example2_jobs.csv) |
| Submitted, mapped and backend circuits | [Circuit index](VQE_ZM/records/circuit_index.csv) · [Gate counts and depths](VQE_ZM/results/circuit_resources.csv) |
| Reported numbers and precision | [Table 3 point estimates](VQE_ZM/results/table3_points.csv) · [Interval limits](VQE_ZM/results/table3_intervals.csv) · [Device checks](VQE_ZM/results/device_checks.csv) |

Cloud jobs can wait in a shared queue, and the processor may be recalibrated at irregular intervals. We match counts to circuits by job ID and retain the calibration label for each acquisition.

When using these results, please cite the accompanying article. The two source structures are from Siebenhofer and colleagues, [Materials Cloud Archive 2023.190](https://doi.org/10.24435/materialscloud:7k-h3), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [data provenance](VQE_ZM/model/README.md#model-and-data-provenance) for details.
