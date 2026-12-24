# When can quantum simulation change decisions in energy conversion?

[Reproduction guide](VQE_ZM/README.md) · [Table 3](VQE_ZM/results/figures/table3.pdf) · [Figure 4](VQE_ZM/results/figures/figure4.pdf) · [VQE results in Figure 5](VQE_ZM/results/figures/figure5_vqe.pdf) · [Supplementary Methods](VQE_ZM/docs/Supplementary_Methods.pdf)

How much does a strontium oxide (SrO) overlayer change the energy needed to stretch a cobalt–oxygen bond at a solid oxide electrolysis cell (SOEC) oxygen electrode? This repository contains the code, experimental records and reference results for the two four-qubit variational quantum eigensolver (VQE) examples in manuscript revision r34.

Both examples compare bare and SrO-covered films. The calculation moves the upper oxygen atom 0.360 Å along the surface normal and evaluates the energy change on each surface. **A positive contrast means that stretching costs less energy beneath SrO.** The displaced geometry has not been verified as a transition state. The contrast alone cannot establish a reaction barrier or predict a reduction in electrode area.

[![Figure 4. The two surface geometries, the three hardware runs for the eleven-orbital model, and readout calibration estimates for the two-orbital model.](VQE_ZM/results/figures/figure4.png)](VQE_ZM/results/figures/figure4.pdf)

## What the two experiments show

Each row uses its own complete active space configuration interaction (CASCI) reference. All values are bare minus SrO-covered stretching energies in meV.

| Experiment on four qubits | CASCI reference | Hardware estimate |
| --- | ---: | --- |
| [Example 1](VQE_ZM/example1/README.md) · 16 electrons in 11 spatial orbitals, projected classically onto four Krylov vectors | 61.148 | 60.767 averaged over three runs |
| [Example 2](VQE_ZM/example2/README.md) · 2 electrons in 2 spatial orbitals | 70.433 | 45.211 raw, 75.927 with pre-run calibration, 66.531 with post-run calibration |

**Example 1.** The three runs shared a calibration period. Their 95% interval of 60.731–60.802 meV describes repeatability within that period. The stored gate angles differ from the nominal angles in 24 of 204 native-depth endpoint circuits. To find these records in the [discrepancy list](VQE_ZM/results/example1/qcis_discrepancies.csv), filter for `role = endpoint` and `fold = 1`. The offline analysis keeps the original measurements and evaluates the two angle sets separately without noise.

**Example 2.** The three estimates use the same 48,000 final measurement shots. [All three 95% intervals](VQE_ZM/results/table3_intervals.csv) include zero. The measurements therefore leave the sign of the contrast unresolved at this confidence level.

## Reproduce the results

Start at the repository root in a clean **Python 3.12** environment. Once the dependencies are installed, the analysis runs offline without a quantum cloud account.

```sh
cd VQE_ZM
python -m pip install -r requirements.txt
python -B reproduce.py --out recomputed
```

Use a new output directory for each run. Compare `recomputed/checks.json` with the [reference summary](VQE_ZM/results/checks.json) and inspect the plots in `recomputed/figures/`. The analysis checks 59 [Table 3 entries](VQE_ZM/results/table3_points.csv), six interval bounds and 38 [additional quantities](VQE_ZM/results/methods_checks.csv).

- To verify the 1,524 files listed in [SHA256SUMS](VQE_ZM/SHA256SUMS), run `python -B reproduce.py --verify-only` from `VQE_ZM/`.
- For a faster check, run `python -B reproduce.py --quick --out quick`. This recomputes point estimates and reuses the archived bootstrap limits.
- For Windows PowerShell, Linux and macOS instructions, including an optional refit of the classical VQE states from the original seed, see the [full guide](VQE_ZM/README.md).

## Data and scope

The [VQE_ZM](VQE_ZM/) directory is self-contained. The default analysis rebuilds the models from the deposited structures and parameters, then processes the archived measurements from the `gd_qc1` processor. Example 1 replays the feedback selections from saved scores because the original search histograms are unavailable. The [evidence guide](VQE_ZM/docs/EVIDENCE.md) identifies which records support each manuscript result and which circuits were reconstructed.

When reusing the data, please cite the accompanying article and credit the original slab structures as described in [Model and data provenance](VQE_ZM/model/README.md#model-and-data-provenance).
