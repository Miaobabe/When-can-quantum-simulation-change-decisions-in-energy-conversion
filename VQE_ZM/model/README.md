# Example 1 · Classical preparation of the four-dimensional Hamiltonian

The commands below start in the package root. The main replay uses the actual 168 angles per geometry that defined the experiment. It reconstructs the Hamiltonian and the many-electron states from the coordinates and angles. A second, optional calculation repeats the original optimization from its random seed.

## Rebuild the model used on the processor

```bash
python -B model/run.py --out scratch/model
```

The driver extracts the oxygen shell from each VESTA file, evaluates Eq. (4), builds the fixed-population Hamiltonian, prepares the variational seed and projects onto the four-vector Krylov basis. It then solves the independent full-sector CASCI problem. It checks the state norm, optimizer endpoints, overlaps, orthogonality, all projected matrix entries, eigensolver residuals and the reported differences. A two-site analytic solution, a three-orbital full-Fock comparison and an analytic-gradient check test the solver independently.

| Output | Quantity and interpretation |
|---|---|
| `ligands.json`, `geometry.csv` | Selected Co and six oxygen neighbours per surface, in angstroms |
| `hamiltonian_inputs.json` | One-body and interaction terms in eV for each model |
| `solver_checks.json` | Results of independent solver tests |
| `optimizer_trace.csv` | One starting energy and each accepted iteration in the chosen checkpoint set |
| `seed_checks.csv` | Recomputed seed energies, squared overlaps and saved optimizer diagnostics |
| `projected_from_vqe.json` | Four matrices in eV derived from the 168-parameter states |
| `reference_ci.json` | Full-sector CASCI energies, residual norms in eV and sizes |
| `krylov.csv` | Energies in eV and four-term differences in meV at dimensions 1–4 |
| `displacements.csv` | Exact stretching costs, differences, hopping amplitudes and ratios |

The names `untreated` and `treated` mean bare and SrO-covered. The historical labels `IS` and `TS` identify the reference and imposed +0.360 Å displacement of the upper lattice oxygen along the surface normal. This coordinate has no verified saddle-point assignment. All parameters are phenomenological. The local energy differences have no direct interpretation as measured activation free energies.

## Repeat the 168-parameter optimization

Use a **separate Python 3.12 environment** for the historical optimizer. The ordinary paper replay can remain in its own environment. For example, on Linux or macOS run the following commands.

```bash
python3.12 -m venv .venv-fit
.venv-fit/bin/python -m pip install -r model/requirements-fit.txt
.venv-fit/bin/python -B model/fit.py --workers 4 --out scratch/fits
.venv-fit/bin/python -B model/run.py --fit-dir scratch/fits --out scratch/refitted-model
```

On Windows the interpreter is `.venv-fit\Scripts\python.exe`. Set `--workers 1` for a serial run. The fit uses only coordinates, model parameters and the random seed. It also computes an independent CASCI reference for comparison. The final command processes the new angles and writes `fit_comparison.csv`, comparing the common trace steps, final angles and final energies with the archived fits. Keep fresh fits separate from the canonical replay of hardware results, as those measurements used the original projected Hamiltonians.

In each geometry the initial reference is a closed-shell restricted Hartree–Fock determinant. There are 42 nonzero hopping bonds. Each of two layers uses one spin-tied single-excitation parameter and one pair-transfer parameter per bond, for 168 angles and 252 logical rotations. The edge order reverses on the second layer. Each geometry initializes its angles with NumPy’s default generator, seed 19, mean 0 and standard deviation 0.008 rad. The analytic-gradient L-BFGS-B fit uses maxiter 640, maxcor 12, maxls 35, ftol 1e−13 and gtol 1e−7. All four archived runs reached the iteration cap. The false optimizer-success flags record this limit. The starting states have squared overlaps of 0.999701–0.999934 with the sector ground states.

### Numerical checks during preparation of this package

The original numerical environment in `checkpoints/settings.json` was Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. The following two fresh fits used Python 3.12.16 and one BLAS thread per worker. Both used the same initial seed and 640 accepted steps per geometry.

| NumPy / SciPy | Largest absolute final energy difference from the archived fit | Check |
|---|---:|---|
| 2.3.5 / 1.17.0 | 0 eV | [Original numerical dependencies](checkpoints/retraining_check.csv) |
| 2.5.0 / 1.17.1 | 0.000259502 eV | [Alternate numerical dependencies](checkpoints/alternate_environment_check.csv) |

With the historical dependencies all 2,564 energy trace entries and 672 final angles matched exactly in this test. Different BLAS implementations and numerical libraries can change the path of an iterative fit. Using the archived angles reproduced the printed values in both environments. The main replay therefore uses the supplied checkpoints. It reads the trace history and verifies its first and last energies. The optional fresh fit tests the intermediate iterations as well.

## Model and data provenance

- The two unchanged VESTA files come from M. Siebenhofer, A. Nenning, C. Rameshan, P. Blaha, J. Fleig and M. Kubicek, *Engineering surface dipoles on mixed conducting oxides with ultra-thin oxide decoration layers*, [Materials Cloud Archive 2023.190](https://doi.org/10.24435/materialscloud:7k-h3), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The related study appeared in [Nature Communications 15, 1730 (2024)](https://doi.org/10.1038/s41467-024-45824-9). The ligand extraction, displacements, model coefficients and numerical results are derivative calculations. The files match the SHA-256 values in the original ligand record.
- The driver selects a top-layer Co site near in-plane fractional coordinates (0.25, 0.25) and the six nearest oxygen atoms with in-plane minimum images. The upper bonds Co2–O50 and Co7–O55 measure 1.861234 and 1.888199 Å. For the 0.360 Å displacement, the Co 3d z² to upper oxygen hopping falls to 53.87% and 54.30% of the initial value, respectively. The inputs assign five Co 3d and six O 2p orbitals. They contain no self-consistent embedding integrals.
- The original electronic-structure project supplied the source slabs, shell selection routine, solver, settings and four full solver checkpoints. All final angles and their labels were matched against the reduction inputs in the hardware archive. The original solver and geometry model are preserved. The selection routine exposes its coordinate extractor to the new driver.
- Each spin has 8 electrons in 11 orbitals. Diagonalization uses 27,225 determinants. Double reorthogonalization generates the span of the starting state and its first three powers of the Hamiltonian. Alternating signs give negative adjacent couplings. The full CASCI eigenvector enters only the overlap check. The differences in increasing subspace dimension are 60.152378, 61.045156, 61.091005 and 61.123845 meV. The full-sector differences at displacements of 0.358 and 0.360 Å are 60.990646 and 61.147929 meV.
- The original reference files `checkpoints/projected_from_vqe.json` and `checkpoints/reference_ci.json` supply independent comparisons for the reconstructed matrices and exact energies. The former also holds a separate classical three-angle fit to each projected matrix. The two-angle processor settings are recorded with the hardware measurements. The timing fields in the original reference file describe an earlier offline comparison of several basis constructions. They exclude the 168-angle optimization and processor execution. Across the four original solver checkpoints, the classical VQE times sum to 167.319 s. This sum covers the separate fit calls. It cannot establish wall time for concurrent workers or end-to-end preparation and execution.
