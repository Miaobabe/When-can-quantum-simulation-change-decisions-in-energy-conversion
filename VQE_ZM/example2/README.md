# Example 2. Four-qubit VQE for the two-orbital model

## Run the calculation

From the release root, use the pinned environment and either command below. Both runs are offline and write into the chosen output directory. The second command adds the 500-draw bootstrap. Use a fresh output folder if saving both runs.

```bash
python -B example2/run.py --out work/example2
python -B example2/run.py --out work/example2_full --intervals
```

The program verifies 1,136 original source files by SHA-256. The reduced manifest retains the hashes of the selected files from the authors' earlier Co-O archive. The 1,116 measurement files include 436 hardware records and 340 records for each of two simulation controls. All records contain the original counts and shot totals. Neither a cloud library nor authentication is required.

## What the replay computes

1. **Model.** The two Co-to-upper-O vectors in `upper_oxygen_vectors_A.json` are the +z vectors from the 11-orbital model. After adding 0 or 0.360 angstrom to the z component, set r to the vector length and n to its z direction cosine. Evaluate t = 1.30 (1.93/r)^3.5 (3 n^2 - 1)/2 in eV and compare all four hoppings with `original_code_and_data/data/model.json`. The effective two-orbital Hamiltonian in Eq. (6) includes a constant of -13.8 eV. The exact reference uses one electron of each spin in a four-dimensional subspace.
2. **Circuit.** Q58, Q64, Q59 and Q65 encode Co-up, O-up, O-down and Co-down. Histogram bins 0 to 15 follow the binary order q0 q1 q2 q3, with q0 the most significant bit. Starting at 0000, apply Ry(theta) to q1, CX(1,2), Ry(omega) to q1 and q2, CX(1,0), CX(2,3), then X to q0 and q3. The starting angles (pi,0) prepare 0110. The native circuit uses three CZ gates. Scheduling each gate as soon as its operands are free gives depths 14, 16 and 17 for Z, X and Y, excluding readout and platform recompilation. Every distinct reconstructed variational circuit is checked against an independent analytical state-vector calculation.
3. **Training.** Start all geometries at (pi,0). In each of three sweeps, sample three equally spaced angles for theta and five for omega on [-pi,pi). Use the Z, X and Y histograms at each trial to compute a weighted energy and shot standard error. Fit Fourier harmonics through order 1 and 2, respectively. Select each coordinate on the same 4,096-point grid. The next scan uses the recovered update. The replay compares trial angles, energies, standard errors and Z-sector violations with the original logs, then checks all 24 processor updates and the final angles for each acquisition. The historical angles serve as checks. The training loop starts from scratch.
4. **Numerical controls.** The noiseless search repeats the scans with exact circuit probabilities. The local and cloud-simulator searches use their own archived counts. The reported 70.056 and 70.721 meV are noiseless evaluations at the recovered angles. Separately sampled holdout energies are also checked. For the four rounded angle pairs printed in the Methods, the program verifies an energy error below 2 micro-eV per geometry. Equivalent angles may differ by 2 pi. Rounding the hardware angles before replay can change the contrast.
5. **Hardware endpoints.** Fit 16-outcome distributions independently for each block and basis by minimizing the squared residual under nonnegativity and unit-sum constraints. Use separate calibration matrices from before and after the run. Their columns correspond to prepared inputs, and rows to observed outcomes. All 16 outcomes contribute. The pre and post results use the same final histograms. Calibration includes state preparation errors. The procedure does not remove gate noise.
6. **Uncertainty.** Within a histogram with frequencies p, energy weights w, sample mean m and N observations, the estimated variance of the mean is sum[p (w - m)^2]/(N - 1). Add the basis variances, divide the sum across blocks by 16 for a four-block mean, and sum the four geometry variances. The raw interval uses 1.96 standard errors. The 13.16 meV shot projection assumes inverse-square-root scaling at unchanged variance per shot. For the calibrated intervals, independently redraw the 96 old and new, 12 shared reference and 32 calibration histograms by multinomial sampling, with seed 20261121. Each replicate shares its fitted calibration across all four geometries. Take the 2.5 and 97.5 percentiles across 500 replicates and check all 68 archived endpoints. This conditions on the trained angles and excludes drift and retraining variability.

## Hardware data ledger

| Stored role | Circuits | Shots per circuit | Total shots |
|---|---:|---:|---:|
| Training | 288 | 1,000 | 288,000 |
| Final angles, four blocks of Z, X, Y | 48 | 1,000 | 48,000 |
| Earlier angles, four blocks of Z, X, Y | 48 | 1,000 | 48,000 |
| Shared oxygen reference | 12 | 1,000 | 12,000 |
| Bit-string controls | 8 | 1,000 | 8,000 |
| Pre and post readout calibration | 32 | 1,000 | 32,000 |
| Total | 436 | | 436,000 |

Each simulation control uses 288 training circuits, 48 holdout circuits and four bit-order checks. Local shots per training and holdout circuit were 1,024 and 8,192. Cloud-simulator shots were 1,000 and 8,000. Replay uses the original aggregate histograms and does not assume any access to the simulators' internal random streams.

## Outputs and provenance

- `summary.json` contains contrasts in meV, shot counts, recovered angles, calibration assignment rates and uncertainty checks. The hardware contrast signs in table order are minus, plus, plus, minus.
- `energies.csv` contains full-precision hardware angles, exact and noiseless energies, and raw and corrected estimates in eV. `raw_blocks.csv` retains block-level values.
- `probes.csv` and `updates.csv` trace the noiseless, local, cloud-simulator and processor searches. Axis 0 denotes theta and axis 1 denotes omega. Sweep and trial numbering starts at zero.
- `circuits.csv` maps all 436 processor records to reconstructed QCIS files in `circuits/`. Each file is named by a prefix of its content hash. The commands use the original circuit generator and the replayed angles. The reference and control files provide equivalent computational-state preparations. The original hardware export preserved aggregate histograms and settings, without the production QCIS payloads, pulse schedules or individual shot sequences. These reconstructions support independent simulation and circuit inspection. They cannot attest to what the backend physically executed.
- `response_pre.csv` and `response_post.csv` are the two calibration matrices in ascending bit-string order. `bootstrap.csv` is generated with `--intervals` and lists all 34 interval pairs in meV.

The source export omits production job IDs, the exact acquisition date, the calibration-cycle tag and net processor time. An archive date cannot supply those fields. No missing hardware observations were simulated. The two-orbital calculation tests a reduced electronic model of an imposed displacement. It does not establish a physical oxygen migration barrier.
