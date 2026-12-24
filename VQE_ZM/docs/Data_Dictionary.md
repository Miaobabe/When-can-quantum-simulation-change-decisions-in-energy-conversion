# Data dictionary and analysis conventions

[Project guide](../README.md) · [Supplementary Methods](Supplementary_Methods.pdf) · [Numerical summary](../results/checks.json)

## Files and units

The folder [records](../records/) contains the input records for the two processor experiments. All text files use UTF-8, CSV files have a header, and periods denote decimal points. Read `job_id`, `prepared_word` and `shots_hex` as strings. Spreadsheet software may silently round long identifiers or strip leading zeros. Use a text import or a CSV reader. The scripts treat job identifiers as strings.

Energies, hopping parameters and matrix elements are in eV. Differences between the two stretching costs are in meV. Angles are in radians, coordinates in Å, recorded durations in seconds and coherence times in microseconds. The series of four geometries is bare, bare stretched, SrO-coated, SrO-coated stretched. For that order the contrast is 1,000 times the scalar product of the unrounded energies in eV with (−1, +1, +1, −1).

| Surface and position | Example 1 key | Example 2 key |
|---|---|---|
| Bare, reference | untreated_IS | untreated_initial |
| Bare, displaced | untreated_TS | untreated_displaced |
| SrO, reference | treated_IS | treated_initial |
| SrO, displaced | treated_TS | treated_displaced |

The legacy suffix TS indicates a prescribed displacement. No saddle point was established. The Hamiltonian is a local model with phenomenological parameters. The [model guide](../model/README.md) describes its origin, fixed-spin sector, classical preparation, numerical convergence and optional independent refit. The [refit validation](refit_validation.csv) compares the fresh optimisation with all four archived angle arrays and 641 energy values per geometry.

## From one shot to one job

Each row of [shots.csv](../records/shots.csv) gives a job identifier, the example, physical bit order and the ordered returns for that job. For compact storage each group of four bits is represented by one lowercase hexadecimal digit. For example, the symbol `a` means `1010`. The leftmost bit is the first site in `physical_order`. The order is Q65, Q59, Q64, Q58 in Example 1 and Q58, Q64, Q59, Q65 in Example 2. The latter therefore uses the opposite significance for Q58. The sequence preserves the order within each exported job. It does not establish the physical order of separate jobs.

To reconstruct the first job using only Python, run the following from the package root.

```python
import csv
from collections import Counter
from pathlib import Path
with Path("records/shots.csv").open(encoding="utf-8", newline="") as f:
    job = next(csv.DictReader(f))
bins = Counter(format(int(x, 16), "04b") for x in job["shots_hex"])
print(job["job_id"], job["physical_order"], sum(bins.values()))
print([bins[format(i, "04b")] for i in range(16)])
```

Join the job ID to [example1_jobs.csv](../records/example1_jobs.csv) or [example2_jobs.csv](../records/example2_jobs.csv). The columns `n0000` through `n1111` hold the same 16 counts. Their sum equals `shots`. The integrity script reconstructs all 1,907 histograms from 2,431,000 individual outcomes before analysis. The included records are the acquisitions needed for the paper and their associated controls. The broader laboratory archive contains additional pilots and tests.

### Circuits

The [circuit index](../records/circuit_index.csv) maps a job to three SHA-256 keys. Look up each key in the union of [circuits.json](../records/circuits.json) and [compiled_circuits.json](../records/compiled_circuits.json). Each key identifies a unique sequence of QCIS instructions. The text uses LF line breaks and one trailing newline. Identical programs share one record. The 489 distinct submitted programs are stored in the first file.

| Index column | Source record | Meaning |
|---|---|---|
| submitted_sha256 | qcis | Submitted physical-qubit program, also indexed by circuit_sha256 in the job tables |
| mapped_sha256 | mapQcis | Program after platform mapping |
| backend_sha256 | computerQcis | Backend instruction representation returned by the platform |

The mapped CZ names G6458, G6459 and G6559 designate the pairs Q64–Q58, Q64–Q59 and Q65–Q59 in these records. The returned backend programs use the opposite RZ parameter sign convention. The check converts those labels and signs for comparison only. The stored instructions are preserved. The check establishes agreement of the digital records under these conventions. Pulse traces and processor scheduling are outside the data.

[Resource counts](../results/circuit_resources.csv) count native gates before measurement. For each gate, depth advances one layer beyond the largest current depth among its wires. This gives 6 or 8 CZ gates on original-depth final circuits in Example 1. In Example 2 each final circuit has three CZ gates and depths 14, 16 and 17 in the Z, X and Y settings.

## Example 1

| Stage | Sessions | Jobs | Shots | Purpose |
|---|---|---:|---:|---|
| initial | 1–3 | 419 | 419,000 | First search and calibration |
| initial | 4 | 104 | 68,000 | Independent measurement before retraining, calibration and control |
| retrain | 1–3 | 172 | 172,000 | Second search for stretched SrO and calibration |
| final | 1–3 | 776 | 1,336,000 | Final measurements, calibrations and controls |
| Total | | 1,471 | 1,995,000 | |

The stage names refer to the archived closed-loop search, the stretched-SrO retraining and the three four-geometry acquisitions. Each candidate is identified by stage, session, geometry and zero-based candidate number. The 95 scores and 15 selections in [training_scores.csv](../records/training_scores.csv) are comparison data. The program obtains each score from measurement histograms and the calibration for its session. The [four projected matrices](../records/projected_matrices_eV.json) correspond to the states used in the experiment. The model code independently reconstructs them from the stored VQE fits. The report compares the two matrix sets.

- The pre-retraining estimate uses the 68 jobs marked `pre_retrain_measurement` (34,000 shots). Four single-pair controls and 32 calibration jobs account for the other 34,000 shots in that session.
- The three final acquisitions include 204 jobs marked `final_measurement` (408,000 shots), 96 calibration jobs (384,000 shots), 204 folded jobs (408,000 shots) and 272 controls at other angles (136,000 shots). Only the 204 original-depth measurement jobs supply the final estimators. The calibration records define the response matrices. Folded circuits and controls do not contribute energy observations to Table 3.
- The `label_alpha` and `label_beta` columns give intended angles. The `gate_alpha` and `gate_beta` columns describe the recorded preparation. Filter [angle_discrepancies.csv](../results/angle_discrepancies.csv) to `role=final_measurement` to locate the 24 affected first-pair jobs (48,000 shots). Other rows cover 38 first-search probes, eight pre-retraining probes, 24 folded and 32 control jobs. No measurement was shifted to compensate for a gate mismatch.
- The `Z` setting measures populations. The adjacent-pair settings `left`, `odd` and `right` refer to pairs (1,2), (2,3) and (3,4) in S1. The `positive` and `negative` settings provide opposite phases for the first pair. The four one-excitation bins have integer indices 1, 2, 4 and 8. The outside fraction uses the uncorrected counts. It includes readout error and cannot isolate physical leakage.

The first independent measurement and three final runs each use 5,000 bootstrap draws. The corresponding seeds are 291137, 291161, 291172 and 291173. The replay follows the original multinomial ordering. For runs 2 and 3 it also advances the random stream through the earlier thinned shot budgets. Each draw uses a common calibration for all four geometries in one run. The interval on the final mean uses Student's t distribution with two degrees of freedom. It excludes bias shared across runs.

## Example 2

The 436 processor jobs comprise 288 training circuits, 48 final measurements, 48 earlier-angle comparisons, 12 references, eight controls and 32 calibration inputs. Every job used 1,000 shots. The 24 sequential updates use three probes of theta and five of omega for each of three sweeps and four geometries. The code compares all updates with [the original update log](../records/example2_update_log.csv) and the final parameters with [the full-precision angles](../records/example2_angles.json).

The [two-orbital model](../records/two_orbital_model.json) gives the frozen contribution, site energies, repulsions and hopping coefficients of Equation (6). Each block contains Z, X and Y measurements at the final angles. The raw calculation retains all outcomes. Its normal interval uses the sampling variance of the outcome weights. Each calibration correction separately minimises the squared response residual over nonnegative probabilities that sum to one. These two fits are a post hoc sensitivity analysis.

The 500-draw joint bootstrap uses seed 20261121. The original random stream includes 140 histograms per draw, covering both angle sets, reference measurements and calibration inputs. Each calibration is shared across geometries and the same new-angle measurements are used in both fits. Only the 48 new-angle measurement histograms supply the reported energies. The two percentile intervals condition on the locked angles and response models. Neither resampling nor the shot-budget projection captures retraining or processor drift.

The 576 rows in [simulator_training.csv](../records/simulator_training.csv) are separate local and cloud training histograms. Each simulator used 288 circuits with 1,024 or 1,000 shots per circuit, respectively. These counts do not enter the hardware totals. The reported 70.06 and 70.72 meV are noiseless evaluations at the simulator-selected angles.

## Device records and timing

[Device snapshots](../records/device_snapshots.csv) identify acquisition configurations. [Qubit](../records/device_qubits.csv) and [coupler](../records/device_couplers.csv) tables give parameter-specific updates. Gate error fields are percentages. F0 and F1 are fractions. Calibration-state assignment frequencies include preparation error. The two experiments use different configuration dates. T1 and T2 were updated earlier than the acquisitions.

The platform does not specify the time zone for its start, end and calibration labels. Only retrieval timestamps explicitly marked UTC use UTC. In Example 1, 31 of the 204 final measurement jobs have reversed timestamps. The original fields and `time_reversed` flags are retained. The analysis groups jobs by the recorded plan and task ID. It never swaps or subtracts the reversed times. Jobs in Example 2 can share a batch timestamp. Cloud jobs may wait in a queue, and the platform may recalibrate the processor at irregular intervals. The timestamps identify acquisition records and should not be used to benchmark circuit speed.

The [classical timing log](../records/classical_timing.csv) separates four fit durations from an offline projection benchmark. The sum of the four fit durations is 167.319 s. The projection calculation took 0.780 s or 1.334 s including its reference computations. These timings cannot determine end-to-end preparation time. Hashes in the timing and device tables refer to the authors' original source records. The independent [package manifest](../SHA256SUMS) covers the actual files delivered here.
