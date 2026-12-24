"""Offline replay of the two-orbital hardware experiment in Table 3 and S2.

Run with --records PATH --out PATH, optionally adding --quick for point estimates
and the raw interval only. No cloud account or hardware access is needed.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import minimize

GEOMETRIES = ("untreated_initial", "untreated_displaced", "treated_initial", "treated_displaced")
BASES = ("Z", "X", "Y")
EPOCHS = ("pre", "post")
# Left to right in each archived string: Q58, Q64, Q59, Q65.
BITS = (np.arange(16)[:, None] >> np.arange(3, -1, -1)) & 1
Z = 1 - 2 * BITS
SHOTS = 1000
SEED = 20261121
# The experiment's separate calibration analysis, converted from eV to meV.
# These limits are used for validation and the explicitly labelled quick mode.
ARCHIVED_LIMITS = {
    "pre": [-62.39814019652581, 202.6218247166139],
    "post": [-80.41671583244954, 193.31867867804203],
}


def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def check(value, target, tolerance=1e-10):
    np.testing.assert_allclose(value, target, rtol=0, atol=tolerance)


def contrast(energies):
    return float(1000 * np.dot([-1, 1, 1, -1], energies))


def weights_and_matrix(model, g):
    """Outcome weights in Z, X and Y and the fixed-spin Hamiltonian in eV."""
    t = model["t"][g]
    n0, n1, n2, n3 = BITS.T
    diagonal = (model["frozen"] + model["eps_d"]*(n0+n3) + model["eps_p"]*(n1+n2)
                + model["U_d"]*n0*n3 + model["U_p"]*n1*n2)
    hop = t / 2 * (Z[:, 0]*Z[:, 1] + Z[:, 2]*Z[:, 3])
    # Inner spin bits 00,01,10,11 imply full strings 1001,1010,0101,0110.
    matrix = np.diag(diagonal[[9, 10, 5, 6]])
    for i in range(4):
        matrix[i, i ^ 1] = matrix[i, i ^ 2] = t
    return (diagonal, hop, hop), matrix


def ideal_energy(pair, matrix):
    """Evaluate the S2 circuit in its two-electron sector."""
    theta, omega = pair
    c, s = np.cos(omega/2), np.sin(omega/2)
    rotation = np.array([[c, -s], [s, c]])
    amplitudes = np.kron(rotation, rotation) @ [np.cos(theta/2), 0, 0, np.sin(theta/2)]
    return float(amplitudes @ matrix @ amplitudes)


def periodic_minimum(angles, values, degree):
    harmonics = np.arange(-degree, degree + 1)[:, None]
    coefficients = np.exp(-1j * harmonics * angles) @ values / len(angles)
    grid = np.linspace(-np.pi, np.pi, 4096, endpoint=False)
    curve = (coefficients @ np.exp(1j * harmonics * grid)).real
    return grid[np.argmin(curve)]


def load_jobs(records):
    circuits = json.loads((records / "circuits.json").read_bytes())
    with (records / "example2_jobs.csv").open(encoding="utf-8", newline="") as source:
        rows = list(csv.DictReader(source))
    if len(rows) != 436 or len({r["job_id"] for r in rows}) != 436:
        raise ValueError("Expected 436 distinct job IDs.")
    counts, settings = {}, {}
    for row in rows:
        label = row["circuit"]
        key = row["circuit_sha256"]
        code = circuits[key]
        if hashlib.sha256(code.encode()).hexdigest() != key:
            raise ValueError("Circuit digest mismatch for " + label)
        c = np.array([int(row[f"n{i:04b}"]) for i in range(16)])
        if c.min() < 0 or c.sum() != SHOTS or int(row["shots"]) != SHOTS or label in counts:
            raise ValueError("Invalid measurement record for " + label)
        counts[label] = c
        if row["theta"]:
            pair = np.array([float(row["theta"]), float(row["omega"])])
            settings[label] = pair
            # Verify all three parameter rotations against the submitted gates.
            lines = code.splitlines()
            rotations = [float(lines[i].split()[-1]) for i in range(1, len(lines)-1)
                         if lines[i].startswith("RZ ") and lines[i-1].startswith("X2P ")
                         and lines[i+1].startswith("X2M ")]
            check(rotations, (pair[[0, 1, 1]] + np.pi) % (2*np.pi) - np.pi)
    return counts, settings


def response(counts, epoch):
    return np.column_stack([counts[f"spam_{epoch}_{i:04b}"] / SHOTS for i in range(16)])


def energy_and_variance(counts, prefix, weights):
    energy = variance = 0.0
    for basis, w in zip(BASES, weights):
        p = counts[prefix + "_" + basis] / SHOTS
        mean = p @ w
        energy += mean
        variance += p @ (w - mean)**2 / (SHOTS - 1)
    return energy, variance


def train(weights, matrices, counts=None, settings=None):
    params = {g: np.array([np.pi, 0.0]) for g in GEOMETRIES}
    updates = []
    for sweep in range(3):
        for axis in (0, 1):
            degree = axis + 1
            angles = np.linspace(-np.pi, np.pi, 2*degree + 1, endpoint=False)
            for g in GEOMETRIES:
                values = []
                for j, angle in enumerate(angles):
                    trial = params[g].copy()
                    trial[axis] = angle
                    if counts is None:
                        energy = ideal_energy(trial, matrices[g])
                    else:
                        prefix = f"train_s{sweep}_a{axis}_{g}_j{j}"
                        for basis in BASES:
                            check(settings[prefix + "_" + basis], trial)
                        energy, _ = energy_and_variance(counts, prefix, weights[g])
                    values.append(energy)
                params[g][axis] = periodic_minimum(angles, values, degree)
                updates.append(dict(geometry=g, sweep=sweep, axis=axis,
                                    theta=params[g][0], omega=params[g][1],
                                    ideal_at_update_eV=ideal_energy(params[g], matrices[g]),
                                    exact_ground_eV=np.linalg.eigvalsh(matrices[g])[0]))
    return params, updates


def constrained_fit(a, observed):
    """Original simplex fit for all 16 outcomes, including wrong occupations."""
    def objective(p):
        residual = a @ p - observed
        return float(residual @ residual), 2 * a.T @ residual
    fit = minimize(objective, observed, method="SLSQP", jac=True, bounds=[(0, 1)]*16,
                   constraints=[dict(type="eq", fun=lambda p: p.sum()-1,
                                     jac=lambda p: np.ones(16))],
                   options={"ftol": 1e-12, "maxiter": 200})
    if not fit.success or abs(fit.x.sum()-1) > 1e-7 or fit.x.min() < -1e-8:
        raise RuntimeError("Constrained fit failed: " + fit.message)
    return fit.x


def corrected(counts, epoch, weights):
    a = response(counts, epoch)
    energies = []
    for g in GEOMETRIES:
        blocks = []
        for b in range(4):
            value = 0.0
            for basis, w in zip(BASES, weights[g]):
                p = constrained_fit(a, counts[f"eval_b{b}_{g}_new_{basis}"] / SHOTS)
                value += p @ w
            blocks.append(value)
        energies.append(float(np.mean(blocks)))
    return energies


def bootstrap(counts, weights):
    # Preserve the original order of all 140 histograms in the random stream.
    # Only the new-angle terms enter the two contrasts reported in Table 3.
    labels = [f"eval_b{b}_{g}_{variant}_{basis}" for b in range(4)
              for g in GEOMETRIES for variant in ("old", "new") for basis in BASES]
    labels += [f"eval_b{b}_reference_{basis}" for b in range(4) for basis in BASES]
    labels += [f"spam_{epoch}_{i:04b}" for epoch in EPOCHS for i in range(16)]
    probs = {label: counts[label] / SHOTS for label in labels}
    rng = np.random.default_rng(SEED)
    draws = {epoch: [] for epoch in EPOCHS}
    for rep in range(500):
        # Each calibration draw is shared across geometries. Both corrections
        # use the same measurement draw. Trained angles remain fixed.
        sampled = {label: rng.multinomial(SHOTS, p) for label, p in probs.items()}
        for epoch in EPOCHS:
            draws[epoch].append(contrast(corrected(sampled, epoch, weights)))
        if (rep+1) % 100 == 0:
            print(f"Example 2 bootstrap {rep+1}/500", flush=True)
    limits = {epoch: np.quantile(draws[epoch], [0.025, 0.975]).tolist() for epoch in EPOCHS}
    for epoch in EPOCHS:
        check(limits[epoch], ARCHIVED_LIMITS[epoch], 1e-5)
    return limits


def main(records, out, quick):
    if out.resolve().is_relative_to(records.resolve()):
        raise ValueError("Write results outside the input directory.")
    out.mkdir(parents=True, exist_ok=True)
    model = json.loads((records / "two_orbital_model.json").read_bytes())
    locked = json.loads((records / "example2_angles.json").read_bytes())
    counts, settings = load_jobs(records)
    weights, matrices = {}, {}
    for g in GEOMETRIES:
        weights[g], matrices[g] = weights_and_matrix(model, g)
    params, updates = train(weights, matrices, counts, settings)
    grid, _ = train(weights, matrices)
    write_rows(out / "example2_updates.csv", updates)
    raw, variance = [], 0.0
    for g in GEOMETRIES:
        check(params[g], locked[g])
        blocks = []
        for b in range(4):
            prefix = f"eval_b{b}_{g}_new"
            for basis in BASES:
                check(settings[prefix + "_" + basis], params[g])
            value, var = energy_and_variance(counts, prefix, weights[g])
            blocks.append(value)
            variance += var / 16
        raw.append(float(np.mean(blocks)))
    energies = dict(exact=[float(np.linalg.eigvalsh(matrices[g])[0]) for g in GEOMETRIES],
                    ideal=[ideal_energy(params[g], matrices[g]) for g in GEOMETRIES],
                    raw=raw, pre=corrected(counts, "pre", weights),
                    post=corrected(counts, "post", weights))
    rows = [dict(geometry=g, **{key+"_eV": e[i] for key, e in energies.items()})
            for i, g in enumerate(GEOMETRIES)]
    write_rows(out / "example2_energies.csv", rows)
    point = {key: contrast(e) for key, e in energies.items()}
    point["ideal_grid"] = contrast([ideal_energy(grid[g], matrices[g]) for g in GEOMETRIES])
    check([point[k] for k in ("exact", "ideal", "raw", "pre", "post", "ideal_grid")],
          [70.432924, 51.416082, 45.210729, 75.927393, 66.530902, 70.432825], 1e-6)
    se = float(1000*np.sqrt(variance))
    raw_limits = [point["raw"]-1.96*se, point["raw"]+1.96*se]
    check(raw_limits, [-79.826, 170.247], 0.0005)
    limits = ARCHIVED_LIMITS.copy() if quick else bootstrap(counts, weights)
    limits["raw"] = raw_limits
    source = "archived_calibrated_limits" if quick else "joint_bootstrap_500"
    intervals = [dict(method=key, estimate_meV=point[key], low95_meV=limits[key][0],
                      high95_meV=limits[key][1],
                      interval_source="normal_from_counts" if key=="raw" else source)
                 for key in ("raw", "pre", "post")]
    write_rows(out / "example2_intervals.csv", intervals)
    a, b = [response(counts, epoch) for epoch in EPOCHS]
    assignment = [float(np.sum((a+b)/2*(BITS[:,q,None] == BITS[None,:,q]))/16)
                  for q in range(4)]
    summary = dict(contrasts_meV=point, raw_se_meV=se, raw_interval_meV=raw_limits,
                   final_shots=48000, estimated_shots_at_13_16_meV=48000*(se/13.16)**2,
                   updates=len(updates), calibration_mean_total_variation=float(
                       np.mean(np.abs(a-b).sum(axis=0)/2)),
                   assignment_by_qubit=dict(zip(("Q58","Q64","Q59","Q65"), assignment)),
                   calibrated_interval_source=source, bootstrap_draws=0 if quick else 500,
                   bootstrap_seed=None if quick else SEED)
    (out / "example2_summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    print("Example 2 contrasts (meV)", point)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--quick", action="store_true", help="Use the archived calibrated limits")
    args = parser.parse_args()
    main(args.records, args.out, args.quick)
