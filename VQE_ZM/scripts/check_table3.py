"""Check every energy, hopping and energy contrast printed in r34 Table 3.

Use Python 3 with NumPy and SciPy. No online jobs or files are changed.
The printed references below are used only after the calculations.
"""
import argparse
import csv
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np


NAMES = ("Bare", "Bare stretched", "SrO", "SrO stretched")
FIRST = ("starting_state", "two_states", "four_states", "exact",
         "nominal_without_noise", "measured")
SECOND = ("hopping", "exact", "angles_found", "raw", "pre", "post")
SIGNS = np.array([-1., 1., 1., -1.])
# From r34, p.14, Table 3. Energies and hoppings in eV.
PRINTED_1 = np.array([
    [-23.525767, -23.526248, -23.526275, -23.526280, -23.526270, -23.525933],
    [-22.912637, -22.913325, -22.913387, -22.913395, -22.913370, -22.912875],
    [-23.477949, -23.478586, -23.478641, -23.478648, -23.478586, -23.478259],
    [-22.924972, -22.926708, -22.926877, -22.926911, -22.926838, -22.925967],
])
PRINTED_2 = np.array([
    [1.475129, -17.960382, -17.933165, -16.650242, -17.097644, -17.087560],
    [0.794643, -17.031490, -17.023779, -16.074793, -16.385614, -16.399852],
    [1.403411, -17.852493, -17.837823, -16.528087, -16.941116, -16.936339],
    [0.761990, -16.994034, -16.979852, -15.997849, -16.305013, -16.315163],
])
D1 = [60.152, 61.045, 61.124, 61.148, 61.152, 60.767]
D2 = [None, 70.433, 51.416, 45.2, 75.9, 66.5]


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


@lru_cache(maxsize=128)
def qcis_probabilities(qcis, wires):
    """Simulate the archived four-qubit QCIS gates in physical LSB order."""
    labels = [f"Q{wire}" for wire in wires]
    masks = {label: 1 << i for i, label in enumerate(labels)}
    idx = np.arange(16)
    state = np.zeros(16, complex)
    state[0] = 1.
    measured = []
    for line in qcis.strip().splitlines():
        op, wire, *args = line.split()
        mask = masks[wire]
        if op == "M":
            measured.append(wire)
            continue
        if measured:
            raise ValueError("Unexpected gate after readout")
        on = (idx & mask) != 0
        if op == "RZ":
            state[on] *= np.exp(1j * float(args[0]))
        elif op == "CZ":
            state[on & ((idx & masks[args[0]]) != 0)] *= -1
        elif op in ("X2P", "X2M"):
            phase = -1j if op == "X2P" else 1j
            state = (state + phase * state[idx ^ mask]) / np.sqrt(2.)
        else:
            raise ValueError("Unknown QCIS operation " + op)
    if measured != labels[::-1]:
        raise ValueError("Unexpected QCIS measurement order")
    probs = np.abs(state)**2
    np.testing.assert_allclose(probs.sum(), 1., atol=1e-12, rtol=0)
    return probs


def first_example(root, replay, models_dir):
    data = root / "example1"
    results = replay.analyze(data, models_dir)["sessions"]
    models = read(models_dir / "projected_from_vqe.json")
    full = read(models_dir / "reference_ci.json")
    rows, qcis_runs = [], []
    for run in (1, 2, 3):
        doc = read(data / f"runs/four_geometry_all_zne/session{run}/hardware/counts.json")
        wires = tuple(doc["physical_lsb_first"])
        settings = [r for r in doc["records"] if r.get("role", "endpoint") == "endpoint" and r.get("fold") == 1]
        ideal = []
        for name in replay.GEOMETRIES:
            # Use exact outcome probabilities in the same estimator as the hardware.
            probes = [dict(r, counts=qcis_probabilities(r["qcis"], wires)) for r in settings
                      if r["geometry"] == name]
            matrix = np.array(models[name]["matrix_eV"])
            energy = replay.measured_energy(matrix, probes, np.eye(16), name == "treated_TS")
            ideal.append(energy)
        qcis_runs.append(ideal)
    for name in replay.GEOMETRIES:
        matrix = np.array(models[name]["matrix_eV"])
        projected = [np.linalg.eigvalsh(matrix[:n, :n])[0] for n in (1, 2, 4)]
        nominal = [r["locked_ideal_energy_eV"][name] for r in results]
        observed = [r["native_endpoint_energy_eV"][name] for r in results]
        rows.append([*projected, full[name]["casci_eV"], np.mean(nominal), np.mean(observed)])
    energies = np.array(rows)
    qcis = np.mean(qcis_runs, axis=0)
    np.testing.assert_allclose(qcis[:3], energies[:3, 4], atol=1e-10, rtol=0)
    return energies, qcis


def second_example(root, core, response_fit):
    folder = root / "example2/original_code_and_data/data/hardware"
    angles = read(folder / "locked_params.json")
    def frequency(key):
        row = read(folder / "measurements" / key / "record.json")
        counts = np.asarray(row["counts"], float)
        if counts.shape != (16,) or np.any(counts < 0) or counts.sum() != row["shots"]:
            raise ValueError("Invalid histogram " + key)
        return counts / row["shots"]
    response = [np.column_stack([frequency(f"spam_{stage}_{i:04b}") for i in range(16)])
                for stage in ("pre", "post")]
    rows = []
    for name in ("untreated_initial", "untreated_displaced", "treated_initial", "treated_displaced"):
        hopping = core.MODEL["t"][name]
        averages = np.zeros(3)
        for block in range(4):
            for basis, weights in zip(core.BASES, core.weights(hopping)):
                p = frequency(f"eval_b{block}_{name}_new_{basis}")
                averages[0] += (weights @ p) / 4
                for i, matrix in enumerate(response, start=1):
                    averages[i] += (weights @ response_fit(matrix, p)) / 4
        rows.append([hopping, core.casci(hopping), core.ideal_energy(angles[name], hopping), *averages])
    return np.asarray(rows)


def check(rows, example, geometry, column, value, printed, unit, digits):
    delta = float(value - printed)
    match = abs(delta) <= 0.5 * 10**(-digits) + 1e-12
    rows.append([example, geometry, column, unit, f"{value:.12f}", f"{printed:.{digits}f}",
                 f"{delta:.12f}", "pass" if match else "review"])


def run(root, output, models_dir):
    sys.path.insert(0, str(root / "example1"))
    sys.path.insert(0, str(root / "example2/original_code_and_data"))
    import replay_example1 as replay
    from coovqe import core
    from coovqe.readout import response_fit
    first, qcis = first_example(root, replay, models_dir)
    second = second_example(root, core, response_fit)
    checks = []
    for number, cols, energies, printed, expected in (
        (1, FIRST, first, PRINTED_1, D1), (2, SECOND, second, PRINTED_2, D2)
    ):
        print(f"Example {number} | " + " | ".join(cols))
        for label, row, reference in zip(NAMES, energies, printed):
            print(f"{label} (eV) | " + " | ".join(f"{v:.9f}" for v in row))
            for column, value, target in zip(cols, row, reference):
                check(checks, number, label, column, value, target, "eV", 6)
        contrasts = 1000 * SIGNS @ energies
        print("Difference (meV) | " + " | ".join(
            f"{v:.9f}" if ref is not None else "n/a" for v, ref in zip(contrasts, expected)))
        for j, (value, target) in enumerate(zip(contrasts, expected)):
            if target is not None:
                digits = 1 if number == 2 and j >= 3 else 3
                check(checks, number, "Difference", cols[j], value, target, "meV", digits)
    print("Example 1 additional control: exact simulation of the stored circuits,")
    print("with the mixed-setting estimator. This is separate from Table 3's nominal-angle column.")
    qcis_column = "archived_qcis_without_noise"
    for label, value in zip(NAMES, qcis):
        print(f"{label}: {value:.9f} eV")
        checks.append([1, label, qcis_column, "eV", f"{value:.12f}", "", "", "control"])
    contrast = 1000 * SIGNS @ qcis
    print(f"QCIS-based difference: {contrast:.9f} meV")
    checks.append([1, "Difference", qcis_column, "meV", f"{contrast:.12f}", "", "", "control"])
    if sum(row[-1] != "control" for row in checks) != 59:
        raise ValueError("Unexpected Table 3 coverage")
    if output:
        with output.open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["example", "row", "column", "unit", "computed", "printed_r34",
                             "computed_minus_printed", "check"])
            writer.writerows(checks)
    mismatches = [row for row in checks if row[-1] == "review"]
    if mismatches:
        raise ValueError(f"Outside the printed rounding tolerance: {mismatches}")
    print(f"All {sum(r[-1] == 'pass' for r in checks)} printed point values match at displayed precision.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, help="Optional CSV comparison")
    parser.add_argument("--models", type=Path, required=True)
    args = parser.parse_args()
    run(args.root.resolve(), args.output, args.models.resolve())
