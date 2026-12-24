"""Recompute the 204 endpoint measurements and the three-session Student interval. Called by example1/run.py."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

GEOMETRIES = ("untreated_IS", "untreated_TS", "treated_IS", "treated_TS")
CONTRAST = np.array([-1, 1, 1, -1])
RAILS = [1, 2, 4, 8]


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def accepted_counts(rows):
    observed = np.sum([r["counts"] for r in rows], axis=0)
    total = sum(r["shots"] for r in rows)
    assert observed.shape == (16,) and observed.sum() == total
    outside = total - int(observed[RAILS].sum())
    return {"outside": outside, "shots": total, "fraction": outside / total}


def response(rows):
    matrices = []
    for epoch in ("pre", "post"):
        subset = sorted([r for r in rows if r["epoch"] == epoch], key=lambda r: r["truth"])
        assert [r["truth"] for r in subset] == list(range(16))
        matrices.append(np.array([np.array(r["counts"]) / r["shots"] for r in subset]).T)
    return (matrices[0] + matrices[1]) / 2


def corrected_probabilities(rows, response_matrix):
    counts = np.sum([r["counts"] for r in rows], axis=0)
    corrected = np.linalg.solve(response_matrix, counts / counts.sum())[RAILS]
    if corrected.sum() <= 0:
        raise ValueError("Code-sector normalization is undefined")
    return corrected / corrected.sum()


def measured_energy(matrix, counts, response_matrix, signed_left):
    probabilities = {}
    for basis in {r["basis"] for r in counts}:
        rows = [r for r in counts if r["basis"] == basis]
        assert len(rows) == 4 and len({r["block"] for r in rows}) == 4
        probabilities[basis] = corrected_probabilities(rows, response_matrix)
    def coherence(basis, rail):
        p = probabilities[basis]
        return p[rail] - p[rail + 1]
    if signed_left:
        c12 = (coherence("positive", 0) - coherence("negative", 0)) / 2
    else:
        c12 = coherence("left", 0)
    c23, c34 = coherence("odd", 1), coherence("right", 2)
    z = probabilities["Z"]
    tail = sum(z[1:])
    if min(z[0], tail) <= 0:
        raise ValueError("Non-positive reference or tail population")
    m11 = matrix[0, 0]
    m12 = matrix[0, 1] * c12 / (2 * np.sqrt(z[0] * tail))
    m22 = (np.dot(np.diag(matrix)[1:], z[1:]) + matrix[1, 2] * c23 + matrix[2, 3] * c34) / tail
    return float(np.linalg.eigvalsh([[m11, m12], [m12, m22]])[0])


def ideal_energy(matrix, angles):
    alpha, beta = angles
    tail = np.array([np.cos(alpha), np.sin(alpha)*np.cos(beta), np.sin(alpha)*np.sin(beta)])
    small = [[matrix[0, 0], matrix[0, 1:] @ tail],
             [tail @ matrix[1:, 0], tail @ matrix[1:, 1:] @ tail]]
    return float(np.linalg.eigvalsh(small)[0])


def analyze(root, models_dir, jobs_path=None):
    models = load(models_dir / "projected_from_vqe.json")
    matrices = [np.array(models[key]["matrix_eV"]) for key in GEOMETRIES]
    directory = root / "runs/four_geometry_all_zne"
    job_rows = []
    sessions = []
    for number in (1, 2, 3):
        folder = directory / f"session{number}"
        source = folder / "hardware/counts.json"
        verification = load(folder / "verified.json")
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        records = load(source)
        raw = records["records"]
        assert all(len(r["counts"]) == 16 and sum(r["counts"]) == r["shots"] for r in raw)
        assert records["machine"] == "gd_qc1" and records["complete"]
        assert len({r["job_id"] for r in raw}) == len(raw)
        matrix = response(raw)
        bit_indices = np.arange(16)
        assignment = {
            f"Q{wire}": float(sum(matrix[(((bit_indices >> bit) & 1) == ((truth >> bit) & 1)), truth].sum()
                                     for truth in range(16)) / 16)
            for bit, wire in enumerate(records["physical_lsb_first"])
        }
        probes = [r for r in raw if r.get("role", "endpoint") == "endpoint" and r.get("fold") == 1]
        assert len(probes) == 68 and sum(r["shots"] for r in probes) == 136000
        z_probes = [r for r in probes if r["basis"] == "Z"]
        energies = []
        for key, model in zip(GEOMETRIES, matrices):
            group = [r for r in probes if r["geometry"] == key]
            energies.append(measured_energy(model, group, matrix, key == "treated_TS"))
        contrast = float(1000 * CONTRAST @ energies)
        results = load((directory if number == 1 else folder) / "result.json")
        archived = results["formal"] if number == 1 else results["endpoint"]["8000"]["candidate"]
        np.testing.assert_allclose(energies, [archived[key + "_native_eV"]["value"] for key in GEOMETRIES],
                                   atol=1e-10, rtol=0)
        np.testing.assert_allclose(contrast, archived["native_D"]["value"], atol=1e-8, rtol=0)
        ideal = [ideal_energy(m, records["angles"][k]) for k, m in zip(GEOMETRIES, matrices)]
        sessions.append({"session": number, "from_utc": min(r["timestamp_utc"] for r in raw),
                         "through_utc": max(r["timestamp_utc"] for r in raw),
                         "device_calibrationTime_as_exported": verification["calibrationTime"],
                         "raw_file_digest_matches_original_receipt": verification["counts_sha256"] == digest,
                         "lock_angles_rad": records["angles"], "raw_archive_records": len(raw),
                         "raw_archive_shots": sum(r["shots"] for r in raw),
                         "empirical_marginal_assignment_correct_probability": assignment,
                         "native_endpoint_energy_eV": dict(zip(GEOMETRIES, energies)),
                         "native_contrast_meV": contrast, "locked_ideal_energy_eV": dict(zip(GEOMETRIES, ideal)),
                         "locked_ideal_contrast_meV": float(1000 * CONTRAST @ ideal),
                         "archived_native_contrast_shot_CI95_meV": archived["native_D"]["ci95"],
                         "raw_outside_unary_Z": accepted_counts(z_probes),
                         "raw_outside_unary_all_settings": accepted_counts(probes)})
        for r in raw:
            job_rows.append([number, r["id"], r["job_id"], r["timestamp_utc"], r.get("fold", ""),
                             r.get("role", "calibration" if r["basis"]=="cal" else "endpoint"), r["basis"], r["shots"]])
    assert len({r[2] for r in job_rows}) == len(job_rows)
    if jobs_path:
        with jobs_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["session","record","job_id","timestamp_utc","fold","role","basis","shots"])
            writer.writerows(job_rows)
    points = np.array([r["native_contrast_meV"] for r in sessions])
    half_width = t.ppf(0.975, 2) * np.std(points, ddof=1) / np.sqrt(3)
    first = load(root.parent / "training/runs/mainline_closed_loop/session4/result.json")
    before = {key: first["scores"][key][0]["energy_eV"] for key in GEOMETRIES}
    pooled = {}
    for field in ("raw_outside_unary_Z", "raw_outside_unary_all_settings"):
        outside = sum(s[field]["outside"] for s in sessions)
        shots = sum(s[field]["shots"] for s in sessions)
        pooled[field] = {"outside": outside, "shots": shots, "fraction": outside/shots}
    return {"sessions": sessions, "pooled_raw_fractions": pooled, "first_locked_angles_rad": first["angles"],
            "pre_retraining_energies_eV_archived": before,
            "pre_retraining_contrast_meV": float(1000 * CONTRAST @ list(before.values())),
            "mean_native_contrast_meV": float(points.mean()),
            "two_sided_t_interval_meV": [points.mean() - half_width, points.mean() + half_width],
            "units": "Energies eV; contrasts meV. Shot intervals copied from archived per-session bootstrap."}
