"""Resample each native endpoint and calibration histogram, with shared calibration within a session. Called by example1/run.py."""
import json
from pathlib import Path

import numpy as np
from replay_example1 import CONTRAST, GEOMETRIES, RAILS, load


def groups_and_probabilities(records):
    """Index the calibration circuits and group four matching endpoint blocks per setting."""
    calibration = []
    retained = [r for r in records if r["basis"] == "cal" or
                (r.get("fold") == 1 and r.get("role", "endpoint") == "endpoint")]
    for epoch in ("pre", "post"):
        by_truth = {r["truth"]: i for i, r in enumerate(retained)
                    if r["basis"] == "cal" and r["epoch"] == epoch}
        assert len(by_truth) == 16
        calibration.append([by_truth[i] for i in range(16)])
    groups = {}
    for i, row in enumerate(retained):
        if row["basis"] != "cal":
            groups.setdefault((row["geometry"], row["basis"]), []).append(i)
    assert len(groups) == 17
    for indices in groups.values():
        assert len(indices) == 4 and len({retained[i]["block"] for i in indices}) == 4
    histograms = np.asarray([r["counts"] for r in retained], dtype=int)
    shots = np.asarray([r["shots"] for r in retained], dtype=int)
    assert np.all(histograms.sum(axis=1) == shots)
    return calibration, groups, histograms, shots


def contrasts(counts, shots, calibration, groups, matrices):
    """Vectorized over bootstrap draws; columns of each response are true states."""
    cal_pre, cal_post = calibration
    response = ((counts[:, cal_pre] / shots[cal_pre, None]
                 + counts[:, cal_post] / shots[cal_post, None]) / 2).swapaxes(1, 2)
    measured = np.stack([counts[:, indices].sum(axis=1) / shots[indices].sum()
                         for indices in groups.values()], axis=-1)
    corrected = np.linalg.solve(response, measured)[:, RAILS, :].swapaxes(1, 2)
    sector = corrected.sum(axis=-1)
    valid = np.all(sector > 0, axis=1)
    normalized = corrected / sector[..., None]
    p = dict(zip(groups, normalized.swapaxes(0, 1)))

    energies = []
    for geom, matrix in zip(GEOMETRIES, matrices):
        z = p[geom, "Z"]
        tail = z[:, 1:].sum(axis=1)
        reference = z[:, 0]
        def difference(basis, index):
            return p[geom, basis][:, index] - p[geom, basis][:, index + 1]
        if geom == "treated_TS":
            c12 = (difference("positive", 0) - difference("negative", 0)) / 2
        else:
            c12 = difference("left", 0)
        c23 = difference("odd", 1)
        c34 = difference("right", 2)
        coupling = matrix[0, 1] * c12 / (2 * np.sqrt(reference * tail))
        gap = (z[:, 1:] @ (np.diag(matrix)[1:] - matrix[0, 0])
               + matrix[1, 2] * c23 + matrix[2, 3] * c34) / tail
        valid &= (reference >= .15) & (tail >= .15) & (gap > 0)
        energies.append(matrix[0, 0] - 2 * coupling**2 / (gap + np.hypot(gap, 2 * coupling)))
    return 1000 * (CONTRAST @ np.stack(energies)), valid


def bootstrap(root, models_dir, replicates, seed):
    models = load(models_dir / "projected_from_vqe.json")
    matrices = [np.array(models[key]["matrix_eV"]) for key in GEOMETRIES]
    directory = root / "runs/four_geometry_all_zne"
    results = []
    rng = np.random.default_rng(seed)
    for session in (1, 2, 3):
        folder = directory / f"session{session}"
        data = load(folder / "hardware/counts.json")
        calibration, groups, histograms, shots = groups_and_probabilities(data["records"])
        pvals = histograms / shots[:, None]
        point, ok = contrasts(histograms[None, ...], shots, calibration, groups, matrices)
        assert ok[0]
        draws = []
        for start in range(0, replicates, 100):
            batch = min(100, replicates - start)
            sampled = np.stack([rng.multinomial(int(n), p, size=batch) for n, p in zip(shots, pvals)], axis=1)
            contrast, valid = contrasts(sampled, shots, calibration, groups, matrices)
            draws.extend(contrast[valid].tolist())
        if len(draws) < .95 * replicates:
            raise ValueError("Too many draws outside the native estimator's population domain")
        archived = load((directory if session == 1 else folder) / "result.json")
        original = (archived["formal"] if session == 1 else archived["endpoint"]["8000"]["candidate"])["native_D"]
        if not np.isclose(point[0], original["value"], rtol=0, atol=1e-8):
            raise ValueError("Point estimate differs from the archive")
        quantiles = np.quantile(draws, [.025, .975])
        results.append({"session": session, "native_contrast_meV": point[0], "valid_draws": len(draws),
                        "independent_percentile_95_meV": quantiles.tolist(),
                        "archive_percentile_95_meV": original["ci95"],
                        "independent_minus_archive_endpoints_meV": (quantiles - original["ci95"]).tolist()})
    return {"replicates_per_session": replicates, "seed_of_independent_check": seed,
            "rng_class": type(rng.bit_generator).__name__, "sessions": results}
