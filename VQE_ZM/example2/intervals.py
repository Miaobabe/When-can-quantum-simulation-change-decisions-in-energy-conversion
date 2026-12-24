"""Replay the original 500-draw conditional bootstrap of both calibrations."""
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np
import scipy

sys.path.insert(0, str(Path(__file__).resolve().parent / "original_code_and_data"))
from coovqe.core import NAMES, BASES
from coovqe.io import read_json, DATA
from coovqe.correction_metrics import corrected_metrics


def matrix(counts, epoch):
    columns = [counts[f"spam_{epoch}_{i:04b}"] for i in range(16)]
    return np.column_stack([c / c.sum() for c in columns])


def metrics(counts, epoch, ideals):
    out = corrected_metrics(counts, matrix(counts, epoch))
    for stage in ("old", "new"):
        out[f"{stage}_mean_residual"] = np.mean([out[f"{stage}_{g}"] - ideals[stage][g] for g in NAMES])
    return out


def replay(all_counts, ideals, out):
    if np.__version__ != "2.5.0" or scipy.__version__ != "1.17.1":
        raise RuntimeError("Use NumPy 2.5.0 and SciPy 1.17.1 for the archived bootstrap stream.")
    labels = [f"eval_b{b}_{g}_{stage}_{basis}" for b in range(4)
              for g in NAMES for stage in ("old", "new") for basis in BASES]
    labels += [f"eval_b{b}_reference_{basis}" for b in range(4) for basis in BASES]
    labels += [f"spam_{stage}_{i:04b}" for stage in ("pre", "post") for i in range(16)]
    counts = {key: all_counts[key] for key in labels}
    rng = np.random.default_rng(20261121)
    digest = hashlib.sha256()
    reps = {"pre": [], "post": []}
    for _ in range(500):
        sampled = {k: rng.multinomial(int(c.sum()), c/c.sum()) for k, c in counts.items()}
        digest.update(np.array(list(sampled.values()), dtype="<i4").tobytes())
        for epoch in reps:
            reps[epoch].append(metrics(sampled, epoch, ideals))

    expected = read_json(DATA / "reference/endpoint.json")["corrected_metrics"]
    diffs = []
    intervals = {}
    with (out / "bootstrap.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["calibration", "metric", "lower_95_meV", "upper_95_meV"])
        for row in expected:
            epoch, key = row["calibration"], row["metric"]
            ends = np.quantile([d[key] for d in reps[epoch]], [.025, .975])*1000
            target = [row["bootstrap95_low_eV"]*1000, row["bootstrap95_high_eV"]*1000]
            diffs.extend(abs(ends-target))
            w.writerow([epoch, key, *ends])
            if key == "new_contrast":
                intervals[epoch] = ends.tolist()
    if len(diffs) != 68 or max(diffs) > 1e-5:
        raise ValueError("Recomputed bootstrap endpoints differ from archive.")
    return dict(draws=500, seed=20261121, resampled_int32le_sha256=digest.hexdigest(),
                checked_endpoints=len(diffs), max_abs_gap_meV=float(max(diffs)),
                contrast_intervals_meV=intervals)
