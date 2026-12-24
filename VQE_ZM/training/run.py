"""Offline replay of the two angle searches in example 1 from recorded scores.

The input files preserve the authors' angular grids, hardware scores and choices.
No missing observations are simulated. A model supplies noiseless checks only.
"""
import argparse
import csv
import itertools
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
GEOMETRIES = ("untreated_IS", "untreated_TS", "treated_IS", "treated_TS")
TARGET = "treated_TS"
SEARCHES = (
    ("initial", "mainline_closed_loop", GEOMETRIES),
    ("retraining", "treated_ts_holdout_confirmation/retrain", (TARGET,)),
)


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def csv_export(file, rows):
    with file.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def check(value, reference, name, tol=1.e-12):
    np.testing.assert_allclose(value, reference, rtol=0, atol=tol, err_msg=name)


def candidates(round_number, previous):
    """Generate the grids along the observed paths. Angles are in radians."""
    if round_number == 1:
        return list(itertools.product((0.20, 0.52, 0.84), (0.18, 0.46, 0.74)))
    a, b = previous
    da, db = {2: (0.15, 0.15), 3: (0.06, 0.08)}[round_number]
    return [(a, b), (max(0., a-da), b), (a+da, b), (a, b-db), (a, b+db)]


def ideal(K, angles):
    """Equation (5) evaluated at the nominal angle pair, in eV."""
    a, b = angles
    tau = np.array([np.cos(a), np.sin(a)*np.cos(b), np.sin(a)*np.sin(b)])
    basis = np.zeros((4, 2))
    basis[0, 0] = 1.
    basis[1:, 1] = tau
    return float(np.linalg.eigvalsh(basis.T @ K @ basis)[0])


def contrast(energies):
    bare, bare_stretched, coated, coated_stretched = energies
    return float(1000 * ((bare_stretched-bare) - (coated_stretched-coated)))


def replay(models, out):
    matrices = {g: np.array(read_model["matrix_eV"], dtype=float)
                for g, read_model in read(models).items() if g in GEOMETRIES}
    for g in GEOMETRIES:
        K = matrices[g]
        if K.shape != (4, 4) or not np.isfinite(K).all():
            raise ValueError(f"Invalid projected matrix for {g}")
        check(K, K.T, g)
    ground = {g: float(np.linalg.eigvalsh(matrices[g])[0]) for g in GEOMETRIES}
    summary = {
        "scope": "Archived score replay, without per-circuit training or early endpoint histograms.",
        "four_state_ground_contrast_meV": contrast([ground[g] for g in GEOMETRIES]),
        "geometry_order": list(GEOMETRIES),
        "searches": {},
    }
    scored, rounds, endpoints, provenance = [], [], [], []
    selected = {}
    for phase, folder, active in SEARCHES:
        work = ROOT / "runs" / folder
        phase_size = 0
        for step in range(1, 5):
            source = work / f"session{step}" / "result.json"
            record = read(source)
            provenance.append({
                "search": phase, "session": step,
                "role": "selection" if step <= 3 else "early endpoint",
                "source": source.relative_to(ROOT).as_posix(),
                "counts_sha256_in_source": record["counts_sha256"],
                "counts_available": "no",
            })
            if step == 4:
                break
            if set(record["scores"]) != set(active):
                raise ValueError(f"Unexpected scored geometries in {source}")
            for g in active:
                grid = candidates(step, selected.get(g))
                entries = record["scores"][g]
                check([e["angles"] for e in entries], grid, f"{phase} {step} {g} grid")
                scores = np.array([e["energy_eV"] for e in entries], dtype=float)
                if not np.isfinite(scores).all():
                    raise ValueError(f"Invalid score in {source}")
                ranking = np.argsort(scores, kind="stable")
                best = int(ranking[0])
                selected[g] = entries[best]["angles"]
                for idx, e in enumerate(entries):
                    scored.append({
                        "search": phase, "round": step, "geometry": g, "candidate": idx+1,
                        "alpha_rad": e["angles"][0], "beta_rad": e["angles"][1],
                        "archived_hardware_score_eV": e["energy_eV"],
                        "nominal_ideal_eV": ideal(matrices[g], e["angles"]),
                        "selected": int(idx == best),
                    })
                phase_size += len(entries)
                rounds.append({
                    "search": phase, "round": step, "geometry": g, "grid_size": len(grid),
                    "winner": best+1, "alpha_rad": selected[g][0], "beta_rad": selected[g][1],
                    "winning_score_eV": scores[best],
                    "next_best_minus_best_meV": 1000*(scores[ranking[1]] - scores[best]),
                })
            # In retraining the other three angle pairs remain fixed.
            for g in GEOMETRIES:
                check(selected[g], record["angles"][g], f"{phase} {step} {g} selected angles")

        # Session 4 is an evaluation at the frozen angles, separate from search scores.
        paired = read(work / "session4" / "paired_statistics.json")
        observed, noiseless = [], []
        for g in GEOMETRIES:
            entry, = record["scores"][g]
            check(selected[g], record["angles"][g], f"{phase} {g} locked angles")
            check(selected[g], entry["angles"], f"{phase} {g} scored angles")
            check(entry["energy_eV"], paired[g]["value"], f"{phase} {g} endpoint")
            observed.append(entry["energy_eV"])
            noiseless.append(ideal(matrices[g], selected[g]))
            endpoints.append({
                "search": phase, "geometry": g, "alpha_rad": selected[g][0],
                "beta_rad": selected[g][1], "archived_endpoint_eV": observed[-1],
                "nominal_ideal_eV": noiseless[-1], "four_state_ground_eV": ground[g],
                "nominal_ideal_excess_meV": 1000*(noiseless[-1] - ground[g]),
            })
        measured_D = contrast(observed)
        ideal_D = contrast(noiseless)
        check(measured_D, record["d_meV"], phase+" endpoint contrast", 1.e-8)
        check(measured_D, paired["signed_D_meV"]["value"], phase+" summary contrast", 1.e-8)
        check(ideal_D, record["ideal_locked_meV"], phase+" model contrast", 1.e-6)
        excess = 1000*(noiseless[-1]-ground[TARGET])
        printed_excess = {"initial": 0.611, "retraining": 0.039}[phase]
        check(excess, printed_excess, phase+" manuscript excess", 0.0005)
        if phase_size != 19*len(active):
            raise ValueError(f"Unexpected score count in {phase}")
        summary["searches"][phase] = {
            "scored_candidate_count": phase_size,
            "selected_angles_rad": dict(selected),
            "archived_session4_contrast_meV": measured_D,
            "nominal_ideal_contrast_meV": ideal_D,
            "nominal_ideal_stretched_SrO_excess_meV": excess,
        }
        print(f"{phase}: {phase_size} recorded candidate scores, stretched SrO angles "
              f"{selected[TARGET]} rad, ideal excess {excess:.6f} meV, "
              f"early endpoint {measured_D:.6f} meV.")
    out.mkdir(parents=True, exist_ok=True)
    csv_export(out/"training_candidates.csv", scored)
    csv_export(out/"training_rounds.csv", rounds)
    csv_export(out/"training_endpoints.csv", endpoints)
    csv_export(out/"training_provenance.csv", provenance)
    (out/"training_summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", type=Path, required=True, help="Path to projected_from_vqe.json.")
    parser.add_argument("--out", type=Path, required=True, help="Directory for results.")
    args = parser.parse_args()
    replay(args.models, args.out)
