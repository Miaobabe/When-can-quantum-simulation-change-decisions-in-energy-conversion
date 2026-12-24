"""Replay r34 Example 2 offline from the four-occupation histograms."""
import argparse
from collections import defaultdict, Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
HERE = Path(__file__).resolve().parent
SRC = HERE / "original_code_and_data"
sys.path.insert(0, str(SRC))

import numpy as np
from coovqe.core import (MODEL, NAMES, BASES, SECTOR, PROJECTION_SIGNS, BITS,
                        weights, render, periodic_min, ideal_energy, casci, probabilities)
from coovqe.fast import compact_prob
from coovqe.io import DATA, read_json
from intervals import replay, metrics, matrix

PHYSICAL = (58, 64, 59, 65)
HOPS = MODEL["t"]
WEIGHTS = {g: weights(HOPS[g]) for g in NAMES}
EXACT = {g: casci(HOPS[g]) for g in NAMES}


def check(a, b, tol=1e-10):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def export(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def contrast(values):
    return float(1000 * PROJECTION_SIGNS @ [values[g] for g in NAMES])


def rebuild_hoppings():
    vectors = read_json(HERE / "upper_oxygen_vectors_A.json")
    t = {}
    for g in NAMES:
        pos = np.array(vectors[g.split("_")[0]])
        if g.endswith("displaced"):
            pos[2] += 0.360
        r = np.linalg.norm(pos)
        t[g] = float(1.30 * (1.93/r)**3.5 * (3*(pos[2]/r)**2-1)/2)
        check(t[g], HOPS[g], 1e-13)
    return t


def validated_counts(mode):
    result = {}
    for f in sorted((DATA/mode/"measurements").glob("*/record.json")):
        key = f.parent.name
        row = read_json(f)
        c = np.asarray(row["counts"])
        n = {"local": 1024, "cloud": 1000, "hardware": 1000}[mode]
        if "_hold_" in key:
            n *= 8
        if c.shape != (16,) or c.dtype.kind not in "iu" or min(c) < 0 or c.sum() != row["shots"] or n != row["shots"]:
            raise ValueError(f"Invalid {mode} histogram {key}")
        result[key] = c
    return result


def circuit_index(out, entries):
    """Render QCIS from the reconstructed parameters, once per distinct circuit."""
    folder = out / "circuits"
    folder.mkdir(exist_ok=True)
    circuits, rows = {}, []
    for label, (stage, basis, params, word) in entries.items():
        text = render(*params, basis, physical=PHYSICAL, control=word)
        if text not in circuits:
            depth = defaultdict(int)
            gates = Counter()
            for line in text.splitlines():
                gate, *fields = line.split()
                if gate == "M":
                    continue
                gates[gate] += 1
                wires = [q for q in fields if q.startswith("Q")]
                layer = max(depth[q] for q in wires) + 1
                for q in wires:
                    depth[q] = layer
            d = max(depth.values(), default=0)
            if word is None:
                check([gates["CZ"], d], [3, dict(Z=14, X=16, Y=17)[basis]])
                p = probabilities(text, physical=PHYSICAL)
                check(p, compact_prob(*params)[BASES.index(basis)], 1e-12)
            filename = hashlib.sha256(text.encode()).hexdigest()[:20]+".qcis"
            (folder / filename).write_text(text+"\n", encoding="utf-8")
            circuits[text] = (filename, gates["CZ"], sum(gates.values()), d)
        filename, cz, n, d = circuits[text]
        rows.append(dict(histogram=label, stage=stage, basis=basis, shots=1000,
                         theta_rad=params[0] if word is None else "",
                         omega_rad=params[1] if word is None else "", prepared_word=word or "",
                         cz=cz, total_gates=n, depth=d, reconstructed_file="circuits/"+filename))
    export(out/"circuits.csv", rows)
    return dict(roles=dict(Counter(row["stage"] for row in rows)), distinct_renderings=len(circuits))


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def observations(group, g):
    value, var = 0., 0.
    for c, w in zip(group, WEIGHTS[g]):
        p = c/c.sum()
        avg = p @ w
        value += avg
        var += p @ (w-avg)**2 / (c.sum()-1)
    return float(value), float(var)


def train(mode, counts, plans, probe_log, updates):
    actual = mode != "ideal"
    if actual:
        archived = defaultdict(list)
        for row in read_csv(DATA / mode / "training.csv"):
            archived[row["geometry"], int(row["sweep"]), int(row["axis"])].append(row)
    if mode == "hardware":
        history = {(r["geometry"], int(r["sweep"]), int(r["axis"])): r
                   for r in read_csv(DATA / mode / "updates.csv")}
    params = {g: np.array([np.pi, 0.]) for g in NAMES}
    for sweep in range(3):
        for axis in (0, 1):
            deg = 1+axis
            angles = np.linspace(-np.pi, np.pi, 2*deg+1, endpoint=False)
            for g in NAMES:
                vals = []
                for j, a in enumerate(angles):
                    pair = params[g].copy()
                    pair[axis] = a
                    if actual:
                        prefix = (f"train_s{sweep}_a{axis}_{g}_j{j}" if mode == "hardware"
                                  else f"{g}_s{sweep}_a{axis}_j{j}")
                        group = [counts[f"{prefix}_{b}"] for b in BASES]
                        if mode == "hardware":
                            for b in BASES:
                                plans[f"{prefix}_{b}"] = ("training", b, pair, None)
                        value, variance = observations(group, g)
                        se = np.sqrt(variance)
                        row = archived[g, sweep, axis][j]
                        check(pair, [float(row["theta"]), float(row["omega"])])
                        check([value, se], [float(row["sample_energy_eV"]), float(row["shot_se_eV"])])
                        vio = 1-group[0][SECTOR].sum()/group[0].sum()
                        check(vio, float(row.get("z_sector_violation", row.get("z_sector_leakage"))))
                    else:
                        value = ideal_energy(pair, HOPS[g])
                        se = 0.
                    vals.append(value)
                    probe_log.append(dict(mode=mode, geometry=g, sweep=sweep, axis=axis,
                                          trial=j, theta_rad=pair[0], omega_rad=pair[1],
                                          energy_eV=value, shot_se_eV=se))
                params[g][axis] = periodic_min(angles, np.asarray(vals), deg)
                ideal = ideal_energy(params[g], HOPS[g])
                if mode == "hardware":
                    r = history[g, sweep, axis]
                    check([*params[g], ideal, EXACT[g]], [float(r[key]) for key in
                          ("theta", "omega", "ideal_at_update_eV", "exact_ground_eV")])
                updates.append(dict(mode=mode, geometry=g, sweep=sweep, axis=axis,
                                    theta_rad=params[g][0], omega_rad=params[g][1],
                                    noiseless_eV=ideal, exact_eV=EXACT[g]))
    if actual:
        reference = read_json(DATA / mode / "locked_params.json")
        for g in NAMES:
            check(params[g], reference[g], 1e-12)
    return params


def simulator_checks(mode, counts, ideals):
    held = {}
    for r in read_csv(DATA / mode / "energies.csv"):
        g = r["geometry"]
        values = [observations([counts[f"{g}_hold_b{i}_{b}"] for b in BASES], g)[0] for i in range(4)]
        held[g] = float(np.mean(values))
        check([held[g], ideals[g], EXACT[g]], [float(r[k]) for k in
              ("heldout_eV", "ideal_at_locked_params_eV", "casci_eV")])
    for i in (1, 2, 4, 8):
        c = counts[f"control_{i:04b}"]
        check(c[i], c.sum())
    check(len(counts), 340)
    return contrast(held)


def hardware_checks(counts, params, plans, out):
    data = DATA / "hardware"
    pars = {"new": params, "old": read_json(data / "study.json")["old_params"]}
    ideals = {key: {g: ideal_energy(p[g], HOPS[g]) for g in NAMES} for key,p in pars.items()}
    raw, variances, blocks = {}, {}, []
    for stage, pairs in pars.items():
        for g in NAMES:
            means, var = [], []
            for i in range(4):
                keys = [f"eval_b{i}_{g}_{stage}_{b}" for b in BASES]
                for key, b in zip(keys, BASES):
                    plans[key] = (stage, b, pairs[g], None)
                v, s2 = observations([counts[key] for key in keys], g)
                means.append(v)
                var.append(s2)
                blocks.append(dict(geometry=g, variant=stage, block=i, energy_eV=v, se_eV=np.sqrt(s2)))
            raw[stage,g] = float(np.mean(means))
            variances[stage,g] = sum(var)/16
    export(out / "raw_blocks.csv", blocks)
    for i in range(4):
        for b in BASES:
            plans[f"eval_b{i}_reference_{b}"] = ("reference", b, (0.,0.), "0110")
        for word in ("0000","1111"):
            key = f"eval_b{i}_control_{word}"
            plans[key] = ("control", "Z", (0.,0.), word)
            check(np.argmax(counts[key]), int(word,2))
    rates = []
    for epoch in ("pre","post"):
        for i in range(16):
            plans[f"spam_{epoch}_{i:04b}"] = ("calibration", "Z", (0.,0.), f"{i:04b}")
        a = matrix(counts,epoch)
        rates.append([np.sum(a*(BITS[:,q,None]==BITS[None,:,q]))/16 for q in range(4)])
        np.savetxt(out / f"response_{epoch}.csv", a, delimiter=",", fmt="%.9f")
    if set(counts) != set(plans) or len(plans) != 436:
        raise ValueError("Mismatch between reconstructed settings and measured records")
    result = dict(circuits=circuit_index(out,plans),
                  assignment_by_qubit=dict(zip(map(str,PHYSICAL), np.mean(rates,axis=0).tolist())))
    arch = read_json(data/"analysis.json")
    for r in arch["energy_means"]:
        g, stage = r["geometry"], r["variant"]
        check(raw[stage,g],r["energy_eV"])
        check(np.sqrt(variances[stage,g]),r["shot_se_eV"])
        check(ideals[stage][g],r["ideal_at_params_eV"])
    corrected = {e: metrics(counts,e,ideals) for e in ("pre","post")}
    for r in read_json(DATA/"reference/endpoint.json")["corrected_metrics"]:
        check(corrected[r["calibration"]][r["metric"]],r["estimate_eV"],1e-8)
    observed = {g:raw["new",g] for g in NAMES}
    se = float(np.sqrt(sum(variances["new",g] for g in NAMES))*1000)
    lowhigh = (contrast(observed)+np.array([-1.96,1.96])*se).tolist()
    check(lowhigh,np.array(arch["contrasts"]["new"]["shot95_eV"])*1000)
    result.update(raw_se_meV=se,raw_interval_meV=lowhigh,
                  final_shots=48000, estimated_shots_at_13_16_meV=48000*(se/13.16)**2)
    rows = [dict(geometry=g,t_eV=HOPS[g],theta_rad=params[g][0], omega_rad=params[g][1],
                 exact_eV=EXACT[g],hardware_ideal_eV=ideals["new"][g],raw_eV=observed[g],
                 pre_eV=corrected["pre"]["new_"+g], post_eV=corrected["post"]["new_"+g])
            for g in NAMES]
    export(out/"energies.csv",rows)
    result["contrasts_meV"] = dict(exact=contrast(EXACT),hardware_ideal=contrast(ideals["new"]),
                                   raw=contrast(observed),pre=corrected["pre"]["new_contrast"]*1000,
                                   post=corrected["post"]["new_contrast"]*1000)
    return result, ideals


def main(out, intervals):
    out = out.resolve()
    if out == HERE or out.is_relative_to(SRC):
        raise ValueError("Use an output folder separate from the archived files")
    out.mkdir(parents=True,exist_ok=True)
    files = read_json(SRC/"MANIFEST.json")
    for name, sha in files.items():
        if hashlib.sha256((SRC/name).read_bytes()).hexdigest() != sha:
            raise ValueError(f"Unverified input {name}")
    t = rebuild_hoppings()
    plans, probes, updates, modes, data = {}, [], [], {}, {}
    for mode in ("ideal","local","cloud","hardware"):
        counts = validated_counts(mode) if mode != "ideal" else {}
        params = train(mode, counts, plans, probes, updates)
        ideal = {g:ideal_energy(params[g],HOPS[g]) for g in NAMES}
        modes[mode] = dict(angles_rad={g:p.tolist() for g,p in params.items()},
                           noiseless_contrast_meV=contrast(ideal),
                           histogram_count=len(counts),total_shots=sum(int(c.sum()) for c in counts.values()),
                           training_shots=sum(int(c.sum()) for k,c in counts.items() if "_j" in k))
        if mode in ("local","cloud"):
            modes[mode]["heldout_contrast_meV"] = simulator_checks(mode,counts,ideal)
        elif mode == "hardware":
            data, ideals = hardware_checks(counts, params, plans, out)
    export(out/"probes.csv",probes)
    export(out/"updates.csv",updates)
    data.update(modes=modes,verified_source_files=len(files),rebuilt_hoppings_eV=t)
    data["contrasts_meV"].update(ideal_grid=modes["ideal"]["noiseless_contrast_meV"],
                                 local_ideal=modes["local"]["noiseless_contrast_meV"],
                                 cloud_ideal=modes["cloud"]["noiseless_contrast_meV"])
    printed = [(3.252,.868),(3.217,.621),(3.251,.849),(3.214,.604)]
    errors = [1e6*(ideal_energy(a,HOPS[g])-EXACT[g]) for a,g in zip(printed,NAMES)]
    if max(abs(x) for x in errors) >= 2:
        raise ValueError("Displayed noiseless trial angles failed the 2 micro-eV bound")
    data["printed_noiseless_angles_errors_micro_eV"] = errors
    print("Example 2 contrasts (meV)",data["contrasts_meV"],flush=True)
    if intervals:
        print("Resampling 140 histograms in each of 500 replicates.",flush=True)
        data["bootstrap"] = replay(counts, ideals, out)
        print("Example 2 calibrated intervals (meV)",data["bootstrap"]["contrast_intervals_meV"])
    (out/"summary.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--intervals",action="store_true")
    args = parser.parse_args()
    main(args.out, args.intervals)
