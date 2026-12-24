"""Extract a matched six-oxygen shell from two orthorhombic P1 VESTA slab files.

The driver run.py calls extract_shell for each structure.
Distances use the minimum image of the in-plane periodic cell. The top
surface is the high-z face. This script extracts coordinates, not orbitals
from a self-consistent calculation. Coordinates, fractional and Cartesian,
retain all precision in the source files.
"""
from __future__ import annotations
import hashlib
import re
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE_DIR = HERE / "sources"
DIRECTION_ORDER = ("+x", "-x", "+y", "-y", "-z", "+z")


def read_vesta(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    cell = np.asarray(lines[lines.index("CELLP") + 1].split(), float)
    if not np.allclose(cell[3:6], 90.0):
        raise ValueError("Extraction requires an orthorhombic cell.")
    atoms = []
    for row in lines[lines.index("STRUC") + 1:]:
        fields = row.split()
        if fields and fields[0] == "0":
            break
        if len(fields) < 9 or not fields[0].isdigit():
            continue
        idx, element, label = fields[:3]
        if not re.fullmatch(re.escape(element) + r"\d+", label):
            raise ValueError(f"Unexpected VESTA atom row {row}")
        if float(fields[3]) != 1:
            raise ValueError("Partially occupied atom is outside this example.")
        atoms.append((int(idx), element, label, np.array(fields[4:7], float)))
    return cell[:3], atoms


def extract_shell(path):
    cell, atoms = read_vesta(path)
    co = [a for a in atoms if a[1] == "Co"]
    zmax = max(a[3][2] for a in co)
    top = [a for a in co if cell[2] * (zmax-a[3][2]) <= 0.35]
    def xy_distance(a):
        dx = a[3][:2] - np.array([.25, .25])
        return np.linalg.norm((dx - np.rint(dx)) * cell[:2])
    center = min(top, key=xy_distance)
    oxygens = []
    for index, element, label, fractional in atoms:
        if element != "O":
            continue
        delta = fractional - center[3]
        shift = np.zeros(3, dtype=int)
        shift[:2] = -np.rint(delta[:2]).astype(int)
        vec = (delta+shift)*cell
        oxygens.append((float(np.linalg.norm(vec)), index, label, fractional, shift, vec))
    oxygens.sort(key=lambda rec: rec[0])
    if oxygens[5][0] >= 2.55 or oxygens[6][0] <= 3.0:
        raise ValueError("Separated sixfold oxygen shell could not be confirmed.")
    shell = {}
    for r, idx, label, fractional, shift, vec in oxygens[:6]:
        k = int(np.argmax(np.abs(vec)))
        direction = ("+" if vec[k]>0 else "-") + "xyz"[k]
        if direction in shell:
            raise ValueError("Ambiguous axis ordering for local coordination.")
        shell[direction] = {"direction": direction, "vesta_index": idx, "label": label,
                            "fractional": fractional.tolist(),
                            "image_shift_fractional": shift.tolist(),
                            "vector_A": vec.tolist(), "distance_A": r,
                            "unit_Co_to_O": (vec/r).tolist()}
    return {"file": "sources/"+path.name,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "atom_counts": dict(Counter(a[1] for a in atoms)),
            "number_of_atoms": len(atoms), "cell_lengths_A": cell.tolist(),
            "cell_angles_deg": [90.0, 90.0, 90.0],
            "cobalt": {"vesta_index": center[0], "label": center[2], "fractional": center[3].tolist()},
            "distance_to_seventh_oxygen_A": oxygens[6][0],
            "ligands": [shell[d] for d in DIRECTION_ORDER]}
