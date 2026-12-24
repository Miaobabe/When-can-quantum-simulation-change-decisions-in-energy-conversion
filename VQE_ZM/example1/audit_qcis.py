"""Check all non-calibration QCIS instructions in the three archived sessions. Called by example1/run.py."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

GEOMETRIES = ('untreated_IS', 'untreated_TS', 'treated_IS', 'treated_TS')
WIRE = {'Q58': 0, 'Q64': 1, 'Q59': 2, 'Q65': 3}
RAILS = [1, 2, 4, 8]
PAIR = {'left': 0, 'positive': 0, 'negative': 0, 'odd': 1, 'right': 2}


def load(path):
    return json.loads(path.read_bytes())


@lru_cache(maxsize=None)
def simulate(qcis):
    """Use qubit Q58 as the least significant bit. Global phases cancel."""
    index = np.arange(16)
    psi = np.zeros(16, complex)
    psi[0] = 1
    measurements = []
    for line in qcis.strip().splitlines():
        op, target, *args = line.split()
        mask = 1 << WIRE[target]
        if op == 'M':
            measurements.append(target)
            continue
        if measurements:
            raise ValueError('Gate after measurement')
        if op == 'CZ':
            both_on = ((index & mask) != 0) & ((index & (1 << WIRE[args[0]])) != 0)
            psi[both_on] *= -1
        elif op == 'RZ':
            psi[index & mask != 0] *= np.exp(1j * float(args[0]))
        elif op in ('X2P', 'X2M'):
            sign = 1 if op == 'X2P' else -1
            psi = (psi - sign * 1j * psi[index ^ mask]) / np.sqrt(2)
        else:
            raise ValueError(f'Unknown instruction {op}')
    if measurements != ['Q65', 'Q59', 'Q64', 'Q58']:
        raise ValueError('Unexpected measurement order')
    return np.abs(psi) ** 2


def design(angles, basis):
    """Ideal probabilities of the circuit specified by the record label."""
    alpha, beta = angles
    amplitudes = np.array([1., np.cos(alpha), np.sin(alpha) * np.cos(beta),
                           np.sin(alpha) * np.sin(beta)]) / np.sqrt(2)
    if basis == 'negative':
        amplitudes[0] *= -1
    if basis != 'Z':
        i = PAIR[basis]
        x, y = amplitudes[i:i+2]
        amplitudes[i:i+2] = np.array([x + y, y - x]) / np.sqrt(2)
    probabilities = np.zeros(16)
    probabilities[RAILS] = amplitudes ** 2
    return probabilities


def energy(matrix, prob):
    """Apply the same 2 by 2 estimator to either set of basis probabilities."""
    def diff(basis, i):
        return prob[basis][i] - prob[basis][i+1]
    z = prob['Z']
    tail = z[1:].sum()
    if 'positive' in prob:
        c12 = (diff('positive', 0) - diff('negative', 0)) / 2
    else:
        c12 = diff('left', 0)
    c23 = diff('odd', 1)
    c34 = diff('right', 2)
    m12 = matrix[0, 1] * c12 / (2 * np.sqrt(z[0] * tail))
    m22 = (np.diag(matrix)[1:] @ z[1:] + matrix[1, 2] * c23 + matrix[2, 3] * c34) / tail
    return float(np.linalg.eigvalsh([[matrix[0, 0], m12], [m12, m22]])[0])


def phase_angles(qcis):
    """Read both repeated RZ pairs from these positive/negative circuits."""
    rotations = []
    for line in qcis.strip().splitlines():
        if line.startswith('RZ '):
            _, wire, angle = line.split()
            if abs(float(angle)) < 1.4:
                rotations.append((wire, float(angle)))
    if [r[0] for r in rotations] != ['Q58','Q64','Q64','Q59','Q59','Q65','Q58','Q64']:
        raise ValueError('Unexpected structure in phase-pair QCIS')
    values = np.array([r[1] for r in rotations])
    np.testing.assert_allclose(values[::2], values[1::2], atol=1e-12, rtol=0)
    return values[[2, 4]]


def run(root, models_dir, out):
    model = load(models_dir / 'projected_from_vqe.json')
    matrices = {g: np.array(model[g]['matrix_eV']) for g in GEOMETRIES}
    discrepancies = []
    groups = defaultdict(dict)
    tally = Counter()
    for session in (1, 2, 3):
        folder = root / 'runs/four_geometry_all_zne' / f'session{session}'
        receipt = load(folder / 'verified.json')
        for filename, field in [('plan.json', 'plan_sha256'), ('hardware/counts.json', 'counts_sha256')]:
            if hashlib.sha256((folder / filename).read_bytes()).hexdigest() != receipt[field]:
                raise ValueError(f'File hash mismatch in {folder / filename}')
        plan = {r['id']: r for r in load(folder / 'plan.json')['records']}
        for r in load(folder / 'hardware/counts.json')['records']:
            if r['basis'] == 'cal':
                continue
            if r['qcis'] != plan[r['id']]['qcis']:
                raise ValueError('QCIS mismatch between count record and plan')
            group = (session, r.get('role', 'endpoint'), r['fold'])
            geometry, basis = r['geometry'], r['basis']
            tally[group] += 1
            ideal = design(r['angles'], basis)
            native = simulate(r['qcis'])
            error = np.max(np.abs(native - ideal))
            if error > 1e-10:
                if basis not in ('positive', 'negative') or geometry != 'treated_TS':
                    raise ValueError(f'Unexpected discrepancy in {r["id"]}')
                alpha, beta = phase_angles(r['qcis'])
                np.testing.assert_allclose(native, design((alpha, beta), basis), atol=1e-10, rtol=0)
                discrepancies.append(dict(session=session, role=group[1], fold=r['fold'], block=r['block'],
                    geometry=geometry, basis=basis, job_id=str(r['job_id']), record=r['id'],
                    shots=r['shots'], label_alpha_rad=r['angles'][0], label_beta_rad=r['angles'][1],
                    qcis_alpha_rad=alpha, qcis_beta_rad=beta, max_probability_gap=error))
            pair = groups[group].setdefault(geometry, ({}, {}))
            for results, p in zip(pair, (ideal, native)):
                v = p[RAILS] / p[RAILS].sum()
                if basis in results:
                    np.testing.assert_allclose(results[basis], v, atol=1e-10, rtol=0)
                results[basis] = v

    summary = []
    for group, by_geom in sorted(groups.items()):
        session, role, fold = group
        bad = [d for d in discrepancies if (d['session'], d['role'], d['fold']) == group]
        energies = np.array([[energy(matrices[g], p) for p in by_geom[g]] for g in GEOMETRIES])
        contrasts = np.array([-1000., 1000., 1000., -1000.]) @ energies
        summary.append(dict(session=session, role=role, fold=fold, measurement_jobs=tally[group],
            discrepant_jobs=len(bad), discrepant_shots=sum(d['shots'] for d in bad),
            label_contrast_meV=contrasts[0], archived_qcis_contrast_meV=contrasts[1],
            qcis_minus_label_meV=contrasts[1]-contrasts[0],
            label_energies_eV=energies[:, 0].tolist(), archived_qcis_energies_eV=energies[:, 1].tolist()))
    report = {'energy_order': GEOMETRIES, 'measurement_jobs': sum(tally.values()),
              'discrepant_jobs': len(discrepancies), 'groups': summary}
    if out:
        out.mkdir(parents=True, exist_ok=True)
        (out / 'qcis_summary.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
        with (out / 'qcis_discrepancies.csv').open('w', encoding='utf-8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(discrepancies[0]))
            writer.writeheader()
            writer.writerows(discrepancies)
    return report
