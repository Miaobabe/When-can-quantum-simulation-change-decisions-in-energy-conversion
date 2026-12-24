"""Analyze the separate direct-left control, excluding signed probes. Called by example1/run.py."""
import json
from pathlib import Path

import numpy as np

from audit_qcis import GEOMETRIES, RAILS, design, energy, load, simulate

BASIS = ('Z', 'left', 'odd', 'right')


def response(rows, epoch):
    columns = {r['truth']: np.array(r['counts']) / r['shots']
               for r in rows if r['epoch'] == epoch}
    return np.column_stack([columns[i] for i in range(16)])


def run(root, models_dir):
    folder = root / 'runs/treated_ts_holdout_confirmation/retrain/session5'
    rows = load(folder / 'hardware/counts.json')['records']
    archive = load(folder / 'paired_statistics.json')
    model = load(models_dir / 'projected_from_vqe.json')
    accepted = [r for r in rows if r['basis'] in BASIS]
    if len(accepted) != 64 or not all(r['shots'] == sum(r['counts']) == 500 for r in accepted):
        raise ValueError('Unexpected record or shot count')
    transfer = (response(rows, 'pre') + response(rows, 'post')) / 2
    result = {}
    max_gap = 0.
    for g in GEOMETRIES:
        corrected, ideal = {}, {}
        for basis in BASIS:
            group = [r for r in accepted if r['geometry'] == g and r['basis'] == basis]
            if len(group) != 4 or {r['block'] for r in group} != set(range(4)):
                raise ValueError('Incomplete four-block data')
            for r in group:
                actual = simulate(r['qcis'])
                designed = design(r['angles'], r['basis'])
                np.testing.assert_allclose(actual, designed, atol=1e-10, rtol=0)
                max_gap = max(max_gap, float(np.max(abs(actual - designed))))
            ideal[basis] = designed[RAILS]
            hist = np.sum([r['counts'] for r in group], axis=0)
            code = np.linalg.solve(transfer, hist / hist.sum())[RAILS]
            corrected[basis] = code / code.sum()
        matrix = np.array(model[g]['matrix_eV'])
        result[g] = {'angles_rad': group[0]['angles'], 'ideal_eV': energy(matrix, ideal),
                     'measured_eV': energy(matrix, corrected)}
    signs = np.array([-1000., 1000., 1000., -1000.])
    contrasts = {label: float(signs @ [result[g][label] for g in GEOMETRIES])
                 for label in ('ideal_eV', 'measured_eV')}
    np.testing.assert_allclose(contrasts['measured_eV'], archive['original_D_meV']['value'],
                               atol=1e-8, rtol=0)
    return {'source': 'runs/treated_ts_holdout_confirmation/retrain/session5',
            'scope': 'Separate original-left control. Excludes all signed probes and the three later acquisitions.',
            'included_measurement_jobs': len(accepted),
            'measurement_shots': sum(r['shots'] for r in accepted),
            'calibration_shots': sum(r['shots'] for r in rows if r['basis'] == 'cal'),
            'earliest_measurement_record_utc': min(r['timestamp_utc'] for r in accepted),
            'latest_measurement_record_utc': max(r['timestamp_utc'] for r in accepted),
            'max_native_vs_design_probability_gap': max_gap,
            'geometry': result, 'measured_contrast_meV': contrasts['measured_eV'],
            'ideal_contrast_meV': contrasts['ideal_eV'],
            'archived_95_interval_meV': archive['original_D_meV']['ci95']}
