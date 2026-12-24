"""Reproduce the fixed-angle uncertainty intervals for Example 1.

From the analysis directory or repository root, supply the records directory
and an output directory via --records and --out. Use the pinned NumPy release
to recover the archived multinomial and hypergeometric streams.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student


GEOMETRIES = ('untreated_IS', 'untreated_TS', 'treated_IS', 'treated_TS')
DRAWS = 5000
# Native contrast estimates and percentile limits in the source acquisitions.
# These values are used only for tests after fitting the four energies.
ARCHIVED = {
    'pre_retraining': (61.201628839372546, 61.00725502374154, 61.41556182306626),
    'run_1': (60.75314853741091, 60.686648848014286, 60.820163073105135),
    'run_2': (60.78185157260711, 60.71344420409758, 60.853173101071455),
    'run_3': (60.76466176416031, 60.695727606480645, 60.83459690939589),
}


def read_inputs(jobs, stage, session):
    """Rebuild the arrays in acquisition-analysis order, including controls.

    The first evaluation included a single-pair control for stretched SrO.
    Each final run included the original and tripled-CZ circuits. Control
    histograms consume random draws, but do not enter the reported energies.
    """
    pre = stage == 'initial'
    roles = {'pre_retrain_measurement', 'pre_retrain_control'} if pre else {
        'final_measurement', 'folded'}
    index = {}
    for r in jobs:
        if r['stage'] != stage or int(r['session']) != session:
            continue
        if r['role'] == 'calibration':
            key = (r['epoch'], int(r['calibration_input']))
        elif r['role'] in roles:
            key = (r['geometry'], int(r['cz_fold']), r['setting'], int(r['block']))
        else:
            continue
        if key in index:
            raise ValueError(f'Duplicate acquisition key {key}')
        index[key] = [int(r[f'n{x:04b}']) for x in range(16)]
    calibration = np.array([[index[epoch, x] for x in range(16)]
                            for epoch in ('pre', 'post')])
    settings = []
    for geometry in GEOMETRIES:
        bases = ['Z', 'odd', 'right']
        if geometry == 'treated_TS':
            bases.extend(['positive', 'negative'])
        if pre or geometry != 'treated_TS':
            bases.append('left')
        for fold in ((1,) if pre else (1, 3)):
            settings.extend((geometry, fold, basis) for basis in bases)
    observed = np.array([[index[key + (b,)] for b in range(4)] for key in settings])
    if len(index) != 32 + 4 * len(settings):
        raise ValueError('Unexpected setting or block count.')
    if not np.all(calibration.sum(-1) == (1000 if pre else 4000)):
        raise ValueError('Unexpected calibration shot total.')
    if not np.all(observed.sum(-1) == (500 if pre else 2000)):
        raise ValueError('Unexpected measurement shot total.')
    native = {(g, b): i for i, (g, f, b) in enumerate(settings)
              if f == 1 and not (g == 'treated_TS' and b == 'left')}
    return calibration, observed, native


def contrast(calibration, observed, native, matrices):
    """Evaluate Eq. (5) for one sample or a stack of bootstrap replicates."""
    # Columns of the response matrix are indexed by calibration input.
    a = calibration.mean(axis=-3).swapaxes(-1, -2) / calibration[..., 0, 0, :].sum(-1)[..., None, None]
    f = observed.mean(axis=-2) / observed[..., 0, 0, :].sum(-1)[..., None, None]
    p = np.linalg.solve(a, f.swapaxes(-1, -2)).swapaxes(-1, -2)
    rails = p[..., [1, 2, 4, 8]]
    mass = rails.sum(-1)
    if not np.all(mass[..., list(native.values())] > 0):
        raise ValueError('Nonpositive one-excitation mass.')
    z = rails / mass[..., None]
    energies = []
    for geometry in GEOMETRIES:
        def pair(basis, i):
            weights = z[..., native[geometry, basis], :]
            return weights[..., i] - weights[..., i + 1]

        population = z[..., native[geometry, 'Z'], :]
        w = population[..., 1:].sum(-1)
        if not np.all((w > 0) & (population[..., 0] > 0)):
            raise ValueError('Invalid projected populations.')
        c12 = ((pair('positive', 0) - pair('negative', 0)) / 2
               if geometry == 'treated_TS' else pair('left', 0))
        k = matrices[geometry]
        gap = ((population[..., 1:] @ (np.diag(k)[1:] - k[0, 0])
                + k[1, 2] * pair('odd', 1) + k[2, 3] * pair('right', 2)) / w)
        if not np.all(gap > 0):
            raise ValueError('Invalid projected energy gap.')
        v = k[0, 1] * c12 / (2 * np.sqrt(population[..., 0] * w))
        # Stable expression for the smaller eigenvalue at positive gap.
        energies.append(k[0, 0] - 2 * v**2 / (gap + np.hypot(gap, 2 * v)))
    return 1000 * (-energies[0] + energies[1] + energies[2] - energies[3])


def thin(rng, counts):
    n = int(counts[0, 0].sum()) // 2
    return np.array([rng.multivariate_hypergeometric(row, n)
                     for row in counts.reshape(-1, 16)]).reshape(counts.shape)


def draw_stream(rng, calibration, observed, pre):
    """Draw one calibration per replicate, shared across all four geometries."""
    nc, no = int(calibration[0, 0].sum()), int(observed[0, 0].sum())
    pc, po = calibration / nc, observed / no
    for _ in range(DRAWS):
        c = rng.multinomial(nc, pc)
        if pre:
            # Four separate calls were used in the first evaluation.
            o = np.concatenate([rng.multinomial(no, po[i:j])
                                for i, j in [(0, 4), (4, 8), (8, 12), (12, 18)]])
        else:
            o = rng.multinomial(no, po)
        yield c, o


def intervals(jobs, matrices, stage, session, seed):
    pre = stage == 'initial'
    label = 'pre_retraining' if pre else f'run_{session}'
    c, o, native = read_inputs(jobs, stage, session)
    rng = np.random.default_rng(seed)
    if not pre and session > 1:
        # Sessions 2 and 3 analysed 2,000, 4,000 then 8,000 shots per
        # setting. Advance the same stream through both smaller budgets.
        half = (thin(rng, c), thin(rng, o))
        quarter = (thin(rng, half[0]), thin(rng, half[1]))
        for sample in (quarter, half):
            for _ in draw_stream(rng, *sample, pre=False):
                pass
    draws = draw_stream(rng, c, o, pre)
    values = []
    for start in range(0, DRAWS, 100):
        cc, oo = zip(*(next(draws) for _ in range(min(100, DRAWS - start))))
        values.extend(contrast(np.stack(cc), np.stack(oo), native, matrices))
    point = contrast(c, o, native, matrices)
    bounds = np.quantile(values, [0.025, 0.975])
    np.testing.assert_allclose([point, *bounds], ARCHIVED[label], rtol=0, atol=1e-8,
                               err_msg=f'Check the NumPy version and the {label} draws.')
    shots = int(o[list(native.values())].sum())
    return [label, 'multinomial_percentile', seed, DRAWS, shots, point, *bounds]


def run(records, out):
    with (records / 'example1_jobs.csv').open(encoding='utf-8', newline='') as source:
        jobs = list(csv.DictReader(source))
    matrices = {g: np.asarray(v) for g, v in
                json.loads((records / 'projected_matrices_eV.json').read_bytes()).items()}
    results = [intervals(jobs, matrices, 'initial', 4, 291137)]
    for session, seed in enumerate((291161, 291172, 291173), 1):
        results.append(intervals(jobs, matrices, 'final', session, seed))
    estimates = np.array([row[5] for row in results[1:]])
    mean = estimates.mean()
    half_width = student.ppf(0.975, 2) * estimates.std(ddof=1) / np.sqrt(3)
    results.append(['three_run_mean', 'student_t_df2', '', '', sum(r[4] for r in results[1:]),
                    mean, mean - half_width, mean + half_width])
    out.mkdir(parents=True, exist_ok=True)
    with (out / 'example1_intervals.csv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['estimate', 'method', 'seed', 'bootstrap_draws', 'endpoint_shots',
                         'contrast_meV', 'lower95_meV', 'upper95_meV'])
        for row in results:
            writer.writerow(row[:5] + [f'{x:.9f}' for x in row[5:]])
    print('Example 1: four sets of bootstrap limits agree with the acquisition records.')
    print(f'Three-run mean {mean:.6f} meV, 95% Student interval '
          f'[{mean - half_width:.6f}, {mean + half_width:.6f}] meV.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.records, args.out)
