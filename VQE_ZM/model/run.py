"""Rebuild the electronic model in r34, pages 13-14, from the slab coordinates.

Usage: python -B model/run.py --out scratch/model
Optional --fit-dir points to outputs of model/fit.py for a new numerical fit.
This program does not use the exact ground state to choose the projected basis.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh
from threadpoolctl import threadpool_limits

import geometry_model as geom
import solver
from select_ligands import extract_shell

HERE = Path(__file__).resolve().parent
STORE = HERE / 'checkpoints'
KEYS = ('untreated_IS', 'untreated_TS', 'treated_IS', 'treated_TS')
SIGNS = np.array([-1., 1., 1., -1.])
DISPLACEMENTS = [(0., 'IS'), (0.360, 'TS'), (0.358, 'D0358'),
                 (0.359, 'D0359'), (0.361, 'D0361')]


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write(path, data):
    path.write_text(json.dumps(data, allow_nan=False, indent=2)+'\n', encoding='utf-8')


def table(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def check(x, y, tol, what):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol, err_msg=what)


def compress(H, psi):
    """Lanczos with two passes of complete reorthogonalization."""
    B = np.empty((H.shape[0], 4), order='F')
    B[:, 0] = psi / np.linalg.norm(psi)
    diag = np.empty(4)
    off = np.empty(3)
    for i in range(4):
        v = H @ B[:, i]
        diag[i] = B[:, i] @ v
        if i == 3:
            break
        previous = B[:, :i+1]
        for _ in range(2):
            v -= previous @ (previous.T @ v)
        off[i] = -np.linalg.norm(v)
        if abs(off[i]) < 1e-12:
            raise ValueError('Krylov subspace closed before four dimensions')
        B[:, i+1] = -v / off[i]
    B[:, 1::2] *= -1  # alternating gauge, all nearest-neighbour elements negative
    K = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    check(B.T @ B, np.eye(4), 2e-12, 'Orthonormality')
    check(B.T @ (H @ B), K, 3e-12, 'Projected Hamiltonian')
    return K


def reference(H):
    """Independent fixed-population CASCI benchmark."""
    vals, vecs = eigsh(H, k=1, which='SA', tol=1e-12, maxiter=8000,
                       v0=np.random.default_rng(401).normal(size=H.shape[0]))
    e, v = float(vals[0]), vecs[:, 0]
    residual = float(np.linalg.norm(H @ v - e*v))
    if residual > 1e-9:
        raise ArithmeticError(f'Large reference residual {residual} eV')
    return dict(casci_eV=e, casci_residual_eV=residual,
                matrix_nnz=int(H.nnz), dimension=H.shape[0]), v


def starting_state(key, fit, settings, H, h, u, occ, bits, transitions):
    """Check the initial energy and the final state of the supplied optimizer trace."""
    rhf, *_ = solver._reference(h, u, None, occ, bits, 8, 0.)
    gates, labels = solver._gates(transitions, len(bits), settings['layers'])
    if labels != fit['parameter_labels'] or len(labels) != 168 or len(gates) != 252:
        raise ValueError('Variational circuit mismatch in '+key)
    trace = np.asarray(fit['trace_eV'])
    if len(trace) != fit['n_iterations'] + 1 or not np.all(np.isfinite(trace)):
        raise ValueError('Incomplete optimizer history in '+key)
    start = np.random.default_rng(settings['seed']).normal(0, 0.008, size=168)
    initial, _ = solver._evolve(start, rhf, gates)
    check(initial @ (H @ initial), trace[0], 1e-9, 'Initial energy')
    psi, _ = solver._evolve(fit['angles'], rhf, gates)
    check(psi @ psi, 1., 1e-11, 'State norm')
    e = psi @ (H @ psi)
    check([trace[-1], fit['vqe_eV']], e, 1e-9, 'Final optimization energy')
    return psi


def main(out, fit_dir):
    if out.is_relative_to(STORE) or out.is_relative_to(HERE / 'sources'):
        raise ValueError('Write to a new output directory')
    out.mkdir(parents=True, exist_ok=True)
    archived = fit_dir == STORE
    settings = read(fit_dir / 'settings.json')
    if settings['model'] != geom.BASE_PARAMETERS:
        raise ValueError('Model differs from r34')
    if archived and settings['vqe'] != dict(seed=19, maxiter=640, layers=2):
        raise ValueError('Archived optimizer settings changed')
    write(out / 'solver_checks.json', solver.self_check())
    expected = read(STORE / 'ligands.json')
    shells, coeff, projections, refs, energies = {}, {}, {}, {}, {}
    geom_rows, seeds, traces, comparisons = [], {}, {}, []
    for surface, name in [('untreated', 'LSC.vesta'), ('treated', 'LSC_SrO.vesta')]:
        shell = extract_shell(HERE / 'sources' / name)
        if shell['sha256'] != expected[surface]['sha256']:
            raise ValueError('Changed VESTA structure '+name)
        shells[surface] = shell
        for ligand, original in zip(shell['ligands'], expected[surface]['ligands']):
            check(ligand['vector_A'], original['vector_A'], 1e-12, 'Selected bond')
            geom_rows.append(dict(surface=surface, Co=shell['cobalt']['label'],
                                  oxygen=ligand['label'], direction=ligand['direction'],
                                  distance_A=ligand['distance_A'],
                                  dx_A=ligand['vector_A'][0], dy_A=ligand['vector_A'][1],
                                  dz_A=ligand['vector_A'][2]))
        for q, tag in DISPLACEMENTS:
            key = f'{surface}_{tag}'
            case = geom.make_case(shell['ligands'], q, geom.BASE_PARAMETERS)
            coeff[key] = case
            h, u, edges = solver._model(case['onsite'], case['onsite_u'],
                                        case['hoppings'], case['offset'])
            H, occ, bits, transitions, _ = solver._build_sector(h, u, edges, 8, 0.)
            if H.shape != (27225, 27225) or len(edges) != 42:
                raise ValueError('Unexpected sector size or bond count')
            if key in KEYS:
                fit = read(fit_dir / (key + '_solver.json'))
                if archived and fit['n_iterations'] != 640:
                    raise ValueError('Unexpected iteration count in '+key)
                psi = starting_state(key, fit, settings['vqe'], H, h, u, occ, bits, transitions)
                K = compress(H, psi)
                levels = [float(np.linalg.eigvalsh(K[:j, :j])[0]) for j in range(1, 5)]
                energies[key] = levels
                projections[key] = dict(diagonal_eV=np.diag(K).tolist(),
                      offdiag_eV=np.diag(K, 1).tolist(), matrix_eV=K.tolist(),
                      seed_energy_eV=levels[0], ritz_energy_eV=levels[-1])
                if archived:
                    original_K = read(STORE / 'projected_from_vqe.json')[key]['matrix_eV']
                    check(K, original_K, 1e-8, 'Saved Krylov matrix '+key)
            ref, exact_state = reference(H)
            refs[key] = ref
            check(ref['casci_eV'], read(STORE/'reference_ci.json')[key]['casci_eV'],
                  1e-9, 'CASCI '+key)
            if key in KEYS:
                overlap = float((psi @ exact_state)**2)
                check(overlap, fit['ground_state_fidelity'], 1e-8, 'Squared overlap '+key)
                if np.any(np.diff(levels) > 1e-9) or levels[-1] < ref['casci_eV'] - 1e-9:
                    raise ValueError('Unexpected Ritz ordering in '+key)
                traces[key] = fit['trace_eV']
                saved = read(STORE / (key + '_solver.json'))
                if not archived:
                    n = min(len(traces[key]), len(saved['trace_eV']))
                    comparisons.append(dict(
                        geometry=key, trace_points_compared=n,
                        iterations=fit['n_iterations'], saved_iterations=saved['n_iterations'],
                        max_abs_energy_delta_eV=max(abs(a-b) for a, b in
                                                     zip(traces[key], saved['trace_eV'])),
                        max_abs_angle_delta_rad=max(abs(a-b) for a, b in
                                                    zip(fit['angles'], saved['angles'])),
                        final_energy_delta_eV=fit['vqe_eV']-saved['vqe_eV']))
                seeds[key] = dict(geometry=key, bonds=42, parameters=168, rotations=252,
                                  iterations=fit['n_iterations'], converged=fit['optimizer_success'],
                                  initial_eV=traces[key][0], final_eV=levels[0],
                                  archived_final_eV=saved['vqe_eV'],
                                  squared_overlap=overlap, casci_eV=ref['casci_eV'],
                                  gradient_inf_norm=fit['gradient_inf_norm'])
    # Use the same row order for all four-term energy contrasts.
    levels = np.array([energies[g] for g in KEYS])
    krylov = []
    for j in range(4):
        krylov.append(dict(dimension=j+1, **dict(zip(KEYS, levels[:, j])),
                           contrast_meV=float(1000 * SIGNS @ levels[:, j])))
    if archived:
        check([r['contrast_meV'] for r in krylov], [60.152, 61.045, 61.091, 61.124],
              0.0005, 'Krylov differences at printed precision')
    displacements = []
    for q, tag in sorted(DISPLACEMENTS):
        keys = ['untreated_IS', 'untreated_'+tag, 'treated_IS', 'treated_'+tag]
        e = np.array([refs[k]['casci_eV'] for k in keys])
        hopping = [next(t for i, j, t in coeff[k]['hoppings'] if i == 0 and j == 10) for k in keys]
        difference = float(1000 * ((e[1]-e[0]) - (e[3]-e[2])))
        displacements.append(dict(displacement_A=q, bare_cost_eV=e[1]-e[0],
                          coated_cost_eV=e[3]-e[2], contrast_meV=difference,
                          bare_t_eV=hopping[1], coated_t_eV=hopping[3],
                          bare_ratio=hopping[1]/hopping[0], coated_ratio=hopping[3]/hopping[2]))
        if q in (0.358, 0.360):
            check(difference, 60.991 if q == 0.358 else 61.148, .0005, 'Displacement sensitivity')
        if q == 0.360:
            check([100*hopping[1]/hopping[0], 100*hopping[3]/hopping[2]], [53.9, 54.3],
                  0.05, 'Hopping ratios')
    write(out/'ligands.json', dict(provenance=expected['provenance'], **shells))
    write(out/'hamiltonian_inputs.json', coeff)
    write(out/'projected_from_vqe.json', {k: projections[k] for k in KEYS})
    write(out/'reference_ci.json', refs)
    table(out/'seed_checks.csv', [seeds[k] for k in KEYS])
    if comparisons:
        table(out / 'fit_comparison.csv', comparisons)
    table(out/'geometry.csv', geom_rows)
    table(out/'krylov.csv', krylov)
    table(out/'displacements.csv', displacements)
    table(out/'optimizer_trace.csv', [dict(geometry=k, step=i, energy_eV=v)
                                      for k in KEYS for i, v in enumerate(traces[k])])
    print('Geometry, four VQE states, four projected matrices and ten CASCI references checked.')
    print('Krylov contrasts (meV) at dimensions 1-4:',
          ', '.join(f"{r['contrast_meV']:.6f}" for r in krylov))
    print('Checkpoints:', 'archived' if archived else 'fresh fit, numerical differences allowed')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', required=True, type=Path)
    cli.add_argument('--fit-dir', type=Path, default=STORE)
    args = cli.parse_args()
    with threadpool_limits(limits=1):
        main(args.out.resolve(), args.fit_dir.resolve())
