"""Repeat the historical classical optimization. This is independent of the hardware acquisition."""
import argparse
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import scipy

from geometry_model import make_case, BASE_PARAMETERS
from select_ligands import extract_shell
from solver import solve_case

HERE = Path(__file__).resolve().parent
KEYS = ('untreated_IS', 'untreated_TS', 'treated_IS', 'treated_TS')


def fit(job):
    name, output, niter = job
    surface, geom = name.split('_')
    source = 'LSC.vesta' if surface == 'untreated' else 'LSC_SrO.vesta'
    shell = extract_shell(HERE / 'sources' / source)
    model = make_case(shell['ligands'], 0. if geom == 'IS' else 0.36, BASE_PARAMETERS)
    result = solve_case(**model, layers=2, maxiter=niter, seed=19)
    (output / (name + '_solver.json')).write_text(
        json.dumps(result, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(f"{name}  VQE {result['vqe_eV']:.12f} eV  "
          f"CASCI {result['casci_eV']:.12f} eV  iterations {result['n_iterations']}", flush=True)
    return name


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', required=True, type=Path)
    cli.add_argument('--workers', type=int, choices=range(1,5), default=1)
    cli.add_argument('--maxiter', type=int, default=640, help='640 for the full calculation')
    args = cli.parse_args()
    if args.maxiter <= 0:
        cli.error('Need at least one iteration')
    out = args.out.resolve()
    if out.is_relative_to(HERE / 'checkpoints'):
        cli.error('Keep new fits separate from the archived checkpoints')
    out.mkdir(parents=True, exist_ok=True)
    settings = dict(model=BASE_PARAMETERS, vqe=dict(layers=2, maxiter=args.maxiter, seed=19),
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    (out / 'settings.json').write_text(json.dumps(settings, indent=2)+'\n', encoding='utf-8')
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(fit, [(name, out, args.maxiter) for name in KEYS]))
