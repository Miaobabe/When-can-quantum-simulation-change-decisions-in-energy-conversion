"""Rebuild the r34 VQE results offline with CPython 3.12."""
import argparse
import hashlib
from pathlib import Path
import os
import sys
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent


def verify():
    seen=set()
    for row in (ROOT/'SHA256SUMS').read_text(encoding='utf8').splitlines():
        digest, rel=row.split('  ',1)
        p=(ROOT/rel).resolve()
        if p in seen or not p.is_relative_to(ROOT) or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:
            raise ValueError('File integrity check failed for '+rel)
        seen.add(p)
    print(f'Verified {len(seen)} files against SHA256SUMS.',flush=True)


def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('recomputed'), help='A new, empty output folder')
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--verify-only', action='store_true', help='Check the package without scientific dependencies')
    mode.add_argument('--quick', action='store_true', help='Reuse the two archived calibrated interval pairs in Example 2')
    args=parser.parse_args()
    if sys.flags.optimize:
        parser.error('Run without -O to keep all validation checks enabled.')
    verify()
    if args.verify_only:
        return
    import numpy, scipy, threadpoolctl, matplotlib
    print('Python',sys.version.split()[0],'NumPy',numpy.__version__,'SciPy',scipy.__version__,
          'Matplotlib',matplotlib.__version__,flush=True)
    if (numpy.__version__,scipy.__version__)!=('2.5.0','1.17.1'):
        parser.error('Install the pinned versions in requirements.txt to replay the random streams.')
    out=args.out.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error('Choose a new or empty output folder. Existing results are never overwritten.')
    out.mkdir(parents=True,exist_ok=True)
    common=['--records',ROOT/'records','--out',out]
    with tempfile.TemporaryDirectory() as tmp:
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',
                 OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
                 MPLBACKEND='Agg',MPLCONFIGDIR=tmp,SOURCE_DATE_EPOCH='1798070400')
        def execute(script,*args):
            print('Running',script,flush=True)
            subprocess.run([sys.executable,'-B',str(ROOT/script),*map(str,args)],
                           check=True,env=env,cwd=ROOT)
        execute('analysis/verify_records.py',*common)
        execute('analysis/check_device.py',*common)
        execute('model/run.py','--out',out/'model')
        execute('analysis/analysis_one.py',*common)
        execute('analysis/intervals_one.py',*common)
        execute('analysis/analysis_two.py',*common,*(['--quick'] if args.quick else []))
        execute('analysis/controls.py',*common)
        execute('analysis/report.py',*common)
        execute('analysis/figures.py','--out',out)
    print('Reproduction complete. Results in',out,flush=True)


if __name__=='__main__':
    run()
