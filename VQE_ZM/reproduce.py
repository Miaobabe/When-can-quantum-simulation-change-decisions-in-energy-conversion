"""Run the offline reproduction of r34, Table 3 and the two VQE examples."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent

def integrity():
    checked = 0
    for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        expected_digest, filename = line.split('  ', 1)
        p=(ROOT/filename).resolve()
        if not p.is_relative_to(ROOT) or hashlib.sha256(p.read_bytes()).hexdigest() != expected_digest:
            raise ValueError('File integrity check failed for ' + filename)
        checked+=1
    print(f'Input and reference files verified: {checked}',flush=True)

def execute(script, *args, python=None):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1',
               OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1',
               PYTHONUTF8='1', MPLBACKEND='Agg', SOURCE_DATE_EPOCH='1798070400')
    if python is not None:
        env.pop('PYTHONPATH',None)
    print(f'\nRunning {script}',flush=True)
    with tempfile.TemporaryDirectory() as cfg:
        env['MPLCONFIGDIR']=cfg
        subprocess.run([python or sys.executable,'-B',str(ROOT/script),*map(str,args)],
                       cwd=ROOT,env=env,check=True)

def verify_fits(dest):
    import numpy as np
    values={}
    for archive in sorted((ROOT/'model/checkpoints').glob('*_solver.json')):
        a,b=[json.loads(p.read_text(encoding='utf-8')) for p in [archive,dest/archive.name]]
        metrics={}
        for k in ['angles','trace_eV']:
            x=np.asarray(a[k])
            y=np.asarray(b[k])
            np.testing.assert_allclose(x,y,rtol=0,atol=1e-8,err_msg='Check the numerical environment for the refit')
            metrics[k]=dict(entries=len(x),max_abs_difference=float(abs(x-y).max()))
        values[archive.name]=metrics
    if len(values)!=4:
        raise ValueError('Expected four initial fits.')
    (dest/'checkpoint_comparison.json').write_text(json.dumps(values,indent=2)+'\n',encoding='utf-8')

def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=Path('recomputed'),help='New, empty directory for all outputs')
    p.add_argument('--quick',action='store_true',help='Use stored bootstrap endpoints while still recalculating all point estimates')
    p.add_argument('--fit-python',type=Path,help='Python in the separate historical fit environment. Refit all four starting states.')
    p.add_argument('--workers',type=int,choices=range(1,5),default=1,help='Parallel classical fits when --fit-python is used')
    p.add_argument('--verify-only',action='store_true',help='Verify all checksums and stop')
    a=p.parse_args()
    if sys.flags.optimize:
        p.error('Run without -O so that all data checks remain active.')
    integrity()
    if a.verify_only:
        return
    import numpy,scipy,matplotlib,threadpoolctl
    v=dict(python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__,
           matplotlib=matplotlib.__version__,threadpoolctl=threadpoolctl.__version__)
    if not a.quick and (v['numpy'],v['scipy']) != ('2.5.0','1.17.1'):
        p.error('Install requirements.txt to replay the archived resampling stream. The --quick option skips resampling.')
    out=a.out.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        p.error('Select an empty directory with --out. Existing results are never overwritten.')
    out.mkdir(parents=True,exist_ok=True)
    (out/'environment.json').write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
    opt=[] if a.quick else ['--intervals']
    fit_args=[]
    if a.fit_python:
        # Keep the path to the virtual environment interpreter, including any symlink.
        execute('model/fit.py','--out',out/'refit','--workers',a.workers,python=a.fit_python.absolute())
        verify_fits(out/'refit')
        fit_args=['--fit-dir',out/'refit']
    execute('model/run.py','--out',out/'model',*fit_args)
    execute('training/run.py','--models',out/'model/projected_from_vqe.json','--out',out/'training')
    execute('example1/run.py','--models',out/'model','--out',out/'example1',*opt)
    execute('example2/run.py','--out',out/'example2',*opt)
    execute('scripts/check_table3.py','--models',out/'model','--output',out/'table3_points.csv')
    execute('scripts/report.py','--out',out)
    execute('scripts/figures.py','--out',out)
    print('\nFinished offline checks. Results in',out)
    print('Example 1 training used saved scores. Original circuit angles were not changed.')

if __name__=='__main__':
    run()
