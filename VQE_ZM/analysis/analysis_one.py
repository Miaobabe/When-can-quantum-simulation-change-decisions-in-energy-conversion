"""Recover the feedback choices, Eq. (5), and the two distinct noiseless evaluations."""
import argparse
import json
from pathlib import Path

import numpy as np

from qcis import GEOMETRIES, RAILS, energy, design, simulate
from verify_records import rows, write


def response(block):
    matrices=[]
    for epoch in ('pre','post'):
        cols = [next(r['counts'] for r in block if r['epoch']==epoch and
                     r['calibration_input']==str(i)) for i in range(16)]
        a=np.column_stack(cols)
        matrices.append(a/a.sum(axis=0))
    return np.mean(matrices,axis=0)


def measurements(subset,a):
    """Pool the four blocks for each setting before inverting the readout matrix."""
    prob={}
    for basis in sorted({r['setting'] for r in subset}):
        hist=sum(r['counts'] for r in subset if r['setting']==basis)
        p=np.linalg.solve(a,hist/hist.sum())[RAILS]
        if p.sum()<=0:
            raise ValueError('Nonpositive one-excitation weight')
        prob[basis]=p/p.sum()
    return prob


def angles(row):
    return [float(row[k]) for k in ('label_alpha','label_beta')]


def entries(k,p):
    z=p['Z']
    w=z[1:].sum()
    def diff(key,i):
        return p[key][i]-p[key][i+1]
    left=(diff('positive',0)-diff('negative',0))/2 if 'positive' in p else diff('left',0)
    middle,right=diff('odd',1),diff('right',2)
    v=k[0,1]*left/(2*np.sqrt(z[0]*w))
    h=(np.diag(k)[1:]@z[1:]+k[1,2]*middle+k[2,3]*right)/w
    return dict(**{f'z{i+1}':x for i,x in enumerate(z)}, w=w,c12=left,c23=middle,c34=right,
                M11_eV=k[0,0],M12_eV=v,M22_eV=h)


def feedback(records, jobs, matrices, out):
    groups={}
    for r in rows(records/'training_scores.csv'):
        groups.setdefault((r['stage'],r['session'],r['geometry']),[]).append(r)
    assert len(groups)==15
    scores=[]
    winners={}
    for (stage,run,g),targets in groups.items():
        block=[r for r in jobs if r['stage']==stage and r['session']==run]
        a=response(block)
        current=[]
        for item in targets:
            subset=[r for r in block if r['geometry']==g and r['candidate']==item['candidate']]
            for rec in subset:
                np.testing.assert_allclose(angles(rec),[float(item['alpha']),float(item['beta'])],rtol=0,atol=1e-12)
            value=energy(matrices[g],measurements(subset,a))
            delta=value-float(item['energy_eV'])
            assert abs(delta)<1e-10
            current.append(dict(stage=stage,session=run,geometry=g,candidate=item['candidate'],
                                alpha_rad=item['alpha'],beta_rad=item['beta'],energy_eV=value,
                                residual_eV=delta))
        ix=int(np.argmin([s['energy_eV'] for s in current]))
        for j,item in enumerate(current):
            item['selected']=int(ix==j)
            assert item['selected']==int(targets[j]['selected'])
        scores.extend(current)
        if run=='3':
            winners[stage,g]=[float(targets[ix][k]) for k in ('alpha','beta')]
    assert len(scores)==95
    write(out/'example1_training.csv',scores)
    return winners


def main(records,out):
    out.mkdir(parents=True,exist_ok=True)
    matrices={g:np.array(m) for g,m in json.loads((records/'projected_matrices_eV.json').read_bytes()).items()}
    codes=json.loads((records/'circuits.json').read_bytes())
    jobs=rows(records/'example1_jobs.csv')
    for rec in jobs:
        rec['counts']=np.array([int(rec[f'n{i:04b}']) for i in range(16)])
    winners=feedback(records,jobs,matrices,out)
    details=[]
    differences=[]
    for stage,run in [('initial','4'),('final','1'),('final','2'),('final','3')]:
        block=[r for r in jobs if r['stage']==stage and r['session']==run]
        a=response(block)
        tag='pre_retraining' if stage=='initial' else 'run_'+run
        for g in GEOMETRIES:
            selected=[r for r in block if r['geometry']==g and r['role'] in
                      ('pre_retrain_measurement','final_measurement')]
            expected=winners['retrain' if stage=='final' and g=='treated_TS' else 'initial',g]
            p=measurements(selected,a)
            nominal={}
            replay={}
            for r in selected:
                basis=r['setting']
                np.testing.assert_allclose(angles(r),expected,atol=1e-12,rtol=0)
                nominal[basis]=design(expected,basis)[RAILS]
                v=simulate(codes[r['circuit_sha256']])[RAILS]
                if basis in replay:
                    np.testing.assert_allclose(replay[basis],v,atol=1e-10,rtol=0)
                replay[basis]=v
            k=matrices[g]
            details.append(dict(estimate=tag,geometry=g,alpha_rad=expected[0],beta_rad=expected[1],
                                **entries(k,p),measured_eV=energy(k,p),nominal_eV=energy(k,nominal),
                                recorded_gates_eV=energy(k,replay),
                                nominal_excess_meV=1000*(energy(k,nominal)-np.linalg.eigvalsh(k)[0])))
        contrast=lambda key: 1000*np.dot([-1,1,1,-1],[r[key+'_eV'] for r in details[-4:]])
        differences.append(dict(estimate=tag,**{k+'_meV':contrast(k) for k in
                                              ['measured','nominal','recorded_gates']}))
    differences.append(dict(estimate='three_run_mean',**{k:np.mean([r[k] for r in differences[1:]])
                             for k in differences[0] if k!='estimate'}))
    for r,expected in zip([differences[0],differences[-1]],
                          [[61.201629,60.580834,61.920785],[60.766554,61.152470,61.048385]]):
        np.testing.assert_allclose(list(r.values())[1:],expected,atol=1e-6,rtol=0)
    write(out/'example1_eq5.csv',details)
    write(out/'example1_contrasts.csv',differences)
    print('Example 1 verified all 95 scores, 15 selections and both gate replays.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    main(args.records,args.out)
