"""Reconstruct the histograms and compare three forms of each submitted circuit."""
from pathlib import Path
import argparse
import hashlib
import csv
import json
import math
from collections import Counter
from functools import lru_cache

import numpy as np
from qcis import design, simulate, phase_angles

EDGES = {'G6458':('Q58','Q64'), 'G6459':('Q64','Q59'), 'G6559':('Q59','Q65')}
WIRES = {1:'65 59 64 58', 2:'58 64 59 65'}

def rows(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))

def write(path, data):
    with path.open('w',encoding='utf8',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

def index(data):
    out = {x['job_id']: x for x in data}
    if len(data) != len(out):
        raise ValueError('Repeated job ID')
    return out

@lru_cache(maxsize=None)
def normalized(code, backend):
    """In this export the backend prints the negative of the submitted RZ parameter."""
    ops = []
    for line in code.splitlines():
        name, target, *args = line.split()
        if name == 'RZ':
            ops.append((name, target, (-1 if backend else 1)*float(args[0])))
        elif name == 'CZ':
            sites = EDGES[target] if target.startswith('G') else (target,args[0])
            ops.append((name,tuple(sorted(sites))))
        else:
            if name not in ('X2M','X2P','Y2P','M') or args:
                raise ValueError('Unexpected instruction '+line)
            ops.append((name,target))
    return ops

def compare(ref, other):
    if len(ref)!=len(other):
        raise ValueError('Circuit length changed')
    for x,y in zip(ref,other):
        if x != y and not (x[0]=='RZ' and x[:2]==y[:2] and math.isclose(x[2],y[2],abs_tol=1e-11,rel_tol=0)):
            raise ValueError(f'Gate mismatch {x} and {y}')

def audit(records, out):
    out.mkdir(parents=True, exist_ok=True)
    mapping = index(rows(records/'circuit_index.csv'))
    streams = index(rows(records/'shots.csv'))
    codes = {}
    for f in ('circuits.json','compiled_circuits.json'):
        for key,text in json.loads((records/f).read_bytes()).items():
            assert hashlib.sha256(text.encode()).hexdigest()==key
            codes[key]=text
    used=set()
    checked=set()
    anomalies=[]
    stats=[]
    for n,total in [(1,1471),(2,436)]:
        jobs = index(rows(records/f'example{n}_jobs.csv'))
        assert len(jobs)==total and set(jobs).isdisjoint(checked)
        checked.update(jobs)
        num = 0
        for jid,r in jobs.items():
            s = streams[jid]
            m = mapping[jid]
            assert int(m['example']) == n == int(s['example'])
            assert s['physical_order']==WIRES[n]
            h=s['shots_hex']
            assert len(h)==int(r['shots'])
            num+=len(h)
            # One outcome per hex digit in the physical order given by the first row of the export.
            counts=Counter(h)
            hist=[counts[format(i,'x')] for i in range(16)]
            if sum(hist)!=len(h) or hist!=[int(r[f'n{i:04b}']) for i in range(16)]:
                raise ValueError('Raw shots do not match histogram '+jid)
            assert m['submitted_sha256']==r['circuit_sha256']
            keys = [m[x+'_sha256'] for x in ('submitted','mapped','backend')]
            used.update(keys)
            code, mapped, backend = [codes[k] for k in keys]
            ref=normalized(code,False)
            compare(ref,normalized(mapped,False))
            compare(ref,normalized(backend,True))
            measurements = ' '.join(op[1][1:] for op in ref if op[0]=='M')
            assert measurements==WIRES[n]
            depth = Counter()
            for op in ref:
                if op[0]=='M':
                    continue
                wires=op[1] if op[0]=='CZ' else [op[1]]
                layer=max(depth[q] for q in wires)+1
                for q in wires:
                    depth[q]=layer
            cz=sum(op[0]=='CZ' for op in ref)
            if n==1 and r['setting']!='cal':
                label=np.array([float(r['label_alpha']),float(r['label_beta'])])
                actual=np.array([float(r['gate_alpha']),float(r['gate_beta'])])
                native=simulate(code)
                np.testing.assert_allclose(native,design(actual,r['setting']),atol=1e-10,rtol=0)
                if r['setting'] in ('positive','negative'):
                    np.testing.assert_allclose(phase_angles(code),actual,atol=1e-11,rtol=0)
                gap=max(abs(native-design(label,r['setting'])))
                assert int(gap>1e-10)==int(r['angle_mismatch'])
                if gap>1e-10:
                    anomalies.append({k:r[k] for k in ('job_id','stage','session','role','geometry','setting',
                                                       'block','label_alpha','label_beta','gate_alpha','gate_beta','shots')})
                if r['role']=='final_measurement':
                    assert cz==(6 if r['setting']=='Z' else 8)
            if n==2 and r['role']=='final_measurement':
                assert cz==3 and max(depth.values())=={'Z':14,'X':16,'Y':17}[r['setting']]
            stats.append(dict(example=n,job_id=jid,role=r['role'],setting=r['setting'],cz=cz,
                              gates=len(ref)-4,depth_before_readout=max(depth.values(),default=0)))
        print(f'Example {n} verified {len(jobs)} three-stage circuit records and {num:,} individual shots.')
    assert set(mapping)==set(streams)==checked and used==set(codes)
    subset=Counter(r['role'] for r in anomalies)
    assert subset==dict(training=38,pre_retrain_measurement=8,final_measurement=24,folded=24,control=32)
    write(out/'angle_discrepancies.csv',anomalies)
    write(out/'circuit_resources.csv',stats)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    audit(args.records,args.out)
