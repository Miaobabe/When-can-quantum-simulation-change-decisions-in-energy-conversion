import numpy as np
from .core import *
from .readout import response_fit
def corrected_metrics(counts,matrix):
    energies={};reference={}
    for block in range(4):
        ref=[response_fit(matrix,counts[f'eval_b{block}_reference_{b}']/SHOTS) for b in BASES]
        for name,t in MODEL['t'].items():
            reference[block,name]=float(sum(p@w for p,w in zip(ref,weights(t))))
            for variant in ('old','new'):
                fitted=[response_fit(matrix,counts[f'eval_b{block}_{name}_{variant}_{b}']/SHOTS) for b in BASES]
                energies[block,name,variant]=float(sum(p@w for p,w in zip(fitted,weights(t))))
    metrics={}
    for variant in ('old','new'):
        for name in NAMES:
            metrics[f'{variant}_{name}']=float(np.mean([energies[b,name,variant] for b in range(4)]))
        metrics[variant+'_contrast']=float(sum(s*metrics[f'{variant}_{n}'] for n,s in zip(NAMES,PROJECTION_SIGNS)))
    metrics['mean_gain']=float(np.mean([metrics['old_'+n]-metrics['new_'+n] for n in NAMES]))
    for name in NAMES:
        metrics['reference_lowering_new_'+name]=float(np.mean([
            reference[b,name]-energies[b,name,'new'] for b in range(4)]))
    return metrics
