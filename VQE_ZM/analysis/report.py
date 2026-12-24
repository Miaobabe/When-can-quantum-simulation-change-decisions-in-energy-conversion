"""Check every energy, hopping and energy contrast printed in r34 Table 3.

Use Python 3 with NumPy and SciPy. No online jobs or files are changed.
The printed references below are used only after the calculations.
"""
import argparse
import csv
from verify_records import rows, write
from analysis_two import contrast, GEOMETRIES
from qcis import GEOMETRIES as ORDER
import json
from pathlib import Path

import numpy as np


NAMES = ("Bare", "Bare stretched", "SrO", "SrO stretched")
FIRST = ("starting_state", "two_states", "four_states", "exact",
         "nominal_without_noise", "measured")
SECOND = ("hopping", "exact", "angles_found", "raw", "pre", "post")
SIGNS = np.array([-1., 1., 1., -1.])
# From r34, p.14, Table 3. Energies and hoppings in eV.
PRINTED_1 = np.array([
    [-23.525767, -23.526248, -23.526275, -23.526280, -23.526270, -23.525933],
    [-22.912637, -22.913325, -22.913387, -22.913395, -22.913370, -22.912875],
    [-23.477949, -23.478586, -23.478641, -23.478648, -23.478586, -23.478259],
    [-22.924972, -22.926708, -22.926877, -22.926911, -22.926838, -22.925967],
])
PRINTED_2 = np.array([
    [1.475129, -17.960382, -17.933165, -16.650242, -17.097644, -17.087560],
    [0.794643, -17.031490, -17.023779, -16.074793, -16.385614, -16.399852],
    [1.403411, -17.852493, -17.837823, -16.528087, -16.941116, -16.936339],
    [0.761990, -16.994034, -16.979852, -15.997849, -16.305013, -16.315163],
])
D1 = [60.152, 61.045, 61.124, 61.148, 61.152, 60.767]
D2 = [None, 70.433, 51.416, 45.2, 75.9, 66.5]


def read(path):
    return json.loads(path.read_bytes())


def export(path, headers, data):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f)
        w.writerow(headers.split())
        w.writerows(data)


def close(x,y,tol):
    np.testing.assert_allclose(x,y,rtol=0,atol=tol)


def main(records,out):
    model=out/'model'
    ref=read(model/'reference_ci.json')
    k=read(model/'projected_from_vqe.json')
    saved=read(records/'projected_matrices_eV.json')
    krylov=rows(model/'krylov.csv')
    data=rows(out/'example1_eq5.csv')
    first=[]
    gate=[]
    for g in ORDER:
        close(k[g]['matrix_eV'],saved[g],1e-8)
        group=[r for r in data if r['geometry']==g and r['estimate'].startswith('run_')]
        assert len(group)==3
        avg=lambda field:float(np.mean([float(r[field]) for r in group]))
        first.append([*[float(krylov[i][g]) for i in (0,1,3)],ref[g]['casci_eV'],
                      avg('nominal_eV'),avg('measured_eV')])
        gate.append(avg('recorded_gates_eV'))
    disp=rows(model/'displacements.csv')
    t=next(r for r in disp if float(r['displacement_A'])==.36)
    t0=next(r for r in disp if float(r['displacement_A'])==0.)
    ts=[float(v) for v in [t0['bare_t_eV'],t['bare_t_eV'],t0['coated_t_eV'],t['coated_t_eV']]]
    model2=read(records/'two_orbital_model.json')
    close(ts,[model2['t'][g] for g in GEOMETRIES],1e-10)
    second=rows(out/'example2_energies.csv')
    assert [r['geometry'] for r in second]==list(GEOMETRIES)
    second=[[v]+[float(r[col+'_eV']) for col in ('exact','ideal','raw','pre','post')]
            for v,r in zip(ts,second)]
    checks=[]
    values={}
    for n,table,columns,expected,d in [(1,first,FIRST,PRINTED_1,D1),(2,second,SECOND,PRINTED_2,D2)]:
        table=np.array(table)
        for i,key in enumerate([*NAMES,'Difference']):
            for j,col in enumerate(columns):
                if i==4 and d[j] is None:
                    continue
                x=table[i,j] if i<4 else contrast(table[:,j])
                y=expected[i,j] if i<4 else d[j]
                digits=6 if i<4 else 1 if n==2 and j>=3 else 3
                close(x,y,0.5*10**(-digits)+1e-12)
                if i==4:
                    values[n,col]=x
                checks.append([n,key,col,'eV' if i<4 else 'meV',x,y,x-y,'pass'])
    assert len(checks)==59
    for name,v in zip([*NAMES,'Difference'],[*gate,contrast(gate)]):
        checks.append([1,name,'archived_qcis_without_noise','meV' if name=='Difference' else 'eV',
                       v,'','','supplementary'])
    export(out/'table3_points.csv','example row column unit computed printed_r34 computed_minus_printed check',checks)

    it1={r['estimate']:r for r in rows(out/'example1_intervals.csv')}
    it2={r['method']:r for r in rows(out/'example2_intervals.csv')}
    limits=[]
    for col,bounds in {'raw':[-79.8,170.2],'pre':[-62.4,202.6],'post':[-80.4,193.3]}.items():
        for key,field,y in zip(['lower','upper'],['low95_meV','high95_meV'],bounds):
            v=float(it2[col][field])
            close(v,y,.05)
            limits.append([2,col,key,v,y,it2[col]['interval_source'],'pass'])
    export(out/'table3_intervals.csv','example column bound value_meV printed_meV method check',limits)
    geo=[[r['surface'],r['Co'],r['oxygen'],r['distance_A'],t['displacement_A']]
         for r in rows(model/'geometry.csv') if r['direction']=='+z']
    assert len(geo)==2
    export(out/'figure4a_geometry.csv','surface cobalt_site top_oxygen distance_A displacement_A',geo)
    panels=[]
    for name,key in [('One state','starting_state'),('Two states','two_states'),('Four states','four_states')]:
        panels.append(['B',name,values[1,key],'','','classical'])
    extra=[]
    def audit(tag,x,target,places,unit='meV'):
        close(float(x),target,0.5*10**(-places)+1e-12)
        extra.append([tag,x,target,unit,'pass'])
    mean=it1['three_run_mean']
    for i,(key,targets) in enumerate(zip(['run_1','run_2','run_3','three_run_mean'],
                [[60.753,60.687,60.820],[60.782,60.713,60.853],[60.765,60.696,60.835],[60.767,60.731,60.802]])):
        r=it1[key]
        trio=[float(r[x]) for x in ('contrast_meV','lower95_meV','upper95_meV')]
        for label,x,y in zip(['estimate','lower','upper'],trio,targets):
            audit('Example 1 '+key+' '+label,x,y,3)
        panels.append(['B','Run '+str(i+1) if i<3 else 'Mean',*trio,r['method']])
    full,obs,nom=values[1,'exact'],values[1,'measured'],values[1,'nominal_without_noise']
    close(obs,float(mean['contrast_meV']),1e-8)
    ex2=read(out/'example2_summary.json')
    panels.extend([['B','Exact',full,'','','CASCI'],['C','Full model',full,'','','CASCI'],
                   ['C','Reduced model',values[2,'exact'],'','','CASCI'],
                   ['C','Trained angles',values[2,'angles_found'],'','','noiseless']])
    for name,key in [('Raw counts','raw'),('Pre-run','pre'),('Post-run','post')]:
        r=it2[key]
        panels.append(['C',name,values[2,key],r['low95_meV'],r['high95_meV'],r['interval_source']])
    export(out/'figure4bc.csv','panel series contrast_meV low95_meV high95_meV source',panels)
    errors=[abs(obs-full),values[2,'exact']-full,values[2,'exact']-values[2,'angles_found'],ex2['raw_se_meV']]
    labels=['Example 1 absolute error','Example 2 reduction shift','Example 2 training shortfall','Example 2 raw standard error']
    export(out/'figure5_vqe.csv','panel quantity value unit',
           [['A',label,v,'meV'] for label,v in zip(labels,errors)]+[['C','Physical qubits per experiment',4,'qubits']])
    for label,x,y,digits in zip(labels,errors,[.381,9.285,19.017,63.8],[3,3,3,1]):
        audit(label,x,y,digits)
    for i,x in enumerate([-23.525895,-22.912870,-23.478206,-22.926383]):
        audit('S1 pre-retraining '+NAMES[i],data[i]['measured_eV'],x,6,'eV')
    for tag,r,targets in [('initial',0,[61.201629,60.580834,61.920785]),('final',-1,[60.766554,61.152470,61.048385])]:
        line=rows(out/'example1_contrasts.csv')[r]
        for k,y in zip(('measured_meV','nominal_meV','recorded_gates_meV'),targets):
            audit('S2 '+tag+' '+k,line[k],y,6)
    audit('Nominal minus actual-gate replay',nom-contrast(gate),.104,3)
    audit('Actual-gate replay minus measurement',contrast(gate)-obs,.282,3)
    audit('Nominal minus measurement',nom-obs,.386,3)
    audit('Nominal stretched SrO excess before',data[3]['nominal_excess_meV'],.611,3)
    audit('Nominal stretched SrO excess after',data[7]['nominal_excess_meV'],.039,3)
    audit('Three Krylov states',krylov[2]['contrast_meV'],61.091,3)
    audit('Contrast at 0.358 angstrom',next(r['contrast_meV'] for r in disp if float(r['displacement_A'])==.358),60.991,3)
    for row,target in zip(geo,[1.8612,1.8882]):
        audit(row[0]+' bond length',row[3],target,4,'angstrom')
    audit('Example 2 ideal search',ex2['contrasts_meV']['ideal_grid'],70.433,3)
    for mode,tgt in [('local',70.06),('cloud',70.72)]:
        v=[float(r['ideal_at_selected_angles_eV']) for r in rows(out/'simulator_controls.csv') if r['mode']==mode]
        audit('Example 2 '+mode+' simulator',contrast(v),tgt,2)
    audit('Calibration mean total variation',ex2['calibration_mean_total_variation'],.0251,4,'fraction')
    for key,targets in [('raw',[-79.826,170.247]),('pre',[-62.398,202.622]),('post',[-80.417,193.319])]:
        for name,y in zip(['low95_meV','high95_meV'],targets):
            audit('S2 '+key+' '+name,it2[key][name],y,3)
    export(out/'methods_checks.csv','quantity computed printed unit check',extra)
    summary=dict(table3_point_values=59,table3_interval_limits=len(limits),
                 methods_checks=len(extra),device_checks=len(rows(out/'device_checks.csv')),
                 example1_exact_meV=full,example1_measured_meV=obs,example1_nominal_meV=nom,
                 example1_recorded_gates_meV=contrast(gate),example2_contrasts_meV=ex2['contrasts_meV'],
                 example2_calibrated_intervals=ex2['calibrated_interval_source'],
                 example2_estimated_final_shots_at_13_16_meV=ex2['estimated_shots_at_13_16_meV'])
    (out/'checks.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    print(f'All 59 Table 3 point values, six interval limits and {len(extra)} methods checks passed.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    main(args.records,args.out)
