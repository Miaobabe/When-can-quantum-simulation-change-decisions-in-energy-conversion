"""Cross-check the two independent solvers and emit data used by the manuscript figures."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]

def load(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def csvout(p, header, rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)

def close(x,y,tol=1e-8):
    np.testing.assert_allclose(x,y,rtol=0,atol=tol)

def analyze(out):
    one=load(out/'example1/summary.json')
    two=load(out/'example2/summary.json')
    training=load(out/'training/training_summary.json')['searches']
    D=two['contrasts_meV']
    table=read(out/'table3_points.csv')
    lookup={(int(row['example']),row['row'],row['column']):float(row['computed']) for row in table}
    val=lambda n,metric:lookup[n,'Difference',metric]
    full=val(1,'exact')
    hardware=one['mean_native_contrast_meV']
    close(hardware,val(1,'measured'))
    close(one['mean_nominal_meV'],val(1,'nominal_without_noise'))
    close(one['mean_stored_circuit_meV'],val(1,'archived_qcis_without_noise'))
    close(training['retraining']['nominal_ideal_contrast_meV'],one['mean_nominal_meV'])
    close(training['initial']['archived_session4_contrast_meV'],one['pre_retraining_contrast_meV'])
    for session in one['sessions']:
        for key,angles in session['lock_angles_rad'].items():
            close(angles,training['retraining']['selected_angles_rad'][key])
    for m in ['exact','hardware_ideal','raw','pre','post']:
        close(D[m],val(2,'angles_found' if m=='hardware_ideal' else m))
    geo=read(out/'model/geometry.csv')
    disp=read(out/'model/displacements.csv')
    t=next(r for r in disp if float(r['displacement_A'])==.360)
    close(float(t['contrast_meV']),full)
    close([float(disp[0]['bare_t_eV']),float(t['bare_t_eV']),float(disp[0]['coated_t_eV']),float(t['coated_t_eV'])],
          list(two['rebuilt_hoppings_eV'].values()),1e-10)
    geom_rows=[[g['surface'],g['Co'],g['oxygen'],g['distance_A'],t['displacement_A']] for g in geo if g['direction']=='+z']
    csvout(out/'figure4a_geometry.csv','surface cobalt_site top_oxygen distance_A displacement_A',geom_rows)
    stored=load(ROOT/'example2/original_code_and_data/data/reference/endpoint.json')['corrected_metrics']
    source='bootstrap rerun' if 'bootstrap' in two else 'archived bootstrap'
    if 'bootstrap' in two:
        cis=two['bootstrap']['contrast_intervals_meV']
    else:
        cis={r['calibration']:[1000*r[k] for k in ['bootstrap95_low_eV','bootstrap95_high_eV']]
             for r in stored if r['metric']=='new_contrast'}
    cis['raw']=two['raw_interval_meV']
    reported={'raw':[-79.8,170.2],'pre':[-62.4,202.6],'post':[-80.4,193.3]}
    comparisons=[]
    for metric in ['raw','pre','post']:
        for which,v,tgt in zip(('lower','upper'),cis[metric],reported[metric]):
            close(v,tgt,.05000001)
            comparisons.append([2,metric,which,v,tgt,'normal from counts' if metric=='raw' else source,'pass'])
    csvout(out/'table3_intervals.csv','example column bound value_meV printed_meV method check',comparisons)

    # Published intervals for example 1 are distinct from a new Monte Carlo check.
    rows=[]
    for label,k in [('One state','starting_state'),('Two states','two_states'),('Four states','four_states')]:
        rows.append(['B',label,val(1,k),'','','classical'])
    for item in one['sessions']:
        rows.append(['B','Run '+str(item['session']),item['native_contrast_meV'],
                     *item['archived_native_contrast_shot_CI95_meV'],'archived bootstrap'])
    rows.extend([['B','Mean',hardware,*one['two_sided_t_interval_meV'],'Student t, df=2'],
                 ['B','Exact',full,'','','CASCI'],
                 ['C','Full model',full,'','','CASCI'],['C','Reduced model',D['exact'],'','','CASCI'],
                 ['C','Trained angles',D['hardware_ideal'],'','','noiseless']])
    for label,k in [('Raw counts','raw'),('Pre-run','pre'),('Post-run','post')]:
        rows.append(['C',label,D[k],*cis[k],'normal from counts' if k=='raw' else source])
    csvout(out/'figure4bc.csv','panel series contrast_meV low95_meV high95_meV source',rows)
    errors=[abs(hardware-full),D['exact']-full,D['exact']-D['hardware_ideal'],two['raw_se_meV']]
    labels=['Example 1 absolute error','Example 2 reduction shift','Example 2 training shortfall','Example 2 raw standard error']
    csvout(out/'figure5_vqe.csv','panel quantity value unit',
           [['A',k,v,'meV'] for k,v in zip(labels,errors)]+[['C','Physical qubits per experiment',4,'qubits']])
    halfwidth=np.ptp(one['two_sided_t_interval_meV'])/2
    details=[]
    def check(tag,x,y,d,unit='meV'):
        close(x,y,0.5*10**(-d)+1e-10)
        details.append([tag,x,f'{y:.{d}f}',unit,'pass'])
    for item,desired in zip(one['sessions'],[(60.753,60.687,60.820),(60.782,60.713,60.853),(60.765,60.696,60.835)]):
        for label,x,y in zip(['estimate','archived low','archived high'],[item['native_contrast_meV'],*item['archived_native_contrast_shot_CI95_meV']],desired):
            check('Run '+str(item['session'])+' '+label,x,y,3)
    for label,x,y in zip(['Student low','Student high'],one['two_sided_t_interval_meV'],[60.731,60.802]):
        check(label,x,y,3)
    for tag,v,target,digits in zip(labels,errors,[.38,9.285,19.017,63.8],[2,3,3,1]):
        check(tag,v,target,digits)
    for metric,tgt,digits in [('ideal_grid',70.433,3),('local_ideal',70.06,2),('cloud_ideal',70.72,2)]:
        check('Example 2 '+metric,D[metric],tgt,digits)
    for search,target in [('initial',.611),('retraining',.039)]:
        check(search+' excess above projected minimum',training[search]['nominal_ideal_stretched_SrO_excess_meV'],target,3)
    check('Early contrast from archived scores',one['pre_retraining_contrast_meV'],61.202,3)
    check('Archived circuit replay',one['mean_stored_circuit_meV'],61.048,3)
    check('Three Krylov states',float(read(out/'model/krylov.csv')[2]['contrast_meV']),61.091,3)
    check('Contrast at 0.358 A',float(next(x['contrast_meV'] for x in disp if float(x['displacement_A'])==.358)),60.991,3)
    for i,(r,tgt) in enumerate(zip(geom_rows,[1.8612,1.8882])):
        check(r[0]+' bond length',float(r[3]),tgt,4,'angstrom')
    for k,y in [('bare_ratio',53.9),('coated_ratio',54.3)]:
        check(k,100*float(t[k]),y,1,'percent')
    for idx, rates, targets in [(1,one['calibration_assignment_percent'],[94.83,96.95,91.30,97.61]),
                                (2,two['assignment_by_qubit'],[94.98,96.86,94.90,97.65])]:
        for q,y in zip(['58','64','59','65'],targets):
            x=rates['Q'+q] if idx==1 else 100*rates[q]
            check(f'Example {idx} Q{q} correct assignment',x,y,2,'percent')
    for key,target in [('raw_outside_unary_Z',49.50),('raw_outside_unary_all_settings',56.99)]:
        check(key,one['pooled_raw_fractions'][key]['fraction']*100,target,2,'percent')
    csvout(out/'methods_checks.csv','quantity computed printed unit check',details)
    data={'table3_point_values':sum(r['check']=='pass' for r in table),
          'table3_interval_endpoints_compared':len(comparisons),'calibrated_intervals_source':source,
          'other_numeric_checks':len(details),'example1_measured_vs_full_model_abs_meV':errors[0],
          'example1_mean_interval_halfwidth_meV':halfwidth,'error_over_halfwidth':errors[0]/halfwidth,
          'example1_nominal_minus_stored_QCIS_meV':one['mean_nominal_meV']-one['mean_stored_circuit_meV'],
          'example1_stored_QCIS_minus_measured_meV':one['mean_stored_circuit_meV']-hardware,
          'example2_shots_multiplier':(two['raw_se_meV']/13.16)**2,
          'example2_extrapolated_final_shots':two['estimated_shots_at_13_16_meV'],
          'example2_interval_endpoints_recomputed':two.get('bootstrap',{}).get('checked_endpoints',0),
          'example1_max_bootstrap_endpoint_gap_meV':None}
    if (out/'example1/bootstrap_check.json').exists():
        data['example1_max_bootstrap_endpoint_gap_meV']=load(out/'example1/bootstrap_check.json')['max_endpoint_deviation_meV']
    (out/'checks.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(f'Checked the six Table 3 interval endpoints ({source}) and {len(details)} other reported quantities.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    analyze(ap.parse_args().out.resolve())
