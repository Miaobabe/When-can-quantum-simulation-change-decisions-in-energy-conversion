"""Reconstruct example 1 from the native-depth histograms and rebuilt matrices."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import audit_qcis
import bootstrap_example1
import check_matched_control
import replay_example1 as re

HERE = Path(__file__).resolve().parent

def write_json(dest, obj):
    dest.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n', encoding='utf-8')

def decompose(models, out, summary):
    """Expose the steps of Eq. (5). Calibrate before conditioning on excitation number."""
    rows, measurements, calibrations = [], [], []
    for session in summary['sessions']:
        n = session['session']
        run = re.load(HERE / f'runs/four_geometry_all_zne/session{n}/hardware/counts.json')
        A = re.response(run['records'])
        for i, a in enumerate(A):
            calibrations.append([n, format(i, '04b'), *a])
        endpoints = [r for r in run['records'] if r.get('fold') == 1 and r.get('role','endpoint') == 'endpoint']
        for r in run['records']:
            if r['basis'] == 'cal':
                p = audit_qcis.simulate(r['qcis'])
                np.testing.assert_allclose(p, np.eye(16)[r['truth']], rtol=0, atol=1e-12)
        for g in re.GEOMETRIES:
            subset = [r for r in endpoints if r['geometry'] == g]
            P = {}
            for b in sorted({r['basis'] for r in subset}):
                group = [r for r in subset if r['basis'] == b]
                shots = sum(r['shots'] for r in group)
                counts = np.sum([r['counts'] for r in group], axis=0)
                p = np.linalg.solve(A, counts / shots)
                mass = p[re.RAILS].sum()
                if mass <= 0:
                    raise ValueError('Invalid one-excitation weight.')
                P[b] = p[re.RAILS] / mass
                cz = {sum(line.startswith('CZ ') for line in r['qcis'].splitlines()) for r in group}
                if cz != {6 if b=='Z' else 8}:
                    raise ValueError(f'Unexpected entangler count {cz}')
                measurements.append([n,g,b,shots,next(iter(cz)),shots-counts[re.RAILS].sum(),mass,*P[b]])
            def pair(b,i):
                return P[b][i] - P[b][i+1]
            c12 = (pair('positive',0)-pair('negative',0))/2 if 'positive' in P else pair('left',0)
            c23, c34 = pair('odd',1),pair('right',2)
            K = np.array(models[g]['matrix_eV'])
            z = P['Z']
            w = z[1:].sum()
            a, b = K[0,0], K[0,1] * c12/(2*np.sqrt(z[0]*w))
            h = (np.diag(K)[1:] @ z[1:] + K[1,2]*c23 + K[2,3]*c34) / w
            E = (a+h-np.hypot(a-h,2*b))/2
            np.testing.assert_allclose(E,session['native_endpoint_energy_eV'][g],atol=1e-11,rtol=0)
            rows.append([n,g,*z,w,c12,c23,c34,a,b,h,E,1000*(E-a)])
    for name, labels, data in [
            ('eq5_by_run.csv','session geometry z1 z2 z3 z4 w c12 c23 c34 M11_eV M12_eV M22_eV energy_eV correction_meV',rows),
            ('basis_weights.csv','session geometry basis shots cz_count outside_raw corrected_mass p1 p2 p3 p4',measurements),
            ('readout_matrices.csv','session observed ' + ' '.join(f'input_{i:04b}' for i in range(16)),calibrations)]:
        with (out/name).open('w', newline='', encoding='utf-8') as f:
            writer=csv.writer(f)
            writer.writerow(labels.split())
            writer.writerows(data)

def main(args):
    models_dir = args.models.resolve()
    out = args.out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    X = re.analyze(HERE, models_dir, out/'jobs.csv')
    q = audit_qcis.run(HERE, models_dir, out)
    native = [g for g in q['groups'] if g['fold']==1 and g['role']=='endpoint']
    discrepancy = sum(g['discrepant_jobs'] for g in native)
    if len(native)!=3 or discrepancy!=24 or q['measurement_jobs']!=680 or q['discrepant_jobs']!=80:
        raise ValueError("The instruction audit differs from the deposited experimental record.")
    for s in X['sessions']:
        if not s['raw_file_digest_matches_original_receipt']:
            raise ValueError("Session counts differ from archived receipt.")
    P=X['pooled_raw_fractions']
    for key,n,total in [('raw_outside_unary_Z',47520,96000),('raw_outside_unary_all_settings',232522,408000)]:
        if (P[key]['outside'], P[key]['shots']) != (n,total):
            raise ValueError('Unexpected raw one-excitation fraction.')
    X['mean_nominal_meV']=float(np.mean([m['label_contrast_meV'] for m in native]))
    X['mean_stored_circuit_meV']=float(np.mean([m['archived_qcis_contrast_meV'] for m in native]))
    X['n_mismatched_native_endpoint_jobs']=discrepancy
    X['calibration_assignment_percent']={k:100*float(np.mean([s['empirical_marginal_assignment_correct_probability'][k] for s in X['sessions']])) for k in X['sessions'][0]['empirical_marginal_assignment_correct_probability']}
    X['note']='Nominal values use the angle labels. Stored QCIS controls and the measured mixed-setting estimator are separate. No angle correction was made.'
    write_json(out/'summary.json',X)
    decompose(re.load(models_dir/'projected_from_vqe.json'),out,X)
    write_json(out/'separate_control.json', check_matched_control.run(HERE, models_dir))
    if args.intervals:
        boot=bootstrap_example1.bootstrap(HERE,models_dir,5000,20261224)
        gap=max(abs(x) for s in boot['sessions'] for x in s['independent_minus_archive_endpoints_meV'])
        boot['max_endpoint_deviation_meV']=gap
        write_json(out/'bootstrap_check.json',boot)
        print(f'New independent resampling, max difference from stored endpoints = {gap:.6f} meV')
    print(f"Example 1 | mean = {X['mean_native_contrast_meV']:.6f} meV | nominal = {X['mean_nominal_meV']:.6f} | stored instructions = {X['mean_stored_circuit_meV']:.6f}")
    print('Original histograms retained for 204 native endpoint jobs. 24 contain different angles from the labels.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--models',type=Path,required=True,help='Directory produced by model/run.py')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--intervals',action='store_true')
    main(ap.parse_args())
