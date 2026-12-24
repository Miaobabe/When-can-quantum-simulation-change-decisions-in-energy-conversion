"""Three-sweep local and cloud simulator controls and independent feedback checks."""
import argparse
import json
from pathlib import Path

import numpy as np
from analysis_two import GEOMETRIES, BASES, weights_and_matrix, periodic_minimum, ideal_energy, contrast
from verify_records import rows, write


def run(records, out):
    model=json.loads((records/'two_orbital_model.json').read_bytes())
    raw=rows(records/'simulator_training.csv')
    report=[]
    for mode,shots,tgt in [('local',1024,70.06),('cloud',1000,70.72)]:
        freq={}
        for row in raw:
            if row['simulator']!=mode:
                continue
            counts=np.array([int(row[f'n{i:04b}']) for i in range(16)])
            assert counts.min()>=0 and counts.sum()==int(row['shots'])==shots
            freq[row['circuit']]=counts/shots
        assert len(freq)==288
        energies=[]
        for g in GEOMETRIES:
            weights,matrix=weights_and_matrix(model,g)
            pair=np.array([np.pi,0.])
            for sweep in range(3):
                for axis in range(2):
                    deg=axis+1
                    angles=np.linspace(-np.pi,np.pi,2*deg+1,endpoint=False)
                    costs=[]
                    for j in range(len(angles)):
                        key=f'{g}_s{sweep}_a{axis}_j{j}_'
                        costs.append(sum(w@freq[key+b] for b,w in zip(BASES,weights)))
                    pair[axis]=periodic_minimum(angles,np.asarray(costs),deg)
            value=ideal_energy(pair,matrix)
            energies.append(value)
            report.append(dict(mode=mode,geometry=g,shots_per_circuit=shots,theta_rad=pair[0],
                               omega_rad=pair[1],ideal_at_selected_angles_eV=value))
        difference=contrast(energies)
        np.testing.assert_allclose(difference,tgt,atol=.005,rtol=0)
        print(f'{mode} simulator at selected angles {difference:.6f} meV, {shots*288:,} training shots.')
    write(out/'simulator_controls.csv',report)
    replay=rows(out/'example2_updates.csv')
    observed=rows(records/'example2_update_log.csv')
    assert len(replay)==len(observed)==24
    for actual,expected in zip(replay,observed):
        for key in ('geometry','sweep','axis'):
            assert actual[key]==expected[key]
        for key in ('theta','omega','ideal_at_update_eV','exact_ground_eV'):
            np.testing.assert_allclose(float(actual[key]),float(expected[key]),atol=1e-11,rtol=0)
    print('Verified all 24 Example 2 feedback updates against the archived training log.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run(args.records,args.out)
