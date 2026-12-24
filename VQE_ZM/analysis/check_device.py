"""Verify the hardware and timing quantities in Supplementary Methods S3.

All checks are offline. Platform timestamps have no UTC offset. The export time
of a snapshot is a separate UTC field. Never infer processor time by subtraction.
"""
import argparse
import csv
from datetime import datetime
from decimal import Decimal, ROUND_HALF_UP
from math import fsum
from pathlib import Path


QUBITS = ('Q58', 'Q64', 'Q59', 'Q65')
WORDS = [f'{n:04b}' for n in range(16)]


def read_csv(file):
    with file.open(encoding='utf-8', newline='') as source:
        return list(csv.DictReader(source))


def require(test, reason):
    if not test:
        raise ValueError(reason)


def verify(records, out):
    checks = []

    def compare(example, item, metric, observed, reported, units=''):
        # Keep the underlying precision and compare only at the precision in S3.
        if units:
            # Use decimal half-up rounding, including 17.9305 us on Q65.
            digits = {'%': 2, 'us': 3, 's': 3, 'shots': 0}[units]
            increment = Decimal(1).scaleb(-digits)
            rounded = str(Decimal(str(observed)).quantize(increment, rounding=ROUND_HALF_UP))
            expected = f'{reported:.{digits}f}'
        else:
            rounded = str(observed)
            expected = str(reported)
        status = 'pass' if rounded == expected else 'FAIL'
        checks.append(dict(example=example, item=item, metric=metric, unit=units,
                           observed=observed, displayed=rounded, expected=expected,
                           check=status))

    qdata = read_csv(records / 'device_qubits.csv')
    cdata = read_csv(records / 'device_couplers.csv')
    shots = read_csv(records / 'device_snapshots.csv')

    for ex in (1, 2):
        entries = read_csv(records / f'example{ex}_jobs.csv')
        # S3 describes the three final acquisitions of Example 1 and the whole
        # second experiment. Each Example 1 acquisition also contains controls.
        if ex == 1:
            entries = [r for r in entries if r['stage'] == 'final']
        require(len({r['job_id'] for r in entries}) == len(entries), 'Duplicate job')
        day = ('2026-11-29', '2026-11-20')[ex-1]
        tag = ('2026-11-29 16:52:35', '2026-11-18 13:56:35')[ex-1]
        snapshots = [s for s in shots if int(s['example']) == ex]
        runs = (1, 2, 3) if ex == 1 else (1,)
        require(sorted(int(s['run']) for s in snapshots) == list(runs), 'Missing run')
        for s in snapshots:
            require(s['processor'] == 'gd_qc1' and s['calibration_tag'] == tag,
                    'Unexpected device or calibration tag')
            require(s['physical_qubits'] == '66' and s['disabled_qubits'] == 'Q22 Q24',
                    'Unexpected device configuration')
        for row in entries:
            start = datetime.fromisoformat(row['start'])
            end = datetime.fromisoformat(row['end'])
            require(start.date().isoformat() == end.date().isoformat() == day,
                    'Unexpected acquisition date')
            require(start.tzinfo is None and end.tzinfo is None, 'Unexpected timezone')
            require(row['calibration_tag'] == tag, 'Job calibration tag differs')
            if ex == 1:
                require((start > end) == bool(int(row['time_reversed'])), 'Time flag differs')
            counts = [int(row['n'+word]) for word in WORDS]
            require(min(counts) >= 0 and sum(counts) == int(row['shots']), 'Invalid histogram')

        compare(ex, 'gd_qc1', 'physical_qubits', int(snapshots[0]['physical_qubits']), 66)
        compare(ex, 'gd_qc1', 'acquisition_date', entries[0]['start'][:10], day)
        compare(ex, 'gd_qc1', 'calibration_tag', entries[0]['calibration_tag'], tag)
        compare(ex, 'acquisition', 'jobs_including_controls', len(entries), (776, 436)[ex-1])
        compare(ex, 'acquisition', 'batches', sum(int(s['batches']) for s in snapshots),
                (46, 18)[ex-1])

        assignment = [[] for _ in QUBITS]
        for run in runs:
            subset = [r for r in entries if int(r.get('session', 1)) == run]
            snapshot = next(s for s in snapshots if int(s['run']) == run)
            require(len(subset) == int(snapshot['jobs']), 'Snapshot job count differs')
            # Each supplied batch uses one pair of clock labels. The batch count
            # in device_snapshots.csv comes from distinct archived receipt IDs.
            require(len({(r['start'], r['end']) for r in subset}) == int(snapshot['batches']),
                    'Clock-label count differs from number of recorded batches')
            cal = [r for r in subset if r['role'] == 'calibration']
            require(len(cal) == 32, 'Each run needs two full calibration sets')
            inputs = set()
            for row in cal:
                if ex == 1:
                    prepared = f"{int(row['calibration_input']):04b}"
                    epoch = row['epoch']
                else:
                    prepared = row['prepared_word']
                    epoch = row['circuit'].split('_')[1]
                inputs.add((epoch, prepared))
                n = int(row['shots'])
                require(n == (4000 if ex == 1 else 1000), 'Calibration shot count differs')
                for j in range(4):
                    # The CSV column names use q3..q0 in Example 1, q0..q3 in Example 2.
                    pos = 3-j if ex == 1 else j
                    correct = sum(int(row['n'+word]) for word in WORDS
                                  if word[pos] == prepared[pos])
                    assignment[j].append(correct / n)
            require(inputs == {(t,w) for t in ('pre','post') for w in WORDS},
                    'Incomplete calibration inputs')

        if ex == 1:
            endpoint = [r for r in entries if r['role'] == 'final_measurement']
            compare(ex, 'final', 'jobs', len(endpoint), 204)
            compare(ex, 'final', 'reversed_timestamps',
                    sum(r['start'] > r['end'] for r in endpoint), 31)
            require(all(r['cz_fold'] == '1' and r['shots'] == '2000' for r in endpoint),
                    'Check original-depth endpoint membership')
            samples = [[r for r in endpoint if int(r['session']) == run] for run in runs]
            samples += [endpoint, [r for r in endpoint if r['setting'] == 'Z']]
            for name, rows, n, outside, pct in zip(
                ('run_1', 'run_2', 'run_3', 'combined', 'population_only'), samples,
                (136000, 136000, 136000, 408000, 96000),
                (77030, 77221, 78271, 232522, 47520),
                (56.64, 56.78, 57.55, 56.99, 49.50)
            ):
                total = sum(int(r['shots']) for r in rows)
                invalid = sum(int(r['n'+w]) for r in rows for w in WORDS if w.count('1') != 1)
                compare(ex, name, 'shots', total, n)
                compare(ex, name, 'outside_single_excitation', invalid, outside, 'shots')
                compare(ex, name, 'outside_single_excitation_pct', 100*invalid/total, pct, '%')

        # S3 benchmark values in physical chain order. The response assignments
        # include state-preparation errors. They are distinct from snapshot F0 and F1.
        expected = {
            'gate_fidelity': ((99.81,99.85,99.80,99.89),(99.84,99.86,99.82,99.90)),
            'F0': ((95.00,98.31,96.10,98.29),(93.32,99.00,97.44,99.02)),
            'F1': ((96.59,98.81,93.78,99.28),(95.70,97.44,93.54,99.16)),
            'assignment': ((94.83,96.95,91.30,97.61),(94.98,96.86,94.90,97.65)),
        }
        for j,q in enumerate(QUBITS):
            row, = [r for r in qdata if int(r['example']) == ex and r['physical_qubit'] == q]
            require(int(row['logical_qubit']) == j, 'Incorrect logical qubit')
            for metric, value in [
                ('gate_fidelity', 100-float(row['gate_error_pct'])),
                ('F0', 100*float(row['f0'])), ('F1', 100*float(row['f1'])),
                ('assignment', 100*fsum(assignment[j])/len(assignment[j]))
            ]:
                compare(ex, q, metric, value, expected[metric][ex-1][j], '%')
            compare(ex, q, 'T1', float(row['t1_us']), (20.760,33.937,13.498,17.931)[j], 'us')
            compare(ex, q, 'T2', float(row['t2_us']), (28.511,12.362,2.867,17.233)[j], 'us')
            for field, dates in [('gate',(24,17)), ('f0',(29,18)), ('f1',(29,18)),
                                 ('t1',(4,4)), ('t2',(16,16))]:
                compare(ex, q, field+'_updated', row[field+'_updated'][:10],
                        f'2026-11-{dates[ex-1]:02d}')
        for j,(q1,q2) in enumerate(zip(QUBITS,QUBITS[1:])):
            edge, = [r for r in cdata if int(r['example']) == ex and
                     (r['qubit_a'],r['qubit_b']) == (q1,q2)]
            compare(ex, q1+'-'+q2, 'cz_fidelity', 100-float(edge['cz_error_pct']),
                    ((97.06,99.27,98.49),(96.14,99.27,98.49))[ex-1][j], '%')
            compare(ex, q1+'-'+q2, 'cz_updated', edge['cz_updated'][:10],
                    ('2026-11-25','2026-11-18')[ex-1])

    # The counters are durations of separate classical calculations. The last
    # field already includes projection, so these two values must not be added.
    timing = read_csv(records / 'classical_timing.csv')
    require([r['geometry'] for r in timing] ==
            ['untreated_IS', 'untreated_TS', 'treated_IS', 'treated_TS'], 'Geometry order')
    for r, printed in zip(timing, (39.762,43.698,38.878,44.980)):
        compare(1, r['geometry'], 'vqe_fit', float(r['vqe_fit_s']), printed, 's')
    for name, value in [('vqe_fit_s',167.319), ('projection_s',0.780),
                        ('projection_including_references_s',1.334)]:
        compare(1, 'four_geometries', name, fsum(float(r[name]) for r in timing), value, 's')
    out.mkdir(parents=True, exist_ok=True)
    with (out / 'device_checks.csv').open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(checks[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(checks)
    errors = [r for r in checks if r['check'] != 'pass']
    if errors:
        raise ValueError(f'Device checks failed: {errors}')
    print(f'Verified {len(checks)} hardware, count and timing values.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    verify(args.records, args.out)
