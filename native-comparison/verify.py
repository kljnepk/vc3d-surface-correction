"""Recompute the comparison from the distributed scores and replay records."""
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
MODES = ('PROJECTION', 'MIDPOINT', 'HEUN', 'RK4')
NATIVE = tuple(f'E_{mode}_{schedule}' for mode in MODES for schedule in ('DIRECT', 'SEGMENTED'))
CORRECTED = tuple(f'H_{mode}_R103' for mode in MODES)
METHODS = NATIVE + CORRECTED + tuple(f'H_{mode}_R094' for mode in MODES)


def read_csv(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records():
    registry = json.loads((HERE.parent / 'r094' / 'fibre-panel.json').read_text())
    starts = {s['id']: (b, s) for b in registry['blocks'] for s in b['starts']}
    cases = {case: {} for case in starts}
    for row in read_csv(HERE / 'scores.csv'):
        case, method = row['case'], row['method']
        block, _ = starts[case]
        require(row['region'] == block['block'] and row['revision'] == block['revision'], case)
        require(method in METHODS and method not in cases[case], f'Duplicate or unexpected {case} {method}')
        for key in ('longest_run', 'prefix_run', 'supported', 'visible_stations', 'rows'):
            row[key] = int(row[key])
        require(0 <= row['prefix_run'] <= row['longest_run'] <= row['supported']
                <= row['visible_stations'] <= 41 and 3 <= row['rows'] <= 33, f'Range error for {case}')
        require(row['threshold_pass'] == str(row['longest_run'] >= 30), case)
        cases[case][method] = row
    require(len(starts) == 48 and len(registry['blocks']) == 16, 'Panel size')
    require(all(set(arms) == set(METHODS) for arms in cases.values()), 'Incomplete scores')
    historical = read_csv(HERE.parent / 'r094' / 'paired-scores.csv')
    require(len(historical) == 48 and {r['start'] for r in historical} == set(starts), 'Historical starts')
    for old in historical:
        case = old['start']
        for arm, method in [('VC3D', 'E_PROJECTION_SEGMENTED'), ('R094', 'H_PROJECTION_R094'),
                            ('R103', 'H_PROJECTION_R103')]:
            score = cases[case][method]
            require(score['longest_run'] == int(old[arm]) and
                    score['mesh_sha256'] == starts[case][1]['mesh_sha256'][arm], f'Historical {case} {arm}')
    replays = {}
    for row in read_csv(HERE / 'replays.csv'):
        case, mode = key = row['case'], row['mode']
        require(mode in MODES and key not in replays, f'Invalid replay {key}')
        for role, method in [('base', f'E_{mode}_SEGMENTED'), ('prior', f'H_{mode}_R094'),
                             ('selected', f'H_{mode}_R103')]:
            require(row[role + '_sha256'] == cases[case][method]['mesh_sha256'], f'{key} {role}')
        require(row['fit_sha256'] == row['n018_fit_sha256'], f'{key} fitted mesh')
        require(row['selection'] in ('R094', 'smoothed') and int(row['candidates']) > 0, str(key))
        require(all(math.isfinite(float(row[k])) for k in ('ct_score_fit', 'ct_score_R094')), str(key))
        chosen = 'prior' if row['selection'] == 'R094' else 'fit'
        require(row[chosen + '_sha256'] == row['selected_sha256'], str(key))
        replays[key] = row
    require(set(replays) == {(c, m) for c in starts for m in MODES}, 'Incomplete replays')
    return starts, cases, replays


def family_counts(cases, field):
    counts = Counter()
    for arms in cases.values():
        native = any(arms[k][field] >= 30 for k in NATIVE)
        corrected = any(arms[k][field] >= 30 for k in CORRECTED)
        counts[corrected, native] += 1
    return tuple(counts[pair] for pair in [(True, False), (False, True), (True, True), (False, False)])


def verify_files():
    expected = {'scores.csv', 'replays.csv', 'meshes.npz', 'example-distances.csv'}
    digests = json.loads((HERE / 'checksums.json').read_text())
    require(set(digests) == expected, 'Incomplete evidence file inventory')
    for name, digest in digests.items():
        require(hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, f'File digest mismatch: {name}')


def main():
    verify_files()
    _, cases, replays = records()
    print('48 starts, 16 blocks, 768 score rows. Projection matches the 144 previously published scores and meshes.')
    print('Mode       VC3D   R094   R103    R103 vs segmented VC3D    wins/ties/losses')
    for mode in MODES:
        arms = [f'E_{mode}_SEGMENTED', f'H_{mode}_R094', f'H_{mode}_R103']
        base, prior, chosen = [[d[k]['longest_run'] for d in cases.values()] for k in arms]
        pairs = Counter((b > a) - (b < a) for a, b in zip(base, chosen))
        print(f'{mode:<10} {mean(base):5.2f}  {mean(prior):5.2f}  {mean(chosen):5.2f}'
              f'    {100 * (mean(chosen) / mean(base) - 1):+5.1f}%                    '
              f'{pairs[1]}/{pairs[0]}/{pairs[-1]}')
    for field in ('longest_run', 'prefix_run'):
        print(field, '>=30 (R103 only, native only, both, neither):', family_counts(cases, field))
    added = Counter()
    for arms in cases.values():
        native = any(arms[k]['longest_run'] >= 30 for k in NATIVE)
        r094 = any(arms[f'H_{mode}_R094']['longest_run'] >= 30 for mode in MODES)
        r103 = any(arms[k]['longest_run'] >= 30 for k in CORRECTED)
        added[native, r094, r103] += 1
    print('Among R103 passes missed by native: also reached by R094', added[False, True, True],
          '| reached by R103 alone', added[False, False, True])
    print('Only R094 reached the threshold:', added[False, True, False])
    print(f'{len(replays)} archived R103 replay records match the registered selected and fitted surfaces. '
          f'{sum(int(r["candidates"]) for r in replays.values())} case/mode/candidate entries.')


if __name__ == '__main__':
    main()
