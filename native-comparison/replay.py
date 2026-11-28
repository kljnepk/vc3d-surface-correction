"""Rescore archived surfaces, replay the R103 correction, or regenerate the VC3D comparison."""
import argparse
import hashlib
import importlib
import json
import math
import shutil
import subprocess
import sys
import zipfile
import tempfile
from pathlib import Path

import numpy as np

from verify import HERE, MODES, records, require

sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / 'r094'))
from fibre_score import distances, reference_points
from r103.corrector import correct
from r103.formats import surface_read, surface_write, volume_write
from r103.parents import parent_ribbons

panel = importlib.import_module('replay-panel')


def digest(grid):
    return hashlib.sha256(np.ascontiguousarray(grid).tobytes()).hexdigest()


def measured(reference, grid):
    visible = np.all((reference >= 0) & (reference <= 127), axis=1)
    dist = distances(reference, grid)
    supported = visible & (dist <= 2)
    longest = current = 0
    for on in supported:
        current = current + 1 if on else 0
        longest = max(longest, current)
    prefix = next((i for i, on in enumerate(supported) if not on), len(supported))
    valid = dist[visible]
    average = float(np.mean(valid)) if len(valid) and np.isfinite(valid).all() else None
    return longest, prefix, int(supported.sum()), int(visible.sum()), average


def rescore(case, start, arms, meshes, reference):
    reference = np.asarray(reference, dtype='<f8')
    require(reference.shape == (41, 3) and digest(reference) == start['reference_sha256'], f'{case} reference')
    cache = {}
    for method, r in arms.items():
        h = r['mesh_sha256']
        if h not in cache:
            cache[h] = measured(reference, meshes[h])
        *scores, distance = cache[h]
        expected = [r[k] for k in ('longest_run', 'prefix_run', 'supported', 'visible_stations')]
        require(scores == expected and len(meshes[h]) == r['rows'], f'{case} {method} scores')
        expected_distance = r['mean_visible_distance']
        if expected_distance:
            require(distance is not None and math.isclose(distance, float(expected_distance),
                    rel_tol=1e-10, abs_tol=1e-10), f'{case} {method} distance')
        else:
            require(distance is None, f'{case} {method} distance')


def check_correction(case, mode, ct, base, prior, replay):
    out, fit, detail = correct(ct, base, prior)
    require(digest(out) == replay['selected_sha256'] and digest(fit) == replay['fit_sha256'],
            f'{case} {mode} R103 coordinates')
    require(detail['selected'] == replay['selection'], f'{case} {mode} selection')
    for k in ('ct_score_fit', 'ct_score_R094'):
        require(math.isclose(detail[k], float(replay[k]), abs_tol=1e-12, rel_tol=0), f'{case} {mode} {k}')
    return out


def read_native(path, seed, rounds):
    points, valid = surface_read(path)
    hits = []
    for y, x in np.argwhere(valid & (np.max(np.abs(points - seed[0, 0]), axis=-1) <= 1e-4)):
        part = points[y:y+3, x:x+9]
        if (part.shape == seed.shape and valid[y:y+3, x:x+9].all()
                and np.max(np.abs(part - seed)) <= 1e-4):
            hits.append((int(y), int(x)))
    require(len(hits) == 1, 'Expected one native starting strip')
    y, x = hits[0]
    require(not (valid[:y].any() or valid[:, :x].any() or valid[:, x+9:].any()), 'Unexpected native extent')
    inside = valid[y:, x:x+9]
    end = int(np.flatnonzero(inside.any(axis=1))[-1]) + 1
    require(end <= 3 + 10 * rounds, 'Unexpected native row count')
    grid = points[y:y+end, x:x+9].copy()
    complete = inside[:end].all(axis=1) & ((grid >= 0) & (grid <= 127)).all(axis=(1, 2))
    first_bad = next((i for i, ok in enumerate(complete) if not ok), end)
    require(first_bad >= 3, 'Incomplete seed')
    grid[:3] = seed
    return np.ascontiguousarray(grid[:first_bad], dtype='<f4')


def native_call(exe, work, ct_path, seed, mode, rounds):
    flags = []
    if rounds == 3 or mode != 'PROJECTION':
        projection = mode == 'PROJECTION'
        flags = ['--threads', '1', '--walk-mode', 'projection' if projection else 'streamline',
                 '--integrator', 'midpoint' if projection else mode.lower(),
                 '--normal-step', '0.0' if projection else '2.0']
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        run = Path(tmp)
        surface_write(run / 'seed', seed)
        subprocess.run([exe, '-i', str(run / 'seed'), '-o', str(run / 'out'), '-n', str(ct_path),
                        '--sides', 'down', '--cells', '10', '--rounds', str(rounds), *flags,
                        '--report', str(run / 'report.json')], check=True)
        return read_native(run / 'out', seed, rounds)


def regenerate(case, start, ct, arms, replays, exe):
    seed = np.array(start['seed_zyx'], dtype='<f4')
    require(digest(seed) == start['seed_sha256'], f'{case} seed')
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp).resolve()
        volume = work / 'ct.zarr'
        volume_write(volume, ct)
        for mode in MODES:
            direct = native_call(exe, work, volume, seed, mode, 3)
            def extend(seam):
                return native_call(exe, work, volume, seam, mode, 1)
            base, prior = parent_ribbons(ct, seed, extend)
            out = check_correction(case, mode, ct, base, prior, replays[case, mode])
            outputs = {f'E_{mode}_DIRECT': direct, f'E_{mode}_SEGMENTED': base,
                       f'H_{mode}_R094': prior, f'H_{mode}_R103': out}
            for key, surface in outputs.items():
                require(digest(surface) == arms[key]['mesh_sha256'], f'{case} {key} regenerated mesh')


def load_meshes(path):
    with np.load(path, allow_pickle=False) as bundle:
        meshes = {h: bundle[h] for h in bundle.files}
    for h, grid in meshes.items():
        require(grid.dtype == np.dtype('<f4') and grid.ndim == 3 and grid.shape[1:] == (9, 3)
                and 3 <= len(grid) <= 33 and np.isfinite(grid).all() and digest(grid) == h, h)
    return meshes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task', choices=('rescore', 'correct', 'native'))
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--data-dir', type=Path, help='Registered imagesTr/ and/or nml/ directory')
    inputs.add_argument('--crop', type=Path, help='Normalized 128³ uint8 .npy for one registered CT start')
    inputs.add_argument('--archives', nargs=2, type=Path, metavar=('R115_ZIP','R116_ZIP'),
                        help='Use the original two result archives for the evaluation references')
    parser.add_argument('--download', action='store_true', help='Fetch missing inputs from the official server')
    parser.add_argument('--case', help='One registered start; default is all 48')
    parser.add_argument('--extender', help='Path or command for the original vc_extend_edge (native only)')
    args = parser.parse_args()
    starts, cases, replays = records()
    if args.case and args.case not in starts:
        parser.error('Unknown start ID')
    if args.download and not args.data_dir:
        parser.error('--download requires --data-dir')
    if args.crop and (args.task == 'rescore' or not args.case):
        parser.error('--crop requires a --case for correct or native')
    if args.archives and args.task != 'rescore':
        parser.error('--archives is available for rescore only')
    if args.extender and args.task != 'native':
        parser.error('--extender is available for native only')
    exe = shutil.which(args.extender or 'vc_extend_edge') if args.task == 'native' else None
    if args.task == 'native' and not exe:
        parser.error('Supply the pinned vc_extend_edge executable or wrapper via --extender')
    meshes = load_meshes(HERE / 'meshes.npz')
    require(set(meshes) == {r['mesh_sha256'] for arms in cases.values() for r in arms.values()}, 'Mesh inventory')
    archived = {}
    if args.archives:
        pins = json.loads((HERE.parent / 'r094' / 'fibre-panel.json').read_text())['archives']
        for rev, path in zip(('R115', 'R116'), args.archives):
            require(panel.file_hash(path) == pins[rev], f'{rev} archive digest')
            with zipfile.ZipFile(path) as archive:
                archived.update(json.loads(archive.read('PUNKTY.json'))['references_local_zyx'])
    paths = {}
    count = 0
    for case, (block, start) in starts.items():
        if args.case and case != args.case:
            continue
        key = block['block']
        if args.data_dir and key not in paths:
            spec = block['nml' if args.task == 'rescore' else 'ct']
            paths[key] = panel.source_file(spec, args.data_dir, args.download)
        if args.task == 'rescore':
            ref = archived[case] if args.archives else reference_points(paths[key], block, start)
            rescore(case, start, cases[case], meshes, ref)
        else:
            ct = (np.load(args.crop, allow_pickle=False) if args.crop else
                  panel.read_crop(paths[key], block['source_side'], start['crop_origin_zyx']))
            require(ct.dtype == np.uint8 and ct.shape == (128,128,128) and
                    digest(ct) == start['crop_sha256'], f'{case} CT crop')
            if args.task == 'native':
                regenerate(case, start, ct, cases[case], replays, str(Path(exe).absolute()))
            else:
                for mode in MODES:
                    r = replays[case, mode]
                    check_correction(case, mode, ct, meshes[r['base_sha256']], meshes[r['prior_sha256']], r)
        count += 1
        print(f'{args.task} matched: {case}', flush=True)
    outputs_per_start = 4 if args.task == 'correct' else 16
    print(f'{args.task}: {count} starts, {outputs_per_start * count} matching outputs.')


if __name__ == '__main__':
    main()
