"""Prepare a registered CT crop and its three checked output surfaces for local inspection in VC3D."""
import argparse
import json
import tempfile
from pathlib import Path

import numpy as np

from replay import HERE, MODES, check_correction, digest, load_meshes, panel, records, require
from r103.formats import surface_read, surface_write, volume_write


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', required=True, help='Start ID from scores.csv')
    parser.add_argument('--mode', choices=MODES, default='MIDPOINT')
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--data-dir', type=Path, help='Registered official data directory')
    source.add_argument('--crop', type=Path, help='A matching normalized uint8 .npy crop')
    parser.add_argument('--download', action='store_true', help='Fetch the registered TIFF if missing')
    parser.add_argument('--out', type=Path, required=True, help='A new .volpkg directory')
    args = parser.parse_args()
    if args.out.suffix != '.volpkg' or args.out.exists() or args.out.is_symlink():
        parser.error('Choose a new .volpkg path')
    if args.download and args.crop:
        parser.error('--download requires --data-dir')
    starts, _, replays = records()
    if args.case not in starts:
        parser.error('Unknown start ID')
    block, start = starts[args.case]
    if args.crop:
        ct = np.load(args.crop, allow_pickle=False)
    else:
        path = panel.source_file(block['ct'], args.data_dir, args.download)
        ct = panel.read_crop(path, block['source_side'], start['crop_origin_zyx'])
    require(ct.shape == (128, 128, 128) and ct.dtype == np.uint8
            and digest(ct) == start['crop_sha256'], 'Registered CT crop mismatch')
    r = replays[args.case, args.mode]
    meshes = load_meshes(HERE / 'meshes.npz')
    base, prior = meshes[r['base_sha256']], meshes[r['prior_sha256']]
    corrected = check_correction(args.case, args.mode, ct, base, prior, r)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        stage = Path(tmp) / 'case.volpkg'
        volume_write(stage / 'volumes' / 'ct.zarr', ct)
        config = {'name': f'{args.case} / {args.mode}', 'version': 7, 'materialthickness': 150.0}
        (stage / 'config.json').write_text(json.dumps(config) + '\n')
        for name, mesh in [('VC3D', base), ('R094', prior), ('R103', corrected)]:
            target = stage / 'paths' / f'{name}.tifxyz'
            surface_write(target, mesh, name)
            decoded, valid = surface_read(target)
            require(valid.all() and np.array_equal(decoded, mesh), f'{name} tifxyz round trip')
        stage.rename(args.out)
    print(f'Open {args.out} in VC3D. Select a surface and inspect the same local CT crop.')


if __name__ == '__main__':
    main()
