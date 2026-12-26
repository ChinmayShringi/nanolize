"""Prepare the 42 transparent overlay RGBA layers for the refined 3m52s edition.

Applies the exact tools/captions.py 0.8-sigma premultiplied Gaussian blur to the
6 J.S6 layers so ffmpeg overlay=format=rgb reproduces tools/captions.py
print_frame() pixel-for-pixel.
"""
import argparse
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]


def prepare(captions_dir, dst_dir):
    cap = Path(captions_dir).resolve()
    dst = Path(dst_dir).resolve()
    dst.mkdir(parents=True, exist_ok=True)
    index = json.loads((cap / 'index.json').read_text())

    sys.path.insert(0, str(ROOT / 'tools'))
    import captions  # noqa: E402

    js6_hashes = set(index['J.S6'].values())
    all_hashes = {h for fmap in index.values() for h in fmap.values()}
    assert len(all_hashes) == 42 and len(js6_hashes) == 6, (len(all_hashes), len(js6_hashes))

    for h in sorted(all_hashes):
        src = cap / 'layers' / f'{h}.png'
        out_png = dst / f'{h}.png'
        if h not in js6_hashes:
            shutil.copyfile(src, out_png)
        else:
            # Exact premultiplied 0.8-sigma Gaussian blur from tools/captions.py
            im = Image.open(src).convert('RGBA')
            arr = np.asarray(im, dtype=np.float32) / 255.0
            a = arr[..., 3:4]
            pre = arr[..., :3] * a
            both = captions.blur(np.concatenate([pre, a], axis=2), 0.8)
            pre_b, a_b = both[..., :3], both[..., 3:4]
            rgb_s = np.where(a_b > 1e-6, pre_b / np.maximum(a_b, 1e-6), 0.0)
            out = np.clip(np.concatenate([rgb_s, a_b], axis=2) * 255.0 + 0.5, 0, 255).astype(np.uint8)
            Image.fromarray(out, mode='RGBA').save(out_png, compress_level=6)

    print(f'Prepared {len(all_hashes)} overlay layers in {dst} ({len(js6_hashes)} J.S6 softened with sigma=0.8)')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--captions', type=Path, default=ROOT / 'captions',
                   help='Source captions directory containing index.json and layers/')
    p.add_argument('--out', type=Path, default=ROOT / 'out/refine/3m52/layers',
                   help='Output directory for prepared RGBA overlay PNGs')
    args = p.parse_args()
    prepare(args.captions, args.out)


if __name__ == '__main__':
    main()
