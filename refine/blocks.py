"""Offline geographic cues and geometry for large ejecta blocks.

Approximate outlines follow pairs of opposite shadows in two NAC epochs.
In the immediate approach we use identified boulders in the ALSJ chart,
with positions and exposed heights refined against the 25-km LROC pass
M175124932RC (0.24 m E-W, incidence 40.98 deg) and June sunrise NAC
M131494509LC (alt 10.78 deg). The many clasts below image resolution
remain procedural.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import ConvexHull

from relief import heights, ease
from sunrise import Sunrise, DATA

# ALSJ Photogrammetry §§3.2, 3.7 (a11M116CentralBoulders.jpg) cross-registered
# to the 0.24 m E-W 25-km LROC pass M175124932RC (5 cm ENU cubic model).
# Columns: (tag, east_m, north_m, width_m, exposed_height_m).
# Boulders j & j1 sit 7.47 m apart (ALSJ ~7 m) with j1 on the east lip of the
# shallow depression west of it; exposed heights (0.44 m / 0.55 m) are calibrated
# by forward ray-casting onto the shipped relief so sunrise shadows match NAC
# M131494509LC (3.2 m / 3.8 m) and Apollo 11 16 mm DAC film.
CHART_ENU = [
    ('b',    44.47, 56.93, 2.30, 0.72),
    ('c',   164.89, 89.04, 2.00, 1.65),
    ('d',     7.95, 98.65, 1.50, 0.45),
    ('g',    16.44, 93.10, 1.00, 0.45),
    ('h',    45.09, 70.31, 1.50, 0.45),
    ('i',    72.84, 50.56, 0.75, 0.40),
    ('j',    73.21, 39.27, 1.02, 0.44),
    ('j1',   80.66, 38.68, 0.92, 0.55),
    ('j2',   47.77, 11.09, 0.85, 0.34),
    ('k',    58.20, 69.87, 0.65, 0.42),
    ('gt3',  61.53, 54.47, 0.65, 0.35),
    ('gt4',  69.49, 71.89, 1.00, 0.38),
    ('gt5',  72.25, 60.55, 1.00, 0.36),
    ('gt6',  72.51, 31.94, 0.88, 0.30),
    ('gt13', 50.06, 28.24, 0.90, 0.26),
    ('gt14', 83.07, 67.43, 1.00, 0.40),
]

# Legacy chart-pixel reference retained for external inspection scripts.
CHART = [
    ('b', 346, 155, 2.5, .8), ('c', 655, 68, 2., 1.8), ('d', 249, 43, 1.5, .5),
    ('g', 273, 59, 1., .5), ('h', 346, 119, 1.5, .5), ('i', 420, 170, .7, .5),
    ('j', 420, 202, 1., 1.), ('j1', 441, 204, 1., 1.), ('j2', 355, 279, .9, .5),
    ('k', 380, 120, .6, .5), ('gt3', 389, 161, .6, .5), ('gt4', 409, 114, 1., .42),
    ('gt5', 418, 145, 1., .42), ('gt6', 420, 222, .93, .41), ('gt13', 360, 232, 1., .33),
    ('gt14', 445, 125, 1., .46),
]
MATRIX = np.array([[-88.246768, 115.080762], [.38694833, -.00201894], [-.00461921, -.37160893]])


def offset(v, k):
    return np.roll(v, -k, axis=1)


def candidates(r, p):
    """Look for a short dark-to-light step to the east at sunrise
    and an opposing step at the same place in the afternoon."""
    am = gaussian_filter(r, .54)
    pm = gaussian_filter(p, .48)
    values = []
    for radius in (1, 2, 3, 4, 6, 8):
        base = offset(am, radius//3) - offset(am, -radius)
        side = offset(pm, -radius//2) - offset(pm, max(1, radius//2))
        values.append((base*.63 + side*.72)*ease(base/.88)*ease(side/.52))
    shadow = .18*offset(am, -6) + .52*offset(am, -3) + .30*offset(am, -2)
    reverse = .5*offset(pm, 1) + .5*offset(pm, 2)
    contrast = ease((.83 - shadow)/.44)*ease((.99 - reverse)/.35)
    low = gaussian_filter(r, 6.)
    high = gaussian_filter(p, 6.)
    support = ease((low - .61)/.24)*ease((1.66 - low)/.46)*ease((high - .43)/.39)
    lit = ease((am - .97)/.39)*ease((np.maximum(offset(pm, -2), offset(pm, -1)) - .87)/.34)
    return np.maximum.reduce(values)*np.sqrt(contrast*support*lit)


def catalog(E, N, r, p, z, rng):
    score = candidates(r, p)
    picks = [(e, n, w, h, tag) for tag, e, n, w, h in CHART_ENU]
    d = np.hypot(E - 540, N + 105)
    use = ((score == maximum_filter(score, size=5)) & (score > .56) & (d > 96.) & (d < 250.) &
           (np.abs(N) < 246.) & (E < 813.))
    for j, i in np.column_stack(np.nonzero(use)):
        # Shadow run plus terrain drop along the illumination direction.
        # Clip beyond 12 m to exclude shadows cast by very distant lips.
        east, north = float(E[j, i]), float(N[j, i])
        seq = r[j, i-25:i][::-1]
        if len(seq) < 4 or seq[2] > .75:
            continue
        q = np.flatnonzero(seq[2:] > .63)
        if len(q) == 0:
            continue
        pixels = int(q[0]) + 2
        if pixels < 3:
            continue
        size = pixels*.5*.19 + float(z[j, i-pixels] - z[j, i])
        if size < .255 or size > 3.25:
            continue
        width = float(np.clip(size*rng.uniform(1.80, 3.00), .75, 4.8))
        picks.append((east - .21, north, width, size, 'candidate'))
    return picks


def geometry(catalog, rng):
    """Worn angular superellipsoid ejecta (exponent ~2.5, burial f=0.20).

    Broad shoulders and a rounded crown prevent artificial single-apex spike
    shadows while preserving exact exposed height z_top = z_ground + h.
    Each polyhedron has 23 vertices and is individually closed.
    """
    coords, origins, faces, tint = [], [], [], []
    count = 0
    for e, n, w, h, key in catalog:
        base = 0. if key == 'b' else rng.uniform(-np.pi, np.pi)
        aspect = .35 if key == 'b' else (rng.uniform(.68, .92) if key != 'candidate' else rng.uniform(.75, 1.00))
        exp_p = 2.2 if key == 'j1' else 2.5
        drift = rng.uniform(-.10, .10, 2)
        points = []
        for zn, k in ((-0.25, 6), (0.28, 7), (0.72, 6), (0.96, 4)):
            rad = (max(0.02, 1. - abs(zn)**exp_p))**(1./exp_p)
            t = (np.arange(k) + rng.uniform(-.16, .16, k))*2.*np.pi/k
            ring = np.c_[np.cos(t), np.sin(t)]*(rad*rng.uniform(.88, 1.08, (k, 1))) + drift*zn
            points.extend(np.c_[ring, zn + rng.uniform(-.04, .04, k)])
        p = np.array(points, dtype=float)
        p[:, 0] *= w/np.ptp(p[:, 0])
        p[:, 1] *= w*aspect/np.ptp(p[:, 1])
        p[:, 2] *= h/p[:, 2].max()
        p[:, :2] = p[:, :2] @ np.array([[np.cos(base), np.sin(base)], [-np.sin(base), np.cos(base)]])
        hull = ConvexHull(p)
        u = hull.simplices.copy()
        i, j, k = p[u].transpose(1, 0, 2)
        flip = (np.sum(np.cross(j - i, k - i)*(i - np.mean(p, axis=0)), axis=1) < 0)
        u[flip] = u[flip, ::-1]
        coords.extend(p)
        tint.extend(np.clip(rng.uniform(.42, .88) + .24*np.clip(p[:, 2]/h, 0, 1), .15, .99))
        origins.extend([[e, n]]*len(p))
        faces.extend(u + count)
        count += len(p)
    return dict(origin=np.array(origins, 'f'), point=np.array(coords, 'f'),
                crown=np.array(tint, 'f'), face=np.array(faces, 'i'))


def build(sources, folder):
    area = Sunrise(sources, json.loads((folder/'sunrise.json').read_text())['transform'])
    rng = np.random.default_rng(19690720)
    with np.load(DATA/'relief.npz') as m:
        E, N, z, r, p = heights(area, m['e'], m['n'])
        z_full = z + m['mm'].astype('f')*.001
    table = catalog(E, N, r, p, z_full, rng)
    (folder/'blocks.csv').write_text('east,north,length,height,feature\n' + ''.join(
        f'{e:.2f},{n:.2f},{w:.2f},{h:.2f},{name}\n' for e, n, w, h, name in table))
    print('Named', len(CHART_ENU), 'candidates', len(table) - len(CHART_ENU), flush=True)
    np.savez_compressed(DATA/'blocks.npz', **geometry(table, rng))


if __name__ == '__main__':
    opt = argparse.ArgumentParser()
    opt.add_argument('sources', type=Path)
    opt.add_argument('--folder', type=Path, default=Path('out/refine/qa/nav'))
    args = opt.parse_args()
    build(args.sources, args.folder)
