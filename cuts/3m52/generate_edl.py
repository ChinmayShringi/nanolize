"""Generate the locked 5,578-frame EDL for the refined 3m52s Apollo 11 edition.

Preserves all 21 act/beat boundaries and the 42 original graphic caption overlays
from the 3m52s baseline while substituting the refined physics renders across
every modified shot.
"""
import argparse
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'refine'))
import edit  # noqa: E402
import switches  # noqa: E402

BASE_UNCHANGED = {
    'LA.S2', 'E.S1', 'E.S2', 'E.S3', 'E.S4',
    'H.S1', 'H.S2', 'H.S3', 'I.S4', 'J.S5', 'T.S1',
}

# (key, a, b, length_if_hold, take_tuple, overlay_key, overlay_offset)
IS2_TAKE = tuple(round(switches.warp('I.S2', i)) for i in range(1, 142))
assert len(IS2_TAKE) == 141 and all(y > x for x, y in zip(IS2_TAKE, IS2_TAKE[1:]))

SPEC = [
    # Act L: 1..1827 (1,827f — strictly monotonic launch)
    ('LA.S1', 1, 109, None, (), 'LA.S1', 0),
    ('LA.S2', 1, 103, None, (), '', 0),
    ('LB.S1', 1, 70,  None, (), '', 0),
    ('LB.S2', 1, 88,  None, (), '', 0),
    ('LB.S3', 1, 105, None, (), '', 0),
    ('LB.S4', 1, 70,  None, (), '', 0),
    ('LB.S5', 1, 70,  None, (), '', 0),
    ('LB.S6', 1, 88,  None, (), '', 0),
    ('LC.S1', 1, 61,  None, (), '', 0),
    ('LC.S2', 1, 62,  None, (), '', 0),
    ('LC.S3', 1, 62,  None, (), '', 0),
    ('LC.Lift', 158, 218, None, (), '', 0),
    ('LC.S5', 1, 105, None, (), '', 0),
    ('LD.S1', 1, 71,  None, (), '', 0),
    ('LD.S2', 1, 70,  None, (), '', 0),
    ('LD.S3', 1, 70,  None, (), '', 0),
    ('LD.S4', 1, 70,  None, (), '', 0),
    ('LD.S5', 1, 70,  None, (), '', 0),
    ('LE.S1', 1, 106, None, (), '', 0),
    ('LE.S2', 1, 87,  None, (), '', 0),
    ('LE.S3', 1, 70,  None, (), '', 0),
    ('LE.S4', 1, 159, None, (), '', 0),
    # Act D: 1828..2389 (562f)
    ('D.S1', 1, 70,   None, (), '', 0),
    ('D.S2', 1, 105,  None, (), '', 0),
    ('D.S3', 55, 124, None, (), '', 0),
    ('D.S4', 1, 71,   None, (), '', 0),
    ('D.S5', 1, 175,  None, (), '', 0),
    ('D.S6', -4, 66,  None, (), '', 0),
    # Act E: 2390..2740 (351f, base unchanged)
    ('E.S1', 1, 70,   None, (), '', 0),
    ('E.S2', 1, 141,  None, (), '', 0),
    ('E.S3', 1, 70,   None, (), '', 0),
    ('E.S4', 1, 70,   None, (), '', 0),
    # Act F: 2741..3091 (351f)
    ('F.S1', 1, 88,   None, (), 'F.S1', 0),
    ('F.S2', 1, 70,   None, (), '', 0),
    ('F.S3', 1, 88,   None, (), '', 0),
    ('F.S4', 1, 105,  None, (), 'F.S4', 0),
    # Act G: 3092..3513 (422f)
    ('G.S1', 1, 71,   None, (), '', 0),
    ('G.S2', 1, 70,   None, (), '', 0),
    ('G.S3', 1, 36,   None, (), '', 0),
    ('G.S3', 61, 94,  None, (), '', 0),
    ('G.S4', 1, 123,  None, (), '', 0),
    ('G.S5', 1, 88,   None, (), '', 0),
    # Act H: 3514..3723 (210f, base unchanged)
    ('H.S2', 1, 70,   None, (), '', 0),
    ('H.S1', 1, 53,   None, (), '', 0),
    ('H.S3', 1, 87,   None, (), 'H.S3', 0),
    # Act I: 3724..4566 (843f)
    ('I.S1', 1, 123,  None, (), 'I.S1', 0),
    ('I.S2', 1, 323,  None, IS2_TAKE, '', 0),
    ('I.S3', 100, 204, None, (), '', 0),
    ('I.S4', 1, 88,   None, (), '', 0),
    ('I.S5', 1, 62,   None, (), '', 0),
    ('I.West', 1, 74, None, (), '', 0),
    ('I.S5', 137, 176, None, (), '', 0),
    ('I.S6', 1, 120,  None, (), 'I.S6', 0),
    ('I.Cross', 643, 732, None, (), '', 0),
    # Act J: 4567..5318 (752f)
    ('I.S6', 1015, 1225, None, (), '', 0),
    ('J.S2', 1, 70,   None, (), '', 0),
    ('J.S3', 4, 56,   None, (), '', 0),
    ('J.S4', 1, 97,   None, (), '', 0),
    ('J.Probe', 100, 160, None, (), '', 0),
    ('J.S5', 1, 70,   None, (), '', 0),
    ('J.S6', 1, 190,  None, (), 'J.S6', 0),
    # Act T: 5319..5578 (260f, base unchanged)
    ('T.S1', 1, 140,  None, (), '', 0),
    ('T.S1', 140, 140, 120, (), '', 0),
]

BOUNDARY_CHECKS = [
    ('LA.S1', 1), ('LB.S2', 283), ('LB.S4', 476), ('LC.S1', 704), ('LC.S5', 950),
    ('LD.S1', 1055), ('LE.S1', 1406), ('D.S1', 1828), ('E.S1', 2390), ('F.S1', 2741),
    ('G.S1', 3092), ('H.S2', 3514), ('I.S1', 3724), ('I.S2', 3847), ('I.S5', 4181),
    ('I.S6', 4357), ('J.S2', 4778), ('J.S4', 4901), ('J.S5', 5059), ('J.S6', 5129),
    ('T.S1', 5319),
]


def build_rows():
    """Build and verify the 5,578-frame EDL rows and edit.Film object."""
    film = edit.Film()
    rows = []
    pos = 1
    for idx, (key, a, b, hold_len, take, ov_key, ov_off) in enumerate(SPEC, 1):
        changed = key not in BASE_UNCHANGED
        if take:
            n = len(take)
            film.sample(key, take)
        elif hold_len:
            n = hold_len
            film.add(key, a, b, length=hold_len)
        else:
            n = b - a + 1
            film.add(key, a, b)
        f, g = pos, pos + n - 1
        rows.append(dict(
            index=idx, key=key, f=f, g=g, a=a, b=b, changed=changed, take=take,
            n=n, in_tc=edit.clock(f), last_tc=edit.clock(g),
            overlay_key=ov_key, overlay_offset=ov_off,
        ))
        pos = g + 1

    assert pos - 1 == 5578 and film.n == 5578, (pos - 1, film.n)
    edit.assert_monotonic_launch(film)

    base_film = edit.baseline()
    for k, want_f in BOUNDARY_CHECKS:
        got_f = film.first(k)
        orig_f = base_film.first(k)
        assert got_f == want_f == orig_f, (k, got_f, want_f, orig_f)
    return film, rows


def required_frames():
    """Return {shot_key: sorted_frame_list} for refined shots used by the 3m52s cut."""
    todo = {}
    for key, a, b, hold_len, take, _, _ in SPEC:
        if key in BASE_UNCHANGED:
            continue
        frames = take if take else range(a, b + 1)
        todo.setdefault(key, set()).update(frames)
    return {k: sorted(v) for k, v in todo.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=ROOT / 'out/refine/3m52/orig352.csv',
                   help='Destination CSV path for the 3m52s EDL')
    args = p.parse_args()

    film, rows = build_rows()
    out_csv = args.out.resolve()
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open('w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    ref_n = sum(r['n'] for r in rows if r['changed'])
    base_n = sum(r['n'] for r in rows if not r['changed'])
    print(f'LOCKED EDL: {out_csv} ({len(rows)} cuts, {film.n} frames = {film.n / 24:.6f}s, '
          f'refined={ref_n} [{100 * ref_n / 5578:.1f}%], base={base_n}, '
          f'monotonic_launch=PASS, all 21 act/beat boundaries match baseline EXACT)')


if __name__ == '__main__':
    main()
