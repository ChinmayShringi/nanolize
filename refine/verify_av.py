"""Check the documentary edit, audio stems, and subtitles against each other.

Read-only verification. Regenerates the EDL and both subtitle files from
refine/edit.py and refine/subs.py and compares bytes, then measures every audio
stem: exact sample count (frames x 2000 @ 48 kHz), sample/true peak, clipping,
DC, silence, the mix against archive+effects, and speech energy inside each
subtitle cue.

Usage: python3 refine/verify_av.py [apollo11] [--out out/refine]
"""
import argparse
import contextlib
import csv
import hashlib
import json
from pathlib import Path
import re
import sys
import tempfile

import numpy as np
from scipy import signal
import soundfile as sf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'refine'))
sys.path.insert(0, str(ROOT / 'cuts/7m'))
from build_film import timeline as film_timeline  # noqa: E402
from edit import FPS, cuts  # noqa: E402
import subs  # noqa: E402

RATE, SPF = 48000, 2000


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def srt(path):
    text = path.read_text(encoding='utf8')
    out = []
    for block in text.strip().split('\n\n'):
        lines = block.splitlines()
        m = re.match(r'(\d+):(\d+):(\d+),(\d+) --> (\d+):(\d+):(\d+),(\d+)$', lines[1])
        h, mi, s, ms, h2, mi2, s2, ms2 = map(int, m.groups())
        out.append(dict(
            i=int(lines[0]),
            a=h * 3600 + mi * 60 + s + ms / 1000,
            b=h2 * 3600 + mi2 * 60 + s2 + ms2 / 1000,
            text='\n'.join(lines[2:]),
        ))
    return out


def db(x):
    return float(20 * np.log10(max(float(x), 1e-12)))


def rms(x):
    return float(np.sqrt(np.mean(np.square(x, dtype='d')))) if len(x) else 0.0


def verify(name='apollo11', out_root=ROOT / 'out/refine'):
    out_root = Path(out_root).resolve()
    film = cuts()[name]
    n = film.n
    report = dict(cut=name, frames=n, seconds=n / FPS, samples=n * SPF, problems=[])
    bad = report['problems']

    # 1. EDL and subtitles are reproducible from source.
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        film.save(tmp / f'{name}.csv')
        with contextlib.redirect_stdout(sys.stderr):
            subs.export(name, film, tmp)
        report['edl_reproduces'] = (tmp / f'{name}.csv').read_bytes() == (out_root / 'edit' / f'{name}.csv').read_bytes()
        report['srt_reproduces'] = {
            lang: (tmp / f'{name}.{lang}.srt').read_bytes() == (out_root / 'subtitles' / f'{name}.{lang}.srt').read_bytes()
            for lang in ('en', 'zh')
        }
    if not report['edl_reproduces'] or not all(report['srt_reproduces'].values()):
        bad.append('EDL/SRT differ from regenerated source')

    rows = list(csv.DictReader((out_root / 'edit' / f'{name}.csv').open()))
    frames = [int(r['g']) - int(r['f']) + 1 for r in rows]
    contiguous = all(int(b['f']) == int(a['g']) + 1 for a, b in zip(rows, rows[1:])) and rows[0]['f'] == '1'
    report['edl'] = dict(
        cuts=len(rows), frames=sum(frames), last=int(rows[-1]['g']), contiguous=contiguous,
        changed_frames=sum(f for f, r in zip(frames, rows) if r['changed'] == 'True'),
    )
    if sum(frames) != n or int(rows[-1]['g']) != n or not contiguous:
        bad.append('EDL frame accounting')

    ft = [r[:3] for r in film_timeline(out_root / 'edit' / f'{name}.csv')]
    ef = list(film.frames())
    report['film_timeline_matches_edit'] = (ft == ef)
    if ft != ef:
        bad.append('build_film.py timeline differs from edit.Film.frames()')

    # 2. Subtitles.
    en, zh = (srt(out_root / 'subtitles' / f'{name}.{lang}.srt') for lang in ('en', 'zh'))
    same = len(en) == len(zh) and all((a['a'], a['b']) == (b['a'], b['b']) for a, b in zip(en, zh))
    overl = [a['i'] for a, b in zip(en, en[1:]) if b['a'] < a['b']]
    outside = [c['i'] for c in en if c['a'] < 0 or c['b'] > n / FPS]
    short = [c['i'] for c in en if c['b'] - c['a'] < 0.8]
    report['subtitles'] = dict(
        cues=len(en), first=en[0]['a'], last_end=en[-1]['b'], en_zh_same_timing=same,
        overlaps=overl, outside=outside, under_0_8s=short,
        max_cps=round(max(len(c['text'].replace('\n', '')) / (c['b'] - c['a']) for c in en), 1),
    )
    if not same or overl or outside:
        bad.append('subtitle timing')

    # 3. Audio stems.
    stems = {}
    data = {}
    meta = json.loads((out_root / 'audio' / f'{name}.json').read_text())
    recorded = {t['file']: t for t in meta['tracks']}
    for part in ('mix', 'effects', 'archive'):
        p = out_root / 'audio' / f'{name}.{part}.flac'
        info = sf.info(str(p))
        x, rate = sf.read(str(p), dtype='float64', always_2d=True)
        data[part] = x
        peak = float(np.max(np.abs(x)))
        tp = max(float(np.max(np.abs(signal.resample_poly(x[:, c], 4, 1)))) for c in range(x.shape[1]))
        clipped = int(np.sum(np.abs(x) >= 0.999))
        mono = np.max(np.abs(x), axis=1)
        quiet = mono < 10 ** (-90 / 20)
        runs = np.diff(np.flatnonzero(np.diff(np.r_[0, quiet.astype(int), 0])))[::2] if quiet.any() else [0]
        rec = recorded.get(p.name, {})
        stems[part] = dict(
            format=f'{info.format}/{info.subtype}', rate=rate, channels=x.shape[1],
            samples=len(x), exact=len(x) == n * SPF, sha_matches_json=sha(p) == rec.get('sha256'),
            peak_dbfs=round(db(peak), 2), true_peak_dbtp=round(db(tp), 2),
            rms_dbfs=round(db(rms(x)), 2), clipped_samples=clipped,
            dc=[round(float(v), 6) for v in x.mean(axis=0)],
            longest_silence_s=round(float(max(runs)) / RATE, 3),
            first_100ms_dbfs=round(db(rms(x[:4800])), 1),
            last_100ms_dbfs=round(db(rms(x[-4800:])), 1),
        )
        if rate != RATE or len(x) != n * SPF or clipped or tp > 1.0 or not stems[part]['sha_matches_json']:
            bad.append(f'audio {part}')
    report['audio'] = stems

    # 4. Mix consistency.
    mix, eff, arc = data['mix'], data['effects'], data['archive']
    A = np.stack([eff.mean(1), arc[:, 0]], 1)
    coef, *_ = np.linalg.lstsq(A, mix.mean(1), rcond=None)
    resid = mix.mean(1) - A @ coef
    report['mix_model'] = dict(
        effects_gain=round(float(coef[0]), 4),
        archive_gain=round(float(coef[1]), 4),
        residual_db_vs_mix=round(db(rms(resid)) - db(rms(mix.mean(1))), 1),
    )

    # 5. Sync: archive energy inside subtitle cues vs outside.
    a = arc[:, 0]
    inside = np.zeros(len(a), bool)
    per = []
    for c in en:
        i, j = int(round(c['a'] * RATE)), int(round(c['b'] * RATE))
        inside[i:j] = True
        seg = a[i:j]
        env = np.sqrt(np.convolve(np.square(seg), np.ones(1920) / 1920, 'same')) if len(seg) > 1920 else seg
        active = float(np.mean(env > 10 ** (-45 / 20))) if len(env) else 0.0
        per.append(dict(
            i=c['i'], start=round(c['a'], 3), dbfs=round(db(rms(seg)), 1),
            voiced=round(active, 2), card=c['text'].startswith('['),
        ))
    speech = [p for p in per if not p['card']]
    hop = RATE // 100
    n_hop = (len(a) // hop) * hop
    env_h = np.sqrt(np.mean(a[:n_hop].reshape(-1, hop) ** 2, axis=1))
    env_db = 20 * np.log10(np.maximum(env_h, 1e-5))
    mask_h = inside[:n_hop:hop].astype(float)
    lags = np.arange(-200, 201)
    corrs = [float(np.corrcoef(np.roll(mask_h, int(k)), env_db)[0, 1]) for k in lags]
    best_lag_s = float(lags[int(np.argmax(corrs))]) / 100.0
    report['sync'] = dict(
        inside_dbfs=round(db(rms(a[inside])), 1),
        outside_dbfs=round(db(rms(a[~inside])), 1),
        best_lag_s=best_lag_s, cues_checked=len(speech),
        weakest=sorted(speech, key=lambda p: p['voiced'])[:5],
        silent_cues=[p['i'] for p in speech if p['voiced'] < 0.25],
        transcript_cards=[p['i'] for p in per if p['card']],
    )
    if abs(best_lag_s) > 0.15:
        bad.append(f'subtitles offset by {best_lag_s:+.2f} s')
    if report['sync']['silent_cues']:
        bad.append('subtitle cues without archive speech: %s' % report['sync']['silent_cues'])
    report['ok'] = not bad
    print(json.dumps(report, indent=1, ensure_ascii=False))
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('cut', nargs='?', default='apollo11', help='Cut name (default: apollo11)')
    p.add_argument('--out', type=Path, default=ROOT / 'out/refine', help='Refined outputs root directory')
    args = p.parse_args()
    sys.exit(0 if verify(args.cut, args.out)['ok'] else 1)


if __name__ == '__main__':
    main()
