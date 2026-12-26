"""Build and verify the 48 kHz stereo audio master for the refined 3m52s edition.

Defaults to the public effects-and-ambience soundtrack (no licensed score):
  - Starts from the baseline production ambience bed (out/audio/ambience.wav)
  - Replaces the LB.S2/LB.S3 seam with the continuous LB stem
    (out/audio/stems/LB/ambience.wav) with bit-identical boundary alignment
  - Emits lossless 24-bit 48 kHz stereo FLAC: <out>/orig352_no_music.flac

With --with-music (and a user-supplied separately licensed score via --score or
sound/music/score.mp3), applies the canonical score edit, drawn gain-staging
envelopes, and zero-phase <120 Hz launch low-end carve to emit
<out>/orig352_bgm_mix.flac.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import wave

import numpy as np
from scipy import signal
import soundfile as sf

ROOT = Path(__file__).resolve().parents[2]
RATE, PF, K = 48000, 2000, 5578
WANT = K * PF  # 11,156,000 stereo samples = 232.416667 s
CANONICAL_SCORE_SAMPLES = 10_295_297

MUSIC_ENV_PTS = [
    (423, 0.0), (476, -2.0), (704, -2.0), (915, 0.0),          # launch roar duck (ends before LC.S5 surge)
    (3333, 0.0), (3343, -2.0), (3450, -2.0), (3478, 0.0),      # first 1202 (G.S4-G.S5)
    (3875, 0.0), (3885, -2.0), (3970, -2.0), (3988, 0.0),      # I.S2 DSKY key clicks
    (4730, 0.0), (4778, -3.0), (4919, -3.0), (4943, -6.0),     # touchdown & engine cutoff silence
    (5129, -6.0), (5201, +6.0),                                # closing chord lift
]
SFX_ENV_PTS = [
    (423, 0.0), (476, +3.0), (704, +3.0), (915, 0.0),
    (3333, 0.0), (3343, +3.0), (3450, +3.0), (3478, 0.0),
    (3875, 0.0), (3885, +3.0), (3970, +3.0), (3988, 0.0),
    (4730, 0.0), (4778, +4.0),
]
LAUNCH_LOW_EQ_PTS = [(423, 0.0), (476, -2.0), (704, -2.0), (915, 0.0)]


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fp:
        for b in iter(lambda: fp.read(4 << 20), b''):
            h.update(b)
    return h.hexdigest()


def gain_db(d):
    return np.power(10.0, np.asarray(d, dtype=np.float64) / 20.0).astype(np.float32)


def envelope_curve(n_samples, points):
    """Piecewise-linear dB curve on 1-based film frame clock."""
    t, d = zip(*points)
    return np.interp(np.arange(n_samples, dtype=np.float64), (np.asarray(t, dtype=np.float64) - 1.0) * PF, d)


def measure_ebur128(arr):
    p = subprocess.run(
        ['ffmpeg', '-nostdin', '-v', 'info', '-nostats', '-f', 'f32le', '-ar', str(RATE), '-ac', '2', '-i', '-',
         '-af', 'volumedetect,ebur128=peak=true', '-f', 'null', '-'],
        input=arr.astype('<f4').tobytes(), capture_output=True, check=True,
    )
    err = p.stderr.decode(errors='replace')
    lufs = float(re.findall(r'Integrated loudness:\s*\n\s*I:\s*([-0-9.]+)\s*LUFS', err)[-1])
    lra = float(re.findall(r'Loudness range:\s*\n\s*LRA:\s*([-0-9.]+)\s*LU', err)[-1])
    tp = float(re.findall(r'True peak:\s*\n\s*Peak:\s*([-0-9.]+)\s*dBFS', err)[-1])
    mean = float(re.findall(r'mean_volume:\s*([-0-9.]+)\s*dB', err)[-1])
    mx = float(re.findall(r'max_volume:\s*([-0-9.]+)\s*dB', err)[-1])
    return dict(lufs=lufs, lra=lra, true_peak_dbtp=tp, mean_db=mean, max_db=mx)


def load_sfx_bed(amb_path, lb_stem_path):
    """Load ambience.wav and apply the bit-identical continuous LB.S2/LB.S3 stem swap."""
    with wave.open(str(amb_path)) as w:
        assert w.getframerate() == RATE and w.getnchannels() == 2 and w.getsampwidth() == 2
        amb_i16 = np.frombuffer(w.readframes(w.getnframes()), np.int16).reshape(-1, 2).copy()
    assert len(amb_i16) == WANT, (len(amb_i16), WANT)

    with wave.open(str(lb_stem_path)) as w:
        assert w.getframerate() == RATE and w.getnchannels() == 2 and w.getsampwidth() == 2
        lb_i16 = np.frombuffer(w.readframes(w.getnframes()), np.int16).reshape(-1, 2).copy()

    amb_orig_i16 = amb_i16.copy()
    amb_i16[564_000:950_000] = lb_i16[140_000:526_000]
    assert np.array_equal(amb_i16[425_440:1_404_560], lb_i16[1_440:980_560]), 'LB continuity check failed'
    assert np.array_equal(amb_i16[:564_000], amb_orig_i16[:564_000])
    assert np.array_equal(amb_i16[950_000:], amb_orig_i16[950_000:])
    sfx = amb_i16.astype(np.float32) / 32768.0

    # Verify J.S4 engine cutoff drop (film frames 4906..4918 vs 4920..4967)
    pre_cut_rms = 20 * np.log10(np.sqrt(np.mean(sfx[(4906 - 1) * PF:4918 * PF] ** 2)) + 1e-12)
    post_cut_rms = 20 * np.log10(np.sqrt(np.mean(sfx[(4920 - 1) * PF:4967 * PF] ** 2)) + 1e-12)
    cutoff_drop_db = float(pre_cut_rms - post_cut_rms)
    print(f'J.S4 engine cutoff drop (f6-18 -> f20-67): {cutoff_drop_db:.2f} dB '
          f'(pre={pre_cut_rms:.1f}, post={post_cut_rms:.1f})', flush=True)
    assert cutoff_drop_db > 11.0, cutoff_drop_db
    return sfx, cutoff_drop_db


def build_public_sfx(amb_path, lb_stem_path, out_dir):
    sfx, cutoff_drop_db = load_sfx_bed(amb_path, lb_stem_path)
    lv = measure_ebur128(sfx)
    trim_db = 0.0
    out_arr = sfx
    if lv['true_peak_dbtp'] > -1.2:
        trim_db = round(-1.5 - lv['true_peak_dbtp'], 2)
        out_arr = (sfx * gain_db(trim_db)).astype(np.float32)
        lv = measure_ebur128(out_arr)
    assert lv['true_peak_dbtp'] <= -1.2, f'True peak too hot: {lv}'
    assert np.isfinite(out_arr).all()

    out_dir.mkdir(parents=True, exist_ok=True)
    flac_path = out_dir / 'orig352_no_music.flac'
    sf.write(flac_path, out_arr, RATE, subtype='PCM_24', format='FLAC')
    info = sf.info(flac_path)
    assert info.frames == WANT and info.samplerate == RATE and info.channels == 2

    report = dict(
        mode='no_music',
        flac=str(flac_path),
        flac_sha256=sha256(flac_path),
        ambience_sha256=sha256(amb_path),
        lb_stem_sha256=sha256(lb_stem_path),
        samples=WANT,
        seconds=WANT / RATE,
        trim_db=trim_db,
        levels=lv,
        checks=dict(
            lb_bit_identical=True,
            rest_sfx_bit_identical=True,
            js4_cutoff_drop_db=round(cutoff_drop_db, 2),
        ),
    )
    (out_dir / 'orig352_no_music_audio_report.json').write_text(json.dumps(report, indent=2) + '\n')
    print('WROTE', flac_path, 'SHA256=' + report['flac_sha256'][:16], 'LUFS=', lv['lufs'], 'TP=', lv['true_peak_dbtp'])


def build_bgm_mix(amb_path, lb_stem_path, score_path, out_dir):
    if not score_path.is_file():
        raise SystemExit(
            f'Score file not found: {score_path}. '
            'The separately licensed production score is not redistributed in this repository; '
            'omit --with-music for the public effects-and-ambience soundtrack, or pass --score <path>.'
        )

    sfx, cutoff_drop_db = load_sfx_bed(amb_path, lb_stem_path)

    raw_bytes = subprocess.run(
        ['ffmpeg', '-nostdin', '-v', 'error', '-i', str(score_path), '-vn',
         '-f', 'f32le', '-ac', '2', '-ar', str(RATE), '-'],
        check=True, stdout=subprocess.PIPE,
    ).stdout
    raw_mp3 = np.frombuffer(raw_bytes, '<f4').reshape(-1, 2).copy()

    canonical_score = (len(raw_mp3) == CANONICAL_SCORE_SAMPLES)
    music = np.zeros((WANT, 2), dtype=np.float32)
    music_edit_info = dict(raw_samples=len(raw_mp3), canonical_splice=canonical_score)
    if canonical_score:
        d, l, h = 561951, 2810352 - 720, 2810352 + 720
        u, v = raw_mp3[l:h].astype(np.float64), raw_mp3[l - d:h - d].astype(np.float64)
        splice_rho = float(np.sum(u * v) / (np.sqrt(np.sum(u * u) * np.sum(v * v)) + 1e-12))
        assert splice_rho <= 0.25, f'Unexpected high splice correlation {splice_rho}'
        r = np.linspace(0, 1, 1440, dtype=np.float32)[:, None] * (np.pi / 2)
        music_cut = np.concatenate([raw_mp3[:l], raw_mp3[l:h] * np.cos(r) + raw_mp3[l - d:h - d] * np.sin(r), raw_mp3[h - d:]])
        assert len(music_cut) == 10_857_248
        assert np.array_equal(music_cut[:l], raw_mp3[:l])
        assert np.array_equal(music_cut[h:], raw_mp3[h - d:])
        music[:len(music_cut)] = music_cut
        t0_tail, t1_tail = 10_824_000, 10_857_248
        music_edit_info.update(splice_d=d, splice_l=l, splice_h=h, splice_rho=round(splice_rho, 5),
                               edited_samples=len(music_cut), tail_fade=[t0_tail, t1_tail])
    else:
        n_copy = min(len(raw_mp3), WANT)
        music[:n_copy] = raw_mp3[:n_copy]
        t1_tail = n_copy
        t0_tail = max(0, n_copy - int(0.7 * RATE))
        music_edit_info.update(edited_samples=n_copy, tail_fade=[t0_tail, t1_tail])

    n_head = int(0.010 * RATE)  # 10 ms head declick
    music[:n_head] *= np.linspace(0.0, 1.0, n_head, dtype=np.float32)[:, None]
    if t1_tail > t0_tail:
        w_tail = 0.5 * (1.0 + np.cos(np.linspace(0.0, np.pi, t1_tail - t0_tail, dtype=np.float32)))[:, None]
        music[t0_tail:t1_tail] *= w_tail

    # Zero-phase 4th-order Butterworth low-pass at 120 Hz for launch low-end carve
    sos_lp = signal.butter(4, 120.0, btype='lowpass', fs=RATE, output='sos')
    low_120 = signal.sosfiltfilt(sos_lp, music, axis=0).astype(np.float32)
    g_low = gain_db(envelope_curve(WANT, LAUNCH_LOW_EQ_PTS))[:, None]
    music_eq = music + (g_low - 1.0) * low_120

    m_gain = gain_db(-7.2 + envelope_curve(WANT, MUSIC_ENV_PTS))[:, None]
    s_gain = gain_db(-6.0 + envelope_curve(WANT, SFX_ENV_PTS))[:, None]

    mix_raw = music_eq * m_gain + sfx * s_gain
    lv_pre = measure_ebur128(mix_raw)
    print('Pre-trim mix:', lv_pre, flush=True)

    trim_db = 0.0
    if abs(lv_pre['lufs'] - (-16.5)) > 0.25:
        trim_db = round(-16.5 - lv_pre['lufs'], 2)
    mix = (mix_raw * gain_db(trim_db)).astype(np.float32)
    lv = measure_ebur128(mix)
    print(f'Final mix (trim={trim_db:+.2f} dB):', lv, flush=True)
    assert -17.5 <= lv['lufs'] <= -15.8, f'LUFS out of target: {lv}'
    assert lv['true_peak_dbtp'] <= -1.2, f'True peak too hot: {lv}'
    assert np.isfinite(mix).all()

    checks = dict(
        lb_bit_identical=True,
        rest_sfx_bit_identical=True,
        js4_cutoff_drop_db=round(cutoff_drop_db, 2),
    )
    if canonical_score:
        sos_bp = signal.butter(4, [300.0, 4000.0], btype='bandpass', fs=RATE, output='sos')
        mix_bp = signal.sosfiltfilt(sos_bp, mix.mean(axis=1))
        raw_bp = signal.sosfiltfilt(sos_bp, raw_mp3.mean(axis=1))
        win_errs, win_corrs = [], []
        max_search = 64
        for t0 in range(4, 224, 2):
            if t0 == 58:
                continue
            i0 = t0 * RATE
            n_w = 2 * RATE
            expected_lag = 0 if t0 < 58 else d
            r0 = i0 - expected_lag
            if r0 < max_search or r0 + n_w + max_search > len(raw_bp):
                continue
            seg_m = mix_bp[i0:i0 + n_w]
            best_off, best_c = 0, -1.0
            m_norm = np.linalg.norm(seg_m) + 1e-12
            for off in range(-max_search, max_search + 1):
                seg_r = raw_bp[r0 + off:r0 + off + n_w]
                c = float(np.dot(seg_m, seg_r) / (m_norm * (np.linalg.norm(seg_r) + 1e-12)))
                if c > best_c:
                    best_c, best_off = c, off
            win_corrs.append((t0, expected_lag, best_off, round(best_c, 4)))
            if abs(best_off) > 1 or best_c < 0.15:
                win_errs.append((t0, expected_lag, best_off, round(best_c, 4)))
        print(f'Windowed BGM lag check: {len(win_corrs)} windows checked, '
              f'min_corr={min(x[3] for x in win_corrs):.4f}, errs={win_errs}', flush=True)
        assert not win_errs, f'BGM lag errors: {win_errs[:5]}'
        checks.update(
            windowed_lag_windows=len(win_corrs),
            windowed_lag_min_corr=min(x[3] for x in win_corrs),
            windowed_lag_max_err_samples=max(abs(x[2]) for x in win_corrs),
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    flac_path = out_dir / 'orig352_bgm_mix.flac'
    sf.write(flac_path, mix, RATE, subtype='PCM_24', format='FLAC')
    info = sf.info(flac_path)
    assert info.frames == WANT and info.samplerate == RATE and info.channels == 2

    report = dict(
        mode='with_music',
        flac=str(flac_path),
        flac_sha256=sha256(flac_path),
        score_sha256=sha256(score_path),
        ambience_sha256=sha256(amb_path),
        lb_stem_sha256=sha256(lb_stem_path),
        samples=WANT,
        seconds=WANT / RATE,
        music_edit=music_edit_info,
        gain_staging=dict(
            music_static_db=-7.2, sfx_static_db=-6.0, final_trim_db=trim_db,
            music_env=MUSIC_ENV_PTS, sfx_env=SFX_ENV_PTS, launch_low120_eq=LAUNCH_LOW_EQ_PTS,
        ),
        levels=lv,
        checks=checks,
    )
    (out_dir / 'orig352_audio_report.json').write_text(json.dumps(report, indent=2) + '\n')
    print('WROTE', flac_path, 'SHA256=' + report['flac_sha256'][:16], 'ALL CHECKS PASS')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--ambience', type=Path, default=ROOT / 'out/audio/ambience.wav',
                   help='Baseline stereo effects/ambience WAV (from ./run_all.sh sound)')
    p.add_argument('--lb-stem', type=Path, default=ROOT / 'out/audio/stems/LB/ambience.wav',
                   help='Continuous LB ambience stem WAV (from ./run_all.sh sound)')
    p.add_argument('--out', type=Path, default=ROOT / 'out/refine/3m52',
                   help='Output directory for FLAC master and report JSON')
    p.add_argument('--with-music', action='store_true',
                   help='Mix with a user-supplied separately licensed score (default: effects-only)')
    p.add_argument('--score', type=Path, default=ROOT / 'sound/music/score.mp3',
                   help='Path to separately licensed production score (used only with --with-music)')
    args = p.parse_args()

    out_dir = args.out.resolve()
    if args.with_music:
        build_bgm_mix(args.ambience.resolve(), args.lb_stem.resolve(), args.score.resolve(), out_dir)
    else:
        build_public_sfx(args.ambience.resolve(), args.lb_stem.resolve(), out_dir)


if __name__ == '__main__':
    main()
