"""Single-generation 4K documentary ASS-hardsub conform, encode, and verification for Apollo 11.

Stdlib only (plus ffmpeg/ffprobe with libass).

Outputs <out>/film/apollo11_4k.mp4:
  - 3840x2160, 24/1 fps, 10,120 frames (421.667 s), yuv420p, bt709 tv-range
  - libx264 High profile, CRF 16, -movflags +faststart
  - Single-generation burned-in 4K documentary ASS hardsubs (apollo11.en.ass + staged OFL fontsdir)
    directly from 4K RGB PNGs (zero libass font fallbacks)
  - Zero softsub tracks (-sn)
  - Single stereo AAC 256k (-aac_pns 0) 48 kHz audio track (eng, "Archival radio + effects")
    from apollo11.mix.flac (-19.2 LUFS, <= -1.5 dBTP, 0 ms A/V sync)
  - Exact TV-black endpoints (YAVG=16.0, YMAX=16.0) on frame 1, tail-fade end (title-1), and final frame

Steps: plan | conform | testsub | encode | verify | all
"""
import argparse
import ast
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess as sp
import tempfile
import time

FPS, RATE, SPF = 24, 48000, 2000
HERE = Path(__file__).resolve()
ROOT = HERE.parents[2]
FF = os.environ.get('FFMPEG', 'ffmpeg')
FP = os.environ.get('FFPROBE', 'ffprobe')
MATRIX = 'out_color_matrix=bt709:out_range=tv'
YUV_SCALE = f'{MATRIX}:flags=lanczos+accurate_rnd+full_chroma_inp'
PARAMS = 'setparams=colorspace=bt709:color_primaries=bt709:color_trc=bt709:range=tv'
TAGS = ['-colorspace', 'bt709', '-color_primaries', 'bt709', '-color_trc', 'bt709', '-color_range', 'tv']
PNG_IEND = b'\x00\x00\x00\x00IEND\xaeB\x60\x82'
ALLOWED_FONTS = {
    'Inter-Medium',
    'Inter-SemiBold',
    'JetBrainsMono-Medium',
    'JetBrainsMono-Bold',
    'InstrumentSans-Italic',
}


def digest(p, algo='sha256'):
    h = hashlib.new(algo)
    with open(p, 'rb') as fp:
        for buf in iter(lambda: fp.read(4 << 20), b''):
            h.update(buf)
    return h.hexdigest()


def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name('.' + path.name + '.part')
    tmp.write_text(json.dumps(obj, indent=1, ensure_ascii=False) + '\n')
    os.replace(tmp, path)


def check_png(p, width, height):
    """Verify PNG signature, IHDR size, 8/16-bit RGB (no alpha), and trailing IEND chunk."""
    with open(p, 'rb') as fp:
        head = fp.read(26)
        if len(head) < 26 or head[:8] != b'\x89PNG\r\n\x1a\n' or head[12:16] != b'IHDR':
            return 'bad png header'
        w = int.from_bytes(head[16:20], 'big')
        h = int.from_bytes(head[20:24], 'big')
        bit_depth, color_type = head[24], head[25]
        if [w, h] != [width, height]:
            return f'size {[w, h]}'
        if bit_depth not in (8, 16) or color_type != 2:
            return f'png format depth={bit_depth} type={color_type}'
        fp.seek(0, os.SEEK_END)
        if fp.tell() < 45:
            return 'truncated png'
        fp.seek(-12, os.SEEK_END)
        if fp.read(12) != PNG_IEND:
            return 'missing IEND'
    return None


def timeline(edl):
    """Yield (timeline frame, key, source frame, changed, cut_index) matching refine/edit.Cut.frames()."""
    rows = list(csv.DictReader(open(edl, newline='')))
    want = 1
    for r in rows:
        idx = int(r['index'])
        f, g, a, b = (int(r[k]) for k in 'fgab')
        take = ast.literal_eval(r['take'])
        assert f == want and g >= f, r
        assert take or a == b or (b - a == g - f), f'unexplained freeze/stretch in cut {r}'
        assert not take or len(take) == g - f + 1, r
        for i in range(g - f + 1):
            yield f + i, r['key'], take[i] if take else min(a + i, b), r['changed'] == 'True', idx
        want = g + 1


def base_path(base, key, src):
    scene, shot = key.split('.S')
    return base / 'frames' / scene / f'{int(shot) * 1000 + src:04d}.png'


def _parse_ass_ts(ts):
    h, m, s = ts.strip().split(':')
    return int(h) * 3600 + int(m) * 60 + float(s)


def parse_ass(path):
    """Return list of (start_s, end_s, style, name, plain_text) from an ASS file."""
    out = []
    for line in Path(path).read_text(encoding='utf8').splitlines():
        if not line.startswith('Dialogue:'):
            continue
        parts = line[len('Dialogue:'):].split(',', 9)
        if len(parts) < 10:
            continue
        st = _parse_ass_ts(parts[1])
        en = _parse_ass_ts(parts[2])
        style = parts[3].strip()
        name = parts[4].strip()
        raw = parts[9]
        plain = re.sub(r'\{[^}]*\}', '', raw).replace(r'\N', ' ').strip()
        out.append((st, en, style, name, plain))
    return out


def ff_version():
    return sp.check_output([FF, '-hide_banner', '-version'], text=True).splitlines()[0]


def probe(path):
    return json.loads(sp.check_output([FP, '-v', 'error', '-count_frames', '-show_streams', '-show_format',
                                       '-of', 'json', str(path)]))


def check_faststart(mp4_path):
    """Verify moov atom precedes mdat atom in MP4 container."""
    boxes = []
    with open(mp4_path, 'rb') as fp:
        pos = 0
        size_total = os.fstat(fp.fileno()).st_size
        while pos + 8 <= size_total and len(boxes) < 16:
            fp.seek(pos)
            hdr = fp.read(8)
            sz, name = struct.unpack('>I4s', hdr)
            tag = name.decode('latin1')
            if sz == 1:
                sz = struct.unpack('>Q', fp.read(8))[0]
            elif sz == 0:
                sz = size_total - pos
            boxes.append((tag, pos, sz))
            if tag in ('moov', 'mdat') and any(b[0] == 'moov' for b in boxes) and any(b[0] == 'mdat' for b in boxes):
                break
            pos += sz
    names = [b[0] for b in boxes]
    return ('moov' in names and 'mdat' in names and names.index('moov') < names.index('mdat')), names


def audio_levels(path, stream_spec='0:a:0'):
    """Decode an audio stream completely with -xerror; return mean/max dBFS + EBU R128 LUFS/LRA/TruePeak."""
    r = sp.run([FF, '-v', 'info', '-nostats', '-xerror', '-i', str(path), '-map', stream_spec,
                '-af', 'volumedetect,ebur128=peak=true', '-f', 'null', '-'],
               capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'audio decode failed {path} {stream_spec}: {r.stderr[-400:]}')
    mean_m = re.findall(r'mean_volume:\s*([-0-9.]+)\s*dB', r.stderr)
    max_m = re.findall(r'max_volume:\s*([-0-9.]+)\s*dB', r.stderr)
    lufs_m = re.findall(r'Integrated loudness:\s*\n\s*I:\s*([-0-9.]+)\s*LUFS', r.stderr)
    lra_m = re.findall(r'Loudness range:\s*\n\s*LRA:\s*([-0-9.]+)\s*LU', r.stderr)
    tp_m = re.findall(r'True peak:\s*\n\s*Peak:\s*([-0-9.]+)\s*dBFS', r.stderr)
    return dict(mean_db=float(mean_m[-1]) if mean_m else None,
                max_db=float(max_m[-1]) if max_m else None,
                lufs=float(lufs_m[-1]) if lufs_m else None,
                lra=float(lra_m[-1]) if lra_m else None,
                true_peak_dbtp=float(tp_m[-1]) if tp_m else None)


def audio_sync_lag_samples(mp4_path, flac_path, start_s=28.0, dur_s=12.0, max_lag=480):
    """Measure exact sample lag between encoded MP4 AAC audio and source FLAC mix (stdlib only)."""
    def read_mono_i16(src):
        raw = sp.check_output([FF, '-v', 'error', '-ss', str(start_s), '-t', str(dur_s),
                               '-i', str(src), '-map', '0:a:0', '-ac', '1', '-ar', str(RATE),
                               '-f', 's16le', '-'])
        return struct.unpack(f'<{len(raw) // 2}h', raw)

    a = read_mono_i16(flac_path)
    b = read_mono_i16(mp4_path)
    n = min(len(a), len(b))
    assert n > 4 * max_lag, f'too few audio samples {n}'
    lo, hi = max_lag, n - max_lag

    def corr(lag, step):
        s = 0.0
        for i in range(lo, hi, step):
            s += a[i] * b[i + lag]
        return s

    best_coarse = max(range(-max_lag, max_lag + 1, 4), key=lambda k: corr(k, 16))
    best_lag = max(range(max(-max_lag, best_coarse - 12), min(max_lag, best_coarse + 12) + 1),
                   key=lambda k: corr(k, 2))
    s_ab = s_aa = s_bb = s_0 = 0.0
    for i in range(lo, hi, 2):
        ai, bi, b0 = a[i], b[i + best_lag], b[i]
        s_ab += ai * bi
        s_0 += ai * b0
        s_aa += ai * ai
        s_bb += bi * bi
    denom = (s_aa * s_bb) ** 0.5 or 1.0
    return dict(lag_samples=best_lag, lag_ms=round(1000.0 * best_lag / RATE, 3),
                corr_best=round(s_ab / denom, 5), corr_zero=round(s_0 / denom, 5))


def plan(opt):
    if not opt.base:
        raise SystemExit('--base is required for plan')
    width, height = opt.size
    edl_sha = digest(opt.edl)
    rows, missing, bad = [], [], []
    plates = [Path(p) for p in opt.plates]
    checked = {}
    cut_roots = {}
    counts_by_root = {}
    keys_by_root = {}
    for t, key, src, changed, cut_idx in timeline(opt.edl):
        root_used = 'base'
        if changed:
            png = None
            for p in reversed(plates):
                cand = p / key / f'{src:04d}.png'
                if cand.is_file():
                    png = cand
                    root_used = str(p)
                    break
            if png is None and plates:
                png = plates[-1] / key / f'{src:04d}.png'
                root_used = str(plates[-1])
        else:
            png = base_path(Path(opt.base), key, src)
        cut_roots.setdefault((cut_idx, key), set()).add(root_used)
        counts_by_root[root_used] = counts_by_root.get(root_used, 0) + 1
        keys_by_root.setdefault(root_used, set()).add(key)
        rows.append(dict(t=t, cut=cut_idx, key=key, src=src, changed=changed, root=root_used, png=str(png)))
        if png is None or not png.is_file():
            missing.append((t, key, src))
            continue
        if png in checked:
            continue
        problem = check_png(png, width, height)
        if not problem:
            try:
                meta = json.loads(png.with_suffix('.json').read_text())
                if changed:
                    if meta.get('f') != src or meta.get('proof', 0) != 0 or meta.get('size') != [width, height]:
                        problem = f'receipt {meta}'
                    elif meta.get('bytes') != png.stat().st_size:
                        problem = 'bytes'
                    elif opt.hash and meta.get('sha256') != digest(png):
                        problem = 'sha256'
                else:
                    if meta.get('f') != src or meta.get('shot') != key.split('.')[1]:
                        problem = f'receipt {meta}'
            except (OSError, ValueError) as e:
                problem = repr(e)[:200]
        checked[png] = problem
        if problem:
            bad.append((t, key, src, problem))
    mixed = {f'{idx}:{key}': sorted(roots) for (idx, key), roots in cut_roots.items() if len(roots) > 1}
    n = len(rows)
    ok = not missing and not bad and not mixed
    summary = dict(ok=ok, cut=opt.cut, edl_sha256=edl_sha, size=[width, height], frames=n, seconds=n / FPS,
                   refined_frames=sum(r['changed'] for r in rows), base_frames=sum(not r['changed'] for r in rows),
                   unique_sources=len({r['png'] for r in rows}), missing=len(missing), bad=len(bad),
                   counts_by_root=counts_by_root,
                   keys_by_root={k: sorted(v) for k, v in keys_by_root.items()},
                   mixed_cuts=mixed, missing_by_key={}, bad_examples=bad[:20], plates=opt.plates, base=opt.base)
    for t, key, src in missing:
        summary['missing_by_key'].setdefault(key, []).append(src)
    out = Path(opt.out)
    out.mkdir(parents=True, exist_ok=True)
    write(out / 'frames.json', dict(summary=summary, rows=rows))
    print(json.dumps({k: (v if k != 'missing_by_key' else {a: len(b) for a, b in v.items()})
                      for k, v in summary.items()}, ensure_ascii=False), flush=True)
    if not ok:
        raise SystemExit('plan: %d missing, %d bad, %d mixed cuts' % (len(missing), len(bad), len(mixed)))
    return rows


def load_plan(opt):
    out = Path(opt.out)
    data = json.loads((out / 'frames.json').read_text())
    s = data['summary']
    edl_sha = digest(opt.edl)
    if not s.get('ok'):
        raise SystemExit('Refusing failed plan in frames.json')
    if s.get('cut') != opt.cut or s.get('edl_sha256') != edl_sha or s.get('size') != opt.size:
        raise SystemExit(f'Stale frames.json (cut/edl/size mismatch with {opt.edl})')
    return data['rows'], s


def tail_fade_range(rows, title_key, tail_fade):
    title = next((r['t'] for r in rows if r['key'] == title_key), None)
    if not title or not tail_fade:
        return None, {}
    fade = {title - tail_fade - 1 + j: 1.0 - j / tail_fade for j in range(1, tail_fade + 1)}
    return title, fade


def conform(opt):
    out = Path(opt.out)
    rows, _ = load_plan(opt)
    seq = out / 'sequence'
    if seq.exists():
        shutil.rmtree(seq)
    seq.mkdir(parents=True)
    faded = out / 'faded'
    if faded.exists():
        shutil.rmtree(faded)
    faded.mkdir(exist_ok=True)
    title, fade = tail_fade_range(rows, opt.title_key, opt.tail_fade)
    for r in rows:
        src = Path(r['png'])
        if r['t'] in fade:
            dst = faded / f"{r['t']:06d}.png"
            s = '%.5f' % fade[r['t']]
            sp.run([FF, '-nostdin', '-v', 'error', '-y', '-i', str(src),
                    '-vf', f'lutrgb=r=val*{s}+0.5:g=val*{s}+0.5:b=val*{s}+0.5',
                    '-frames:v', '1', '-pix_fmt', 'rgb24', str(dst)], check=True)
            src = dst
        (seq / f"{r['t']:06d}.png").symlink_to(src.resolve())
    print('conform', len(rows), 'frames, title_t=', title, 'tail_fade=',
          sorted(fade)[:1], '..', sorted(fade)[-1:], flush=True)


def check_mix_stem(opt, n):
    mix = Path(opt.audio) / f'{opt.cut}.mix.flac'
    d = probe(mix)
    s = d['streams'][0]
    if (s['codec_type'] != 'audio' or int(s['sample_rate']) != RATE or int(s['channels']) != 2 or
            int(s['duration_ts']) != n * SPF):
        raise SystemExit(f'Bad audio stem {mix}: rate={s.get("sample_rate")} ch={s.get("channels")} '
                         f'samples={s.get("duration_ts")} want={n * SPF}')
    return mix


def en_ass_path(opt):
    p = Path(opt.subs) / f'{opt.cut}.en.ass'
    if not p.is_file():
        raise SystemExit(f'Missing 4K Documentary ASS: {p}')
    return p


def stage_fonts_dir(fonts_dir, tmp_dir):
    """Link only TTF/OTF font files into a clean temp dir so libass ignores *-OFL.txt license files."""
    if not fonts_dir:
        raise SystemExit('--fonts is required for 4K Documentary ASS rendering')
    src_dir = Path(fonts_dir).resolve()
    dst_dir = Path(tmp_dir) / 'fonts'
    dst_dir.mkdir(parents=True, exist_ok=True)
    fonts = sorted(p for p in src_dir.iterdir() if p.is_file() and p.suffix.lower() in ('.ttf', '.otf'))
    if not fonts:
        raise SystemExit(f'No TTF/OTF font files found in {src_dir}')
    for f in fonts:
        (dst_dir / f.name).symlink_to(f)
    return dst_dir


def build_sub_filter(ass_file, fonts_dir):
    if not fonts_dir:
        raise SystemExit('--fonts is required for 4K Documentary ASS rendering')
    return f"ass='{ass_file}':fontsdir='{fonts_dir}'"


def check_libass_log(stderr_text, require_all_fonts=True):
    font_lines = [l.split('fontselect:')[-1].strip() for l in stderr_text.splitlines() if 'fontselect:' in l]
    bad = [l for l in stderr_text.splitlines()
           if ('failed to find any fallback' in l or
               'Selected font is not the requested one' in l or
               'Glyph 0x' in l or
               'Error opening memory font' in l)]
    if bad:
        raise SystemExit(f'libass fallback/font error: {bad[:5]}')
    selected = set()
    unexpected = []
    for fl in font_lines:
        m = re.search(r'->\s*([^,]+)', fl)
        if m:
            face = m.group(1).strip()
            selected.add(face)
            if face not in ALLOWED_FONTS:
                unexpected.append(fl)
    if unexpected:
        raise SystemExit(f'libass selected unexpected/fallback font(s): {unexpected[:6]}')
    if require_all_fonts and selected != ALLOWED_FONTS:
        raise SystemExit(f'libass did not select all 5 staged OFL fonts! got={sorted(selected)} want={sorted(ALLOWED_FONTS)}')
    if not selected:
        raise SystemExit(f'libass printed no fontselect lines! font_lines={font_lines}')
    return sorted(selected), font_lines


def testsub(opt):
    """Render 4K test frames with apollo11.en.ass burned in to verify 0 libass font fallbacks."""
    ass_src = en_ass_path(opt)
    out = Path(opt.out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='apollo11_testsub_') as td:
        clean_fonts = stage_fonts_dir(opt.fonts, td)
        burn = build_sub_filter(ass_src, clean_fonts)
        vf = f"select=eq(n\\,48)+eq(n\\,110)+eq(n\\,2660)+eq(n\\,4100),{burn},scale={YUV_SCALE},format=yuv420p,{PARAMS}"
        res = sp.run([FF, '-y', '-nostdin', '-loglevel', 'info', '-f', 'lavfi',
                      '-i', 'color=c=black:s=3840x2160:r=24:d=175',
                      '-vf', vf, '-f', 'null', '-'],
                     capture_output=True, text=True)
    if res.returncode != 0:
        print(res.stderr[-2000:], flush=True)
        raise SystemExit(f'testsub failed rc={res.returncode}')
    selected, lines = check_libass_log(res.stderr, require_all_fonts=True)
    print('testsub OK (0 fallbacks):', selected, flush=True)
    for l in lines:
        print('  fontselect:', l, flush=True)


def encode(opt):
    out = Path(opt.out)
    rows, _ = load_plan(opt)
    report_path = Path(opt.report) if opt.report else (out / 'final_4k_verified.json')
    report_path.unlink(missing_ok=True)
    film = out / 'film'
    film.mkdir(parents=True, exist_ok=True)
    n = len(rows)
    assert n == opt.frames and len(list((out / 'sequence').glob('*.png'))) == n, n
    secs = n / FPS
    fade_out_st = max(0.0, (n - 1) / FPS - 0.6)
    fades = f'fade=t=in:st=0:d=0.400,fade=t=out:st={fade_out_st:.6f}:d=0.600'
    mix = check_mix_stem(opt, n)
    ass_src = en_ass_path(opt)

    tmp_dir = Path(tempfile.mkdtemp(prefix='apollo11_sub_'))
    try:
        plain_ass = tmp_dir / 'apollo11.en.ass'
        shutil.copyfile(ass_src, plain_ass)
        clean_fonts = stage_fonts_dir(opt.fonts, tmp_dir)
        burn = build_sub_filter(plain_ass, clean_fonts)
        graph = f'[0:v]{burn},scale={YUV_SCALE},format=yuv420p,{fades},{PARAMS}[v4]'
        dst = film / f'{opt.cut}_4k.mp4'
        cmd = [
            FF, '-y', '-nostdin', '-loglevel', 'info', '-nostats',
            '-xerror', '-err_detect', 'crccheck+explode', '-framerate', str(FPS),
            '-i', str(out / 'sequence' / '%06d.png'), '-i', str(mix),
            '-filter_complex', graph,
            '-map', '[v4]', '-map', '1:a', '-sn',
            '-c:v', 'libx264', '-preset', opt.preset, '-crf', str(opt.crf4k), '-pix_fmt', 'yuv420p',
            '-profile:v', 'high', *TAGS,
            '-c:a', 'aac', '-b:a', '256k', '-aac_pns', '0', '-ar', str(RATE), '-ac', '2',
            '-metadata:s:a:0', 'language=eng',
            '-metadata:s:a:0', 'title=Archival radio + effects',
            '-metadata:s:a:0', 'handler_name=Archival radio + effects',
            '-disposition:a:0', 'default',
            '-metadata', 'title=Apollo 11',
            '-movflags', '+faststart', '-t', f'{secs:.6f}', str(dst),
        ]
        t0 = time.time()
        res = sp.run(cmd, capture_output=True, text=True)
        (out / 'encode.log').write_text(res.stderr)
        if res.returncode != 0:
            print(res.stderr[-2500:], flush=True)
            raise SystemExit(f'ffmpeg encode failed rc={res.returncode}')
        selected, font_lines = check_libass_log(res.stderr, require_all_fonts=True)
        print('hardsub fontselect OK (0 fallbacks):', selected, flush=True)
        print('encoded', dst.name, round(dst.stat().st_size / 1e6, 2), 'MB in',
              round(time.time() - t0, 1), 's', flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def frame_luma_stats(video, frame_idx_0):
    r = sp.run([FF, '-v', 'info', '-nostats', '-i', str(video),
                '-vf', f'select=eq(n\\,{frame_idx_0}),signalstats,metadata=print',
                '-frames:v', '1', '-f', 'null', '-'], capture_output=True, text=True)
    yavg = re.findall(r'lavfi\.signalstats\.YAVG=([0-9.]+)', r.stderr)
    ymax = re.findall(r'lavfi\.signalstats\.YMAX=([0-9.]+)', r.stderr)
    ymin = re.findall(r'lavfi\.signalstats\.YMIN=([0-9.]+)', r.stderr)
    return dict(yavg=float(yavg[-1]) if yavg else None,
                ymax=float(ymax[-1]) if ymax else None,
                ymin=float(ymin[-1]) if ymin else None)


def frame_psnr(video, frame_idx_0, ref_png, width, height, crop=None):
    c_filt = f',crop={crop}' if crop else ''
    r = sp.run([FF, '-v', 'info', '-nostats', '-i', str(video), '-i', str(ref_png), '-filter_complex',
                f'[0:v]select=eq(n\\,{frame_idx_0}),setpts=N,scale={width}:{height}{c_filt},format=rgb24[a];'
                f'[1:v]{c_filt.lstrip(",") + "," if crop else ""}format=rgb24[b];[a][b]psnr',
                '-frames:v', '1', '-f', 'null', '-'],
               capture_output=True, text=True)
    m = re.findall(r'average:([0-9.]+|inf)', r.stderr)
    if not m:
        return None
    return float('inf') if m[-1] == 'inf' else float(m[-1])


def extract_frame(video, frame_idx_0, dst_png):
    sp.run([FF, '-y', '-nostdin', '-v', 'error', '-i', str(video),
            '-vf', f'select=eq(n\\,{frame_idx_0})', '-frames:v', '1', str(dst_png)], check=True)


def verify(opt):
    out = Path(opt.out)
    rows, plan_summary = load_plan(opt)
    report_path = Path(opt.report) if opt.report else (out / 'final_4k_verified.json')
    report_path.unlink(missing_ok=True)
    film = out / 'film'
    n, secs = len(rows), len(rows) / FPS
    mix = check_mix_stem(opt, n)
    ass_src = en_ass_path(opt)
    events = parse_ass(ass_src)
    stem_lvl = audio_levels(mix, '0:a:0')
    title_t, fade_map = tail_fade_range(rows, opt.title_key, opt.tail_fade)
    tail_black_t = max(fade_map) if fade_map else None

    enc_log = out / 'encode.log'
    font_selected, font_lines = ([], [])
    if enc_log.is_file():
        font_selected, font_lines = check_libass_log(enc_log.read_text(), require_all_fonts=True)

    master_4k = film / f'{opt.cut}_4k.mp4'
    d = probe(master_4k)
    s = d['streams']
    v = [x for x in s if x['codec_type'] == 'video']
    a = [x for x in s if x['codec_type'] == 'audio']
    t_sub = [x for x in s if x['codec_type'] == 'subtitle']

    problems = []
    if len(s) != 2 or len(v) != 1 or len(a) != 1 or len(t_sub) != 0:
        problems.append(f'streams total={len(s)} v={len(v)} a={len(a)} sub={len(t_sub)} (want 2,1,1,0)')
    v0 = v[0]
    w, h = opt.size
    if (v0['codec_name'] != 'h264' or v0.get('profile') != 'High' or
            v0['width'] != w or v0['height'] != h or
            int(v0['nb_read_frames']) != n or v0['avg_frame_rate'] != '24/1' or
            v0['pix_fmt'] != 'yuv420p' or v0.get('color_range') != 'tv' or
            any(v0.get(k) != 'bt709' for k in ('color_space', 'color_transfer', 'color_primaries'))):
        problems.append('video ' + json.dumps({k: v0.get(k) for k in
                        ('codec_name', 'profile', 'width', 'height', 'nb_read_frames',
                         'avg_frame_rate', 'pix_fmt', 'color_range', 'color_space',
                         'color_transfer', 'color_primaries')}))

    faststart_ok, mp4_boxes = check_faststart(master_4k)
    if not faststart_ok:
        problems.append(f'faststart failed: boxes={mp4_boxes}')

    a0 = a[0]
    if a0['codec_name'] != 'aac' or a0['sample_rate'] != str(RATE) or a0['channels'] != 2:
        problems.append(f'audio codec={a0.get("codec_name")} sr={a0.get("sample_rate")} ch={a0.get("channels")}')
    for st in (v0, a0):
        dur = float(st.get('duration', d['format']['duration']))
        if abs(dur - secs) > 0.025:
            problems.append(f'{st["codec_type"]} duration {dur:.4f} vs {secs:.4f}')
    tags = a0.get('tags', {})
    disp = a0.get('disposition', {})
    if (tags.get('language') != 'eng' or tags.get('handler_name') != 'Archival radio + effects' or
            disp.get('default') != 1):
        problems.append(f'audio meta/disp {tags} {disp}')
    a_lvl = audio_levels(master_4k, '0:a:0')
    if (a_lvl['mean_db'] is None or abs(a_lvl['mean_db'] - stem_lvl['mean_db']) > 0.3 or
            a_lvl['lufs'] is None or abs(a_lvl['lufs'] - stem_lvl['lufs']) > 0.3 or
            a_lvl['true_peak_dbtp'] is None or a_lvl['true_peak_dbtp'] > -1.5):
        problems.append(f'audio level {a_lvl} vs stem {stem_lvl}')

    sync = audio_sync_lag_samples(master_4k, mix)
    if abs(sync['lag_samples']) > 24 or sync['corr_best'] < 0.95:
        problems.append(f'audio sync lag {sync}')

    ep_first = frame_luma_stats(master_4k, 0)
    ep_tail = frame_luma_stats(master_4k, tail_black_t - 1) if tail_black_t else None
    ep_last = frame_luma_stats(master_4k, n - 1)
    for label, st in (('first', ep_first), ('tail_fade_end', ep_tail), ('last', ep_last)):
        if st is None:
            continue
        if st['yavg'] != 16.0 or st['ymax'] != 16.0:
            problems.append(f'endpoint {label} not exact TV black (YAVG=16.0,YMAX=16): {st}')

    def active_events(t_1):
        sec = (t_1 - 1) / FPS
        return [e for e in events if e[0] - 0.1 <= sec <= e[1] + 0.1]

    sp_report = []
    for t in sorted({max(12, min(n - 20, x)) for x in opt.spots}):
        ref = out / 'sequence' / f'{t:06d}.png'
        ev = active_events(t)
        crop = f'{w}:{int(h * 0.50)}:0:{int(h * 0.25)}' if ev else None
        psnr = frame_psnr(master_4k, t - 1, ref, w, h, crop=crop)
        entry = dict(t=t, key=rows[t - 1]['key'], src=rows[t - 1]['src'],
                     root=rows[t - 1]['root'], subtitled=bool(ev), psnr=psnr)
        if psnr is None or psnr < 34.0:
            problems.append(f'spot t={t} ({rows[t - 1]["key"]}#{rows[t - 1]["src"]}) low PSNR={psnr}')
        if (1 < t < n and rows[t - 1]['png'] != rows[t - 2]['png'] and
                rows[t - 1]['png'] != rows[t]['png'] and psnr != float('inf')):
            p_prev = frame_psnr(master_4k, t - 1, out / 'sequence' / f'{t - 1:06d}.png', w, h, crop=crop)
            p_next = frame_psnr(master_4k, t - 1, out / 'sequence' / f'{t + 1:06d}.png', w, h, crop=crop)
            entry['psnr_neighbors'] = [p_prev, p_next]
            if (p_prev is not None and p_prev > psnr + 0.5) or (p_next is not None and p_next > psnr + 0.5):
                problems.append(f'spot t={t} matches neighbor better than self: self={psnr} nb={[p_prev, p_next]}')
        sp_report.append(entry)

    sub_snaps = out / 'sub_verify'
    sub_snaps.mkdir(exist_ok=True)
    sub_checks = []
    for t_sub_f in opt.sub_spots:
        if not (1 <= t_sub_f <= n):
            continue
        ref = out / 'sequence' / f'{t_sub_f:06d}.png'
        p_full = frame_psnr(master_4k, t_sub_f - 1, ref, w, h, crop=None)
        p_mid = frame_psnr(master_4k, t_sub_f - 1, ref, w, h, crop=f'{w}:{int(h * 0.48)}:0:{int(h * 0.26)}')
        snap = sub_snaps / f't{t_sub_f:05d}_{rows[t_sub_f - 1]["key"]}.png'
        extract_frame(master_4k, t_sub_f - 1, snap)
        ev = [f'{e[3]}:{e[4]}' for e in events if e[0] <= (t_sub_f - 1) / FPS <= e[1] and e[4]]
        sc_entry = dict(t=t_sub_f, key=rows[t_sub_f - 1]['key'], src=rows[t_sub_f - 1]['src'],
                        events=sorted(set(ev)), psnr_full=p_full, psnr_mid=p_mid, snapshot=str(snap))
        sub_checks.append(sc_entry)
        if not ev:
            problems.append(f'sub_spot t={t_sub_f} has no active ASS text event')
        if p_mid is None or p_mid < 34.0:
            problems.append(f'sub_spot t={t_sub_f} mid-frame PSNR low: {p_mid}')
        if p_full is None or (p_mid - p_full) < 2.0:
            problems.append(f'sub_spot t={t_sub_f} full vs mid PSNR gap too small ({p_full} vs {p_mid})')

    report = dict(
        cut=opt.cut,
        mode='single_4k_documentary_ass_hardsub',
        edl_sha256=plan_summary['edl_sha256'],
        en_ass_sha256=digest(ass_src),
        en_ass_events=len(events),
        fonts_selected=font_selected,
        mix_flac_sha256=digest(mix),
        script_sha256=digest(HERE),
        size=opt.size,
        ffmpeg=ff_version(),
        counts_by_root=plan_summary.get('counts_by_root'),
        keys_by_root=plan_summary.get('keys_by_root'),
        stem_levels=stem_lvl,
        file=dict(
            name=master_4k.name,
            bytes=master_4k.stat().st_size,
            sha256=digest(master_4k, 'sha256'),
            md5=digest(master_4k, 'md5'),
            duration=float(d['format']['duration']),
            bit_rate=int(d['format']['bit_rate']),
            frames=int(v0['nb_read_frames']),
            streams=len(s),
            subtitle_streams=len(t_sub),
            faststart_ok=faststart_ok,
            mp4_boxes=mp4_boxes,
            video={k: v0.get(k) for k in ('codec_name', 'profile', 'width', 'height', 'avg_frame_rate',
                                          'pix_fmt', 'color_range', 'color_space', 'color_transfer',
                                          'color_primaries')},
            audio=dict(codec=a0.get('codec_name'), sample_rate=int(a0['sample_rate']),
                       channels=a0['channels'], language=tags.get('language'),
                       label=tags.get('handler_name'), default=disp.get('default'),
                       **a_lvl),
            audio_sync=sync,
        ),
        endpoints=dict(first=dict(t=1, **ep_first),
                       tail_fade_end=dict(t=tail_black_t, **ep_tail) if ep_tail else None,
                       last=dict(t=n, **ep_last)),
        title_start_t=title_t,
        spot_psnr=sp_report,
        hardsub_checks=sub_checks,
        problems=problems,
        ok=not problems,
    )
    write(report_path, report)
    print('verify', 'OK' if not problems else problems, flush=True)
    if problems:
        raise SystemExit(1)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('step', choices=['plan', 'conform', 'testsub', 'encode', 'verify', 'all'])
    p.add_argument('--cut', default='apollo11')
    p.add_argument('--edl')
    p.add_argument('--audio', default=str(ROOT / 'out/refine/audio'))
    p.add_argument('--subs', default=str(ROOT / 'out/refine/subtitles'))
    p.add_argument('--plates', nargs='*', default=[str(ROOT / 'out/refine/plates')],
                   help='Refined plate roots, later wins')
    p.add_argument('--base', default=str(ROOT / 'out'), help='Original run root holding frames/<scene>/')
    p.add_argument('--out', help='Output root')
    p.add_argument('--report', help='Verification JSON output path')
    p.add_argument('--size', type=int, nargs=2, default=[3840, 2160])
    p.add_argument('--crf4k', type=int, default=16)
    p.add_argument('--preset', default='medium')
    p.add_argument('--tail-fade', type=int, default=14)
    p.add_argument('--title-key', default='T.S1')
    p.add_argument('--fonts', default=str(ROOT / 'refine/fonts'),
                   help='fontsdir for libass (staged Inter/JetBrainsMono/InstrumentSans OFL TTFs)')
    p.add_argument('--hash', action='store_true', help='Re-hash every refined PNG against its receipt')
    p.add_argument('--spots', type=int, nargs='*',
                   default=[360, 730, 1887, 2100, 2220, 2520, 2700, 2831, 3150, 3788, 4320, 7000, 9548, 9861])
    p.add_argument('--sub-spots', type=int, nargs='*', default=[48, 795, 2660, 4100, 9645])
    opt = p.parse_args()
    opt.edl = opt.edl or str(ROOT / 'out/refine/edit' / f'{opt.cut}.csv')
    opt.out = opt.out or str(ROOT / 'out/refine/film' / opt.cut)
    opt.frames = sum(1 for _ in timeline(opt.edl))
    if opt.step == 'testsub':
        return testsub(opt)
    steps = ['plan', 'conform', 'encode', 'verify'] if opt.step == 'all' else [opt.step]
    for s in steps:
        globals()[s](opt)


if __name__ == '__main__':
    main()
