"""Portable entry points for Apollo 11 (3m52 refined default, 7m documentary, and baseline)."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import inputs

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / 'tools'
REF = ROOT / 'reference'
SHOTS = json.loads((REF / 'shots.json').read_text())
EDIT = json.loads((REF / 'edit.json').read_text())
BATCHES = json.loads((REF / 'sessions.json').read_text())
CAP = json.loads((ROOT / 'captions/index.json').read_text())

sys.path.insert(0, str(ROOT / 'refine'))
from aliases import ALIASES  # noqa: E402

BASE_UNCHANGED = {
    'LA.S2', 'E.S1', 'E.S2', 'E.S3', 'E.S4',
    'H.S1', 'H.S2', 'H.S3', 'I.S4', 'J.S5', 'T.S1',
}
ALL = ['4k', '1080']
STEPS = [
    'check', 'volumes', 'inputs', 'fetch', 'fetch-radio', 'prepare', 'build', 'lock',
    'bake', 'verify', 'preview', 'render', 'repaint', 'post', 'sound', 'subs', 'film',
    'recut', 'verify-seq', 'verify-sound', 'verify-film', 'documentary', 'all',
]
CUT_CHOICES = ['3m52', '7m', 'documentary', 'baseline']
ALL_SHOTS = sorted(set(SHOTS) | set(ALIASES))

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('step', choices=STEPS, nargs='?', default='all')
p.add_argument('--cut', choices=CUT_CHOICES, default='3m52',
               help='Edition to build: 3m52 (refined default), 7m / documentary (85-cut archive cut), or baseline')
p.add_argument('--shot', choices=ALL_SHOTS, help='Limit a scene step to one shot')
p.add_argument('--out', type=Path, default=ROOT / 'out', help='Work directory')
p.add_argument('--plates', type=Path, nargs='*',
               help='Refined plate root(s) for 3m52 or 7m film assembly (default: <out>/refine/plates)')
p.add_argument('--from-dir', type=Path, help='Offline input folder with assets/ inside')
p.add_argument('--sequence', type=Path, help='Already captioned PNG sequence for recut or verify-seq')
audio_mode = p.add_mutually_exclusive_group()
audio_mode.add_argument('--no-music', action='store_true', help='Use the public effects and ambience mix (default)')
audio_mode.add_argument('--with-music', action='store_true',
                        help='Use a separately licensed local production score (baseline or 3m52 only)')
p.add_argument('--score', type=Path, help='Path to separately licensed score MP3 for 3m52 --with-music')
p.add_argument('--variant', choices=ALL + ['1080_no_music'], help='Encode a single baseline master')
p.add_argument('--force', action='store_true', help='Replace completed bakes/renders')
p.add_argument('--threads', type=int, default=12, help='Render threads (scene assembly uses the original 8)')
args = p.parse_args()

OUT = args.out.resolve()
STEP = args.step
CUT = '7m' if (args.cut == 'documentary' or STEP == 'documentary') else args.cut

if args.shot and STEP not in ('build', 'lock', 'bake', 'verify', 'preview', 'render', 'post', 'repaint'):
    p.error('Use --shot with a scene step')
if args.shot and CUT == 'baseline' and args.shot not in SHOTS:
    p.error(f'Shot {args.shot!r} is only defined in the refined cuts (3m52 / 7m), not baseline')
if args.sequence and STEP not in ('recut', 'verify-seq'):
    p.error('--sequence requires recut or verify-seq')
if args.with_music and CUT == '7m':
    p.error('The 7m documentary uses archival NASA radio and effects only (no music track).')
if args.score and not args.with_music:
    p.error('--score requires --with-music')
if args.with_music and args.variant == '1080_no_music':
    p.error('1080_no_music cannot include a score')
if args.with_music and STEP in ('sound', 'all'):
    score_file = (args.score or (ROOT / 'sound/music/score.mp3')).resolve()
    if not score_file.is_file():
        p.error(f'Score file not found ({score_file}). Omit --with-music for the public soundtrack.')
if args.from_dir and STEP != 'fetch':
    p.error('--from-dir requires fetch')

keys = [args.shot] if args.shot else list(SHOTS)
variants = [args.variant] if args.variant else ALL
if not args.with_music:
    variants = [name if name.endswith('_no_music') else name + '_no_music' for name in variants]
os.environ['C2V_ASSETS'] = str(ROOT / 'assets')


def exe():
    path = shutil.which(os.getenv('BLENDER', 'blender'))
    if not path:
        raise SystemExit('Set BLENDER to the Blender 4.5 executable.')
    return Path(path).resolve()


def python(tool, *params):
    py = os.getenv('C2V_PYTHON') or exe().parent / '4.5/python/bin/python3.11'
    subprocess.run([str(py), '-B', str(TOOLS / (tool + '.py')), *map(str, params)], check=True)


def host_python(script, *params):
    py = os.getenv('C2V_PYTHON') or sys.executable
    subprocess.run([str(py), '-B', str(script), *map(str, params)], cwd=ROOT, check=True)


def blender(tool, *params, scene=None, render=False):
    env = os.environ.copy()
    env['C2V_SETUP_ONLY'] = '0' if render else '1'
    cmd = [str(exe()), '-b', '--factory-startup', '--disable-autoexec']
    if scene:
        cmd.append(str(scene))
    # The two manual jobs originally ran with eight threads.
    manual = render and params[1] + '.' + params[3] in ('J.S4', 'T.S1')
    cmd += ['-t', str(args.threads if render and not manual else 8), '--python-exit-code', '1',
            '-P', str(TOOLS / (tool + '.py')), '--']
    subprocess.run(cmd + [str(x) for x in params], check=True, env=env)


def check():
    sums = (ROOT / 'SHA256SUMS').read_text().splitlines()
    for line in sums:
        h, f = line.split('  ', 1)
        if inputs.digest(ROOT / f) != h:
            raise SystemExit('Source checksum mismatch for ' + f)
    print(len(sums), 'tracked files verified against SHA256SUMS')
    subprocess.run([sys.executable, '-B', str(TOOLS / 'validate.py')], check=True)


def prepare():
    inputs.verify()
    python('motion')


def build(k):
    a, s = k.split('.')
    d = OUT / 'build' / k
    d.mkdir(parents=True, exist_ok=True)
    blender('build', a, s, d / 'base.blend')


def lock(k):
    a, s = k.split('.')
    d = OUT / 'build' / k
    blender('lock', a, s, d / 'locked.blend', scene=d / 'base.blend')
    if SHOTS[k]['look']:
        blender('lookpass', a, s, d / 'graded.blend', scene=d / 'locked.blend')


def saved(k):
    return OUT / 'build' / k / ('graded.blend' if SHOTS[k]['look'] else 'locked.blend')


def verify(k):
    path = saved(k)
    report = path.parent / 'rebuilt.json'
    blender('inspect_blend', report, scene=path)
    code = subprocess.run([sys.executable, '-B', str(TOOLS / 'compare_blend.py'),
                           str(REF / 'blends' / (k + '.json')), str(report)]).returncode
    return code == 0


def render(k, preview=False):
    a, s = k.split('.')
    batches = [b['frames'] for b in BATCHES if b['shot'] == k]
    if preview:
        batches = [[140 if k == 'T.S1' else (SHOTS[k]['frames'] + 1) // 2]]
    dest = OUT / ('preview' if preview else 'frames') / a
    for batch in batches:
        def complete(f):
            stem = dest / str(int(s[1:]) * 1000 + f)
            return stem.with_suffix('.png').is_file() and stem.with_suffix('.json').is_file()
        if not args.force and all(complete(f) for f in batch):
            continue
        blender('render', '--scene', a, '--shot', s, '--blend', saved(k),
                '--out', dest, '--frames=' + ','.join(map(str, batch)), '--force', render=True)


def post(k):
    if k in CAP:
        python('captions', 'print', OUT, k, *CAP[k].keys())


def sound(with_music=None):
    wm = args.with_music if with_music is None else with_music
    python('audio', OUT / 'audio', *(['--with-music'] if wm else []))


def verify_sound():
    reference = json.loads((REF / 'masters.json').read_text())
    tracks = json.loads((REF / 'sound.json').read_text())
    expected = {'stems/' + k + '/ambience.wav': row for k, row in tracks.items()}
    files = ['launch-ambience.wav', 'original-ambience.wav', 'revision-ambience.wav', 'ambience.wav']
    if args.with_music:
        files += ['original-mix.wav', 'music_edit.f32le', 'mix.wav']
    for f in files:
        expected[f] = reference[f]
    for f, row in expected.items():
        if inputs.digest(OUT / 'audio' / f) != row['sha256']:
            raise SystemExit(f'Audio differs at {f}')
    print(len(expected), 'audio hashes match')


def plate_roots():
    if args.plates:
        return [str(x.resolve()) for x in args.plates]
    return [str(OUT / 'refine/plates')]


def run_render_local(cut_name, bake_only=False, preview=False):
    cmd = [
        '--cut', cut_name,
        '--base', str(OUT),
        '--out', str(OUT / 'refine'),
        '--blender', str(exe()),
        '--threads', str(args.threads),
    ]
    if args.shot:
        cmd += ['--shot', args.shot]
    if bake_only:
        cmd.append('--bake-only')
    if preview:
        cmd.append('--preview')
    if args.force:
        cmd.append('--force')
    host_python(ROOT / 'refine/render_local.py', *cmd)


def fetch_radio():
    host_python(ROOT / 'refine/radio.py', '--fetch', '--out', OUT / 'refine/radio')


def export_doc_edl_and_subs():
    edit_dir = OUT / 'refine/edit'
    sub_dir = OUT / 'refine/subtitles'
    edit_dir.mkdir(parents=True, exist_ok=True)
    sub_dir.mkdir(parents=True, exist_ok=True)
    code = (
        'import sys; from pathlib import Path; '
        f'sys.path.insert(0, {str(ROOT / "refine")!r}); '
        'import edit, subs; '
        f'ed = Path({str(edit_dir)!r}); sd = Path({str(sub_dir)!r}); '
        'edit.baseline().save(ed / "original.csv"); '
        'all_cuts = edit.cuts(); '
        '[f.save(ed / f"{n}.csv") for n, f in all_cuts.items()]; '
        '[subs.export(n, f, sd) for n, f in all_cuts.items()]'
    )
    py = os.getenv('C2V_PYTHON') or sys.executable
    subprocess.run([str(py), '-B', '-c', code], cwd=ROOT, check=True)


def sound_3m52():
    sound(with_music=False)
    cmd = [
        '--ambience', OUT / 'audio/ambience.wav',
        '--lb-stem', OUT / 'audio/stems/LB/ambience.wav',
        '--out', OUT / 'refine/3m52',
    ]
    if args.with_music:
        cmd.append('--with-music')
        if args.score:
            cmd += ['--score', args.score.resolve()]
    host_python(ROOT / 'cuts/3m52/build_audio.py', *cmd)


def film_3m52():
    out_dir = OUT / 'refine/3m52'
    edl = out_dir / 'orig352.csv'
    layers = out_dir / 'layers'
    host_python(ROOT / 'cuts/3m52/generate_edl.py', '--out', edl)
    host_python(ROOT / 'cuts/3m52/prepare_layers.py', '--captions', ROOT / 'captions', '--out', layers)
    cmd = [
        'all',
        '--edl', edl,
        '--base', OUT,
        '--plates', *plate_roots(),
        '--cap-index', ROOT / 'captions/index.json',
        '--layers', layers,
        '--out', out_dir,
    ]
    if args.with_music:
        cmd.append('--with-music')
    host_python(ROOT / 'cuts/3m52/build_film.py', *cmd)


def sound_7m():
    sound(with_music=False)
    fetch_radio()
    host_python(
        ROOT / 'refine/mix.py',
        OUT / 'refine/radio',
        '--stem', OUT / 'audio/ambience.wav',
        '--stems', OUT / 'audio/stems',
        '--out', OUT / 'refine/audio',
        '--cache', OUT / 'refine/cache/radio',
        '--only', 'apollo11',
    )


def film_7m():
    export_doc_edl_and_subs()
    host_python(
        ROOT / 'cuts/7m/build_film.py',
        'all',
        '--cut', 'apollo11',
        '--edl', OUT / 'refine/edit/apollo11.csv',
        '--audio', OUT / 'refine/audio',
        '--subs', OUT / 'refine/subtitles',
        '--fonts', ROOT / 'refine/fonts',
        '--base', OUT,
        '--plates', *plate_roots(),
        '--out', OUT / 'refine/film/apollo11',
    )


def run_refined(cut_name, step):
    base_keys = [ALIASES.get(args.shot, args.shot)] if args.shot else list(SHOTS)
    unchanged_keys = [k for k in (base_keys if args.shot else sorted(BASE_UNCHANGED)) if k in BASE_UNCHANGED]

    if step == 'bake':
        run_render_local(cut_name, bake_only=True)
        return
    if step == 'sound':
        (sound_3m52 if cut_name == '3m52' else sound_7m)()
        return
    if step == 'subs':
        if cut_name != '7m':
            raise SystemExit('Step "subs" applies to --cut 7m (documentary).')
        export_doc_edl_and_subs()
        return
    if step == 'film':
        (film_3m52 if cut_name == '3m52' else film_7m)()
        return
    if step in ('build', 'lock', 'verify', 'post'):
        if step == 'build':
            prepare()
        differences = []
        for k in base_keys:
            print(step, k, flush=True)
            if step == 'build':
                build(k)
            elif step == 'lock':
                lock(k)
            elif step == 'verify' and not verify(k):
                differences.append(k)
            elif step == 'post':
                post(k)
        if differences:
            raise SystemExit('Scene descriptions differ for ' + ', '.join(differences) + '. See VERIFIED.md.')
        return
    if step in ('render', 'preview'):
        if step == 'preview':
            prepare()
            for k in base_keys:
                build(k)
                lock(k)
        for k in unchanged_keys:
            if not args.shot or args.shot == k:
                render(k, preview=(step == 'preview'))
        if not args.shot or args.shot not in BASE_UNCHANGED:
            run_render_local(cut_name, preview=(step == 'preview'))
        return

    # Full end-to-end build ('all' or 'documentary')
    prepare()
    for k in base_keys:
        print('build+lock', k, flush=True)
        build(k)
        lock(k)
    for k in unchanged_keys:
        print('render-base', k, flush=True)
        render(k, preview=False)
    run_render_local(cut_name, preview=False)
    if cut_name == '3m52':
        sound_3m52()
        film_3m52()
    else:
        sound_7m()
        film_7m()


def main():
    if STEP == 'check':
        check()
    elif STEP == 'volumes':
        folder = Path(os.environ.get('C2V_SIMSTORE', ROOT / 'simstore')).resolve()
        expected = json.loads((REF / 'volume-files.json').read_text())
        for name, sha in expected.items():
            src = folder / Path(name).relative_to('simstore')
            if not src.is_file() or inputs.digest(src) != sha:
                raise SystemExit(f'Missing or changed simulation file {name}')
        print(len(expected), 'optional volume files verified')
    elif STEP == 'inputs':
        inputs.verify()
    elif STEP == 'fetch':
        inputs.fetch(args.from_dir)
    elif STEP == 'fetch-radio':
        fetch_radio()
    elif STEP == 'prepare':
        prepare()
    elif STEP == 'verify-sound':
        verify_sound()
    elif STEP == 'verify-film':
        masters = json.loads((REF / 'masters.json').read_text())
        for name in variants:
            file = OUT / 'film' / ('film_' + name + '.mp4')
            if name == '4k_no_music':
                inputs.verify_public_4k(file)
                print(file.name, 'video and audio streams match')
            else:
                if inputs.digest(file) != masters[file.name]['sha256']:
                    raise SystemExit(f'Encoded file differs from the original master: {file.name}')
                print(file.name, 'exact match')
    elif STEP == 'verify-seq':
        seq = args.sequence or OUT / 'sequence'
        for i, h in enumerate(json.loads((REF / 'sequence.json').read_text()), 1):
            if inputs.digest(seq / f'{i:06d}.png') != h:
                raise SystemExit(f'Original picture differs at frame {i}')
        print(i, 'original picture hashes match')
    elif STEP == 'recut':
        if not args.sequence:
            p.error('Supply --sequence with the original printed pictures')
        python('assemble', OUT, args.sequence.resolve(), *variants)
    elif STEP == 'repaint':
        for k in keys:
            if k in CAP:
                python('captions', 'repaint', OUT / 'repaint', k)
    elif CUT in ('3m52', '7m'):
        run_refined(CUT, 'all' if STEP == 'documentary' else STEP)
    elif STEP == 'sound':
        sound()
    elif STEP == 'film':
        python('assemble', OUT, '-', *variants)
    else:
        if STEP in ('build', 'preview', 'all'):
            prepare()
        differences = []
        for k in keys:
            print(STEP, k, flush=True)
            if STEP in ('build', 'preview', 'all'):
                build(k)
            if STEP in ('lock', 'preview', 'all'):
                lock(k)
            if STEP == 'verify' and not verify(k):
                differences.append(k)
            if STEP in ('render', 'preview', 'all'):
                render(k, STEP == 'preview')
            if STEP in ('post', 'all'):
                post(k)
        if differences:
            raise SystemExit('Scene descriptions differ for ' + ', '.join(differences) + '. See VERIFIED.md.')
        if STEP == 'all':
            sound()
            python('assemble', OUT, '-', *variants)


if __name__ == '__main__':
    main()
