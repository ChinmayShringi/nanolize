"""Portable local baker and Cycles renderer for the refined Apollo 11 shots.

Re-bakes only the modified scene groups needed by the chosen cut (3m52 or 7m)
into an isolated <out>/bake/ directory—leaving the immutable baseline scenes
untouched—and renders the required frames into <out>/plates/<shot>/<ffff>.png
via refine/shot.py with receipt-verified resumability.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / 'cuts/3m52'))

from aliases import ALIASES  # noqa: E402
import edit  # noqa: E402
import generate_edl as edl_3m52  # noqa: E402

SHOTS = json.loads((ROOT / 'reference/shots.json').read_text())

# Map every refined shot key that uses a re-baked blend (rather than the base
# out/build/<src>/ blend directly) to its portable bake group under <out>/bake/.
BAKE_GROUP = {
    **dict.fromkeys(('J.S2', 'J.S3', 'J.S4', 'J.S6', 'J.Probe', 'J.Bell'), 'heels'),
    **dict.fromkeys(('F.S1', 'F.Clear', 'F.S2', 'F.S3', 'F.S4', 'F.Window',
                     'F.Inverted', 'F.Goodbye', 'F.Depart'), 'coupling'),
    **dict.fromkeys(('D.Cover', 'D.Port', 'D.Stage', 'D.Aft'), 'upper'),
    **dict.fromkeys(('D.Parking', 'D.Ignition', 'D.Dawn', 'D.S1', 'D.Arm', 'D.S2',
                     'D.Turn', 'D.S3', 'D.S4', 'D.S5', 'D.Extract', 'D.S6'), 'stow'),
    **dict.fromkeys(('I.West', 'I.Cross', 'I.Track'), 'exterior'),
    **dict.fromkeys(('LB.S6', 'LC.S2', 'LC.S3'), 'pickup'),
    **dict.fromkeys(('LB.S3', 'LB.S4'), 'ignition'),
    'G.S1': 'legs',
    'LC.S1': 'veil',
    'LC.Lift': 'lift',
}

# Dependency order among bake groups.
BAKE_DEPS = {
    'stow': [],
    'upper': ['stow'],
    'legs': [],
    'coupling': ['legs', 'stow'],
    'exterior': ['coupling'],
    'heels': [],
    'pickup': [],
    'veil': ['pickup'],
    'lift': [],
    'ignition': [],
}


def find_blender(override=None):
    cand = override or os.getenv('BLENDER') or shutil.which('blender')
    if not cand:
        raise SystemExit('Set BLENDER or pass --blender to the Blender 4.5 executable.')
    return Path(cand).resolve()


def blender_python(blender_exe):
    env_py = os.getenv('C2V_PYTHON')
    if env_py:
        return Path(env_py).resolve()
    bundled = blender_exe.parent / '4.5/python/bin/python3.11'
    return bundled if bundled.is_file() else Path(sys.executable)


def blend_filename(src_key):
    return 'graded.blend' if SHOTS[src_key]['look'] else 'locked.blend'


def base_blend(base_dir, src_key):
    return base_dir / 'build' / src_key / blend_filename(src_key)


def baked_blend(bake_root, group, src_key):
    return bake_root / group / 'build' / src_key / blend_filename(src_key)


def resolve_blend(key, base_dir, bake_root):
    src = ALIASES.get(key, key)
    group = BAKE_GROUP.get(key)
    if group:
        return baked_blend(bake_root, group, src)
    return base_blend(base_dir, src)


def cut_frames(cut_name):
    if cut_name == '3m52':
        return edl_3m52.required_frames()
    if cut_name == '7m':
        film = edit.cuts()['apollo11']
        todo = {}
        for c in film:
            if c.changed:
                todo.setdefault(c.key, set()).update(c.take or range(c.a, c.b + 1))
        return {k: sorted(v) for k, v in todo.items()}
    raise ValueError(f'Unknown cut: {cut_name}')


def expand_groups(groups):
    order = []
    seen = set()

    def visit(g):
        if g in seen:
            return
        for dep in BAKE_DEPS[g]:
            visit(dep)
        seen.add(g)
        order.append(g)

    for g in sorted(groups):
        visit(g)
    return order


def _has_scene_receipt(build_dir, src_key):
    d = build_dir / src_key
    return (d / 'scene.json').is_file() and (d / blend_filename(src_key)).is_file()


def _run_blender(blender_exe, script, extra_args, threads=8, env_extra=None):
    env = dict(os.environ, C2V_ASSETS=str(ROOT / 'assets'), PYTHONDONTWRITEBYTECODE='1')
    if env_extra:
        env.update(env_extra)
    cmd = [
        str(blender_exe), '-b', '--factory-startup', '--disable-autoexec',
        '-t', str(threads), '--python-exit-code', '1',
        '-P', str(script), '--', *map(str, extra_args),
    ]
    subprocess.run(cmd, cwd=ROOT, env=env, check=True)


def _stage_links(stage_dir, mapping):
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    stage_dir.mkdir(parents=True)
    for name, target in mapping.items():
        if not target.is_dir():
            raise SystemExit(f'Missing prerequisite build directory for staging: {target}')
        (stage_dir / name).symlink_to(target.resolve())


def ensure_bake_group(group, base_dir, bake_root, blender_exe, threads, force=False):
    py = blender_python(blender_exe)

    if group == 'stow':
        keys = ['D.S1', 'D.S2', 'D.S3', 'D.S4', 'D.S5', 'D.S6']
        work = bake_root / 'stow'
        if not force and all(_has_scene_receipt(work / 'build', k) for k in keys):
            return
        subprocess.run([str(py), '-B', str(HERE / 'rebuild.py'), '--blender', str(blender_exe),
                        '--work', str(work), '--threads', str(threads), *keys], cwd=ROOT, check=True)

    elif group == 'upper':
        work = bake_root / 'upper'
        if not force and _has_scene_receipt(work / 'build', 'D.S1'):
            return
        stage = work / 'stage'
        _stage_links(stage, {'D.S1': bake_root / 'stow/build/D.S1', 'LE.S3': base_dir / 'build/LE.S3'})
        _run_blender(blender_exe, HERE / 'link_stages.py', [stage, work / 'build'], threads=threads)

    elif group == 'legs':
        keys = ['F.S1', 'F.S2', 'F.S3', 'F.S4', 'G.S1']
        work = bake_root / 'legs'
        if not force and all(_has_scene_receipt(work / 'build', k) for k in keys):
            return
        subprocess.run([str(py), '-B', str(HERE / 'rebuild.py'), '--blender', str(blender_exe),
                        '--work', str(work), '--threads', str(threads), *keys], cwd=ROOT, check=True)

    elif group == 'coupling':
        keys = ['F.S1', 'F.S2', 'F.S3', 'F.S4']
        work = bake_root / 'coupling'
        if not force and all(_has_scene_receipt(work / 'build', k) for k in keys):
            return
        stage = work / 'stage'
        links = {k: bake_root / 'legs/build' / k for k in keys}
        links['D.S5'] = bake_root / 'stow/build/D.S5'
        _stage_links(stage, links)
        _run_blender(blender_exe, HERE / 'link_probe.py', [stage, work / 'build', *keys], threads=threads)

    elif group == 'exterior':
        work = bake_root / 'exterior'
        if not force and _has_scene_receipt(work / 'build', 'I.S6'):
            return
        stage = work / 'stage'
        _stage_links(stage, {'I.S6': base_dir / 'build/I.S6', 'F.S3': bake_root / 'coupling/build/F.S3'})
        _run_blender(blender_exe, HERE / 'exterior.py', [stage, work / 'build'], threads=threads)

    elif group == 'heels':
        keys = ['J.S2', 'J.S3', 'J.S4', 'J.S6']
        work = bake_root / 'heels'
        if not force and all(_has_scene_receipt(work / 'build', k) for k in keys):
            return
        subprocess.run([str(py), '-B', str(HERE / 'rebuild.py'), '--blender', str(blender_exe),
                        '--work', str(work), '--threads', str(threads), *keys], cwd=ROOT, check=True)

    elif group == 'pickup':
        keys = ['LB.S6', 'LC.S1', 'LC.S2', 'LC.S3']
        work = bake_root / 'pickup'
        if not force and all(_has_scene_receipt(work / 'build', k) for k in keys):
            return
        subprocess.run([str(py), '-B', str(HERE / 'rebuild.py'), '--blender', str(blender_exe),
                        '--work', str(work), '--threads', str(threads), *keys], cwd=ROOT, check=True)

    elif group == 'veil':
        work = bake_root / 'veil'
        if not force and _has_scene_receipt(work / 'build', 'LC.S1'):
            return
        reflux_dir = bake_root / 'reflux'
        if force or not (reflux_dir / 'fragments.csv').is_file():
            subprocess.run([str(py), '-B', str(HERE / 'reflux.py'), str(reflux_dir),
                            '--threads', str(threads)], cwd=ROOT, check=True)
        src_blend = bake_root / 'pickup/build/LC.S1/graded.blend'
        _run_blender(blender_exe, HERE / 'veil.py', [reflux_dir, src_blend, work], threads=threads)

    elif group == 'lift':
        work = bake_root / 'lift'
        if not force and _has_scene_receipt(work / 'build', 'LC.S4'):
            return
        subprocess.run([str(py), '-B', str(HERE / 'rebuild.py'), '--blender', str(blender_exe),
                        '--work', str(work), '--threads', str(threads), 'LC.S4'], cwd=ROOT, check=True)

    elif group == 'ignition':
        work = bake_root / 'ignition'
        if not force and all(_has_scene_receipt(work / 'build', k) for k in ('LB.S3', 'LB.S4')):
            return
        sim_dir = bake_root / 'flash_sim'
        if force or not _has_scene_receipt(sim_dir / 'build', 'LB.S3'):
            _run_blender(blender_exe, HERE / 'flash_chain.py',
                         [base_blend(base_dir, 'LB.S3'), sim_dir, '--shot', 'S3'],
                         threads=threads, env_extra={'C2V_SETUP_ONLY': '1'})
        _run_blender(blender_exe, HERE / 'continue_flash.py',
                     [sim_dir / 'build/LB.S3', base_blend(base_dir, 'LB.S4'), work],
                     threads=threads)
    else:
        raise ValueError(f'Unknown bake group: {group}')


def frame_done(plate_dir, f, want_size, want_proof):
    png = plate_dir / f'{f:04d}.png'
    rcpt = plate_dir / f'{f:04d}.json'
    if not (png.is_file() and rcpt.is_file()):
        return False
    try:
        meta = json.loads(rcpt.read_text())
    except (OSError, ValueError):
        return False
    return (meta.get('f') == f and meta.get('size') == want_size and
            meta.get('proof', 0) == want_proof and meta.get('bytes') == png.stat().st_size)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--cut', choices=['3m52', '7m'], default='3m52',
                   help='Target edition determining which refined shots and frames to render (default: 3m52)')
    p.add_argument('--shot', help='Limit baking and rendering to a single refined shot key (e.g., LC.Lift)')
    p.add_argument('--base', type=Path, default=ROOT / 'out',
                   help='Baseline output directory containing build/<shot>/{graded,locked}.blend')
    p.add_argument('--out', type=Path, default=ROOT / 'out/refine',
                   help='Refined work directory (writes bake/ and plates/<shot>/)')
    p.add_argument('--blender', type=Path, help='Path to Blender 4.5 executable (defaults to BLENDER or PATH)')
    p.add_argument('--threads', type=int, default=8, help='CPU threads for baking and Blender setup/CPU render')
    p.add_argument('--batch', type=int, default=24, help='Frames per Blender invocation')
    p.add_argument('--preview', action='store_true',
                   help='Render only the midpoint frame of each shot (defaults to --percent 50 --proof 32)')
    p.add_argument('--percent', type=int, choices=[15, 20, 25, 30, 40, 50, 75, 100], default=None,
                   help='Resolution percentage (default: 50 with --preview, 100 otherwise)')
    p.add_argument('--proof', type=int, default=None,
                   help='Fixed Cycles samples for preview/CPU rendering (0 = production adaptive GPU)')
    p.add_argument('--cpu', action='store_true',
                   help='Render on CPU Cycles (requires --proof > 0, e.g. --preview --cpu)')
    p.add_argument('--skip-bake', action='store_true', help='Skip scene re-baking; assume <out>/bake/ exists')
    p.add_argument('--bake-only', action='store_true', help='Run only the required scene re-bakes, then exit')
    p.add_argument('--force', action='store_true', help='Re-bake and re-render even when receipts exist')
    p.add_argument('--dry-run', action='store_true', help='Print required bake groups and frame counts without running')
    opt = p.parse_args()

    percent = opt.percent if opt.percent is not None else (50 if opt.preview else 100)
    proof = opt.proof if opt.proof is not None else (32 if opt.preview else 0)
    if (opt.cpu or percent != 100) and proof == 0:
        p.error('refine/shot.py reserves --proof 0 for full-resolution GPU renders; pass --proof N (or --preview).')

    base_dir = opt.base.resolve()
    out_dir = opt.out.resolve()
    bake_root = out_dir / 'bake'
    plates_root = out_dir / ('preview' if opt.preview else 'plates')

    todo = cut_frames(opt.cut)
    if opt.shot:
        if opt.shot not in todo:
            p.error(f'Shot {opt.shot!r} is not a refined shot in cut {opt.cut!r}. Choices: {", ".join(sorted(todo))}')
        todo = {opt.shot: todo[opt.shot]}

    if opt.preview:
        todo = {k: [frames[len(frames) // 2]] for k, frames in todo.items()}

    needed_groups = expand_groups({BAKE_GROUP[k] for k in todo if k in BAKE_GROUP})
    want_size = [3840 * percent // 100, 2160 * percent // 100]

    pending = {}
    for k, frames in todo.items():
        if opt.force:
            missing = list(frames)
        else:
            missing = [f for f in frames if not frame_done(plates_root / k, f, want_size, proof)]
        if missing:
            pending[k] = missing

    total_frames = sum(len(v) for v in todo.values())
    missing_frames = sum(len(v) for v in pending.values())
    print(f'cut={opt.cut} shots={len(todo)} frames={total_frames} pending={missing_frames} '
          f'bake_groups={needed_groups} size={want_size} proof={proof}', flush=True)

    if opt.dry_run:
        return

    blender_exe = find_blender(opt.blender)
    if not opt.skip_bake:
        for group in needed_groups:
            print(f'BAKE {group}', flush=True)
            ensure_bake_group(group, base_dir, bake_root, blender_exe, opt.threads, force=opt.force)

    if opt.bake_only:
        return

    for k in sorted(pending):
        blend = resolve_blend(k, base_dir, bake_root)
        if not blend.is_file():
            raise SystemExit(f'Missing blend for {k}: {blend}')
        plate_dir = plates_root / k
        frames = pending[k]
        for i in range(0, len(frames), opt.batch):
            chunk = frames[i:i + opt.batch]
            flist = ','.join(map(str, chunk))
            extra = [k, blend, plate_dir, flist, '--percent', str(percent)]
            if proof:
                extra += ['--proof', str(proof)]
            if opt.cpu:
                extra.append('--cpu')
            print(f'RENDER {k} [{chunk[0]}..{chunk[-1]}] ({len(chunk)}f)', flush=True)
            _run_blender(blender_exe, HERE / 'shot.py', extra, threads=opt.threads,
                         env_extra={'C2V_SETUP_ONLY': '0'})


if __name__ == '__main__':
    main()
