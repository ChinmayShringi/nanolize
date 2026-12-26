"""Render selected frames from an immutable packed Blender scene."""
import argparse
import json
import hashlib
import os
from pathlib import Path
import socket
import sys
import time

import bpy
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT/'kit')]

# Budget a longer path tracing window for volumes, raking-light foil and
# the grazing dust sheet. Keep each shot's native adaptive termination.
QUALITY_TIME = {
    'LC.Lift':3.00,'LC.S5':1.28,'LC.S1':2.25,'LC.S2':1.85,'LC.S3':1.52,
    'LB.S2':4.20,'LB.S3':1.4,'LB.S4':2.65,'LB.S5':1.6,'LB.S6':1.35,
    'J.S3':1.56,'J.S4':1.54,'J.Probe':1.2,'J.Bell':1.2,'J.S6':1.2,
}


def revise(key,scene):
    if key in ("I.West","I.Track","I.Cross"):
        import flyby
        flyby.apply(key,scene)
        return
    if key.startswith('F.'):
        import formation
        formation.apply(key,scene)
        return
    if key in ("G.S1","J.S2","J.S3","J.S4","J.Probe","J.Bell","J.S6"):
        import hardware
        hardware.apply(key,scene)
        if key=='G.S1':return
    if key in ('I.S3','I.S5','I.S6','I.DAC'):
        import radar
        radar.apply(scene,'I',True)
        import lunar, retime
        retime.descent(key,scene)
        lunar.lroc_relief(key)
        if key=='I.S6':
            import approach
            approach.continuation(scene)
            approach.stream(scene)
    elif key.startswith('L'):
        import ascent,adapter,azimuth
        ascent.apply(key,scene)
        adapter.fit(key,scene)
        azimuth.fix(scene,'pad')
    elif key.startswith('D.'):
        import saturn,adapter,hardware,azimuth
        if key in ('D.Cover','D.Port','D.Stage','D.Aft'):
            import boost
            boost.apply(key,scene)
            return
        role={'D.Arm':'D.S2','D.Parking':'D.S1','D.Ignition':'D.S1','D.Dawn':'D.S1'}.get(key,key)
        saturn.third_stage(role,scene)
        hardware.apply(role,scene)
        adapter.fit(role,scene)
        azimuth.fix(scene,'stack' if role=='D.S1' else 'transposition')
        if role=='D.S1':
            import tli
            import probe
            probe.inbound(scene,key)
            tli.apply(key,scene)
            return
        import rendezvous
        rendezvous.apply(key,scene)
        import probe
        probe.inbound(scene,key)
    elif key.startswith('J.'):
        import lunar
        lunar.touchdown(key,scene)
    else:
        import cabin
        cabin.apply(key,scene)


def quality(path):
    image = bpy.data.images.load(str(path), check_existing=False)
    try:
        w,h = image.size
        data = np.empty((h,w,4),'f')
        image.pixels.foreach_get(data.ravel())
    finally:
        bpy.data.images.remove(image)
    y = data[:,:,:3] @ np.array([.2126,.7152,.0722],'f')
    if not np.isfinite(y).all() or y.mean()<.001 or y.std()<.001:
        raise ValueError('Blank or non-finite render: '+str(path))
    return dict(size=[w,h],mean=float(y.mean()),std=float(y.std()),
                white=float((y>.985).mean()))


def run():
    p = argparse.ArgumentParser()
    p.add_argument('key')
    p.add_argument('blend',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('frames',type=lambda text:[int(x) for x in text.split(',')])
    p.add_argument('--percent',type=int,default=100,choices=[15,20,25,30,40,50,75,100])
    p.add_argument('--proof',type=int,default=0,help='Fixed samples for review only')
    p.add_argument('--cpu',action='store_true')
    p.add_argument('--original',action='store_true')
    args = sys.argv[sys.argv.index('--')+1:]
    # The D.S6 roll starts at -4. argparse accepts a single negative
    # integer but mistakes a comma-separated negative take for a flag.
    if len(args)>3 and args[3].startswith('-') and args[3][1:2].isdigit():
        args[3]=' '+args[3]
    opts = p.parse_args(args)
    if (opts.cpu or opts.original or opts.percent!=100) and not opts.proof:
        raise ValueError('Only GPU final renders at full resolution')
    opts.out.mkdir(parents=True,exist_ok=True)
    bpy.ops.wm.open_mainfile(filepath=str(opts.blend.resolve()),use_scripts=False)
    scene = bpy.context.scene
    if opts.cpu:
        import afteropen
        afteropen.after_open()
        scene.cycles.device = 'CPU'
        scene.cycles.denoising_use_gpu = False
    else:
        import cuda_setup
        devices = cuda_setup.enable_cuda(scene)
        if not devices:
            raise RuntimeError('CUDA required')
        print('CUDA', devices,flush=True)
    if not opts.original:
        revise(opts.key,scene)
    r,c = scene.render,scene.cycles
    r.use_border = r.use_crop_to_border = False
    r.resolution_percentage = opts.percent
    r.compositor_device = 'CPU'
    r.use_persistent_data = True
    r.image_settings.file_format = 'PNG'
    r.image_settings.color_depth = '8'
    r.image_settings.color_mode = 'RGB'
    r.image_settings.compression = 15
    r.use_file_extension = True
    c.use_auto_tile = False
    if opts.proof:
        c.samples,c.time_limit,c.use_adaptive_sampling = opts.proof,0,False
    elif not opts.original:
        c.time_limit *= QUALITY_TIME.get(opts.key,1.)
    camera = scene.camera
    print('SCENE',opts.key,opts.percent,c.samples,c.time_limit,flush=True)
    host = socket.gethostname()
    rejected = []
    for f in opts.frames:
        shot = opts.out/f'{f:04d}.png'
        tmp = opts.out/f'.{f:04d}-{host}-{os.getpid()}.png'
        scene.frame_set(f)
        if scene.camera != camera:
            raise RuntimeError('Unexpected cut in shot')
        r.filepath = str(tmp.resolve())
        then = time.monotonic()
        if 'FINISHED' not in bpy.ops.render.render(write_still=True):
            raise RuntimeError('Cycles failed')
        secs = time.monotonic()-then
        try:
            stats = quality(tmp)
        except ValueError as err:
            print('REJECTED',opts.key,f,err,flush=True)
            tmp.unlink(missing_ok=True)
            rejected.append((f,str(err)))
            continue
        assert stats['size']==[3840*opts.percent//100,2160*opts.percent//100]
        tmp.replace(shot)
        receipt = dict(key=opts.key,f=f,proof=opts.proof,render_s=secs,bytes=shot.stat().st_size,
                       sha256=hashlib.sha256(shot.read_bytes()).hexdigest(),**stats)
        pending = shot.with_suffix('.part')
        pending.write_text(json.dumps(receipt)+'\n')
        pending.replace(shot.with_suffix('.json'))
        print('DONE',receipt,flush=True)
    if 'gas' in sys.modules:
        sys.modules['gas'].drop_scratch()
    if rejected:
        raise ValueError(f'Rejected frames in {opts.key}: {rejected}')


if __name__=='__main__':
    run()
