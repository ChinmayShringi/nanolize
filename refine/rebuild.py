"""Re-bake shots affected by changed vehicle paths in an isolated build tree.

The reference scene package and its verification manifest stay immutable.
Uses the original per-shot builders, set dressing, camera and lock passes.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import landing

ROOT = Path(__file__).resolve().parent.parent


def patch(file, old, new, count=1):
    original = file.read_text()
    assert original.count(old)==count, (file, old, original.count(old))
    file.write_text(original.replace(old,new))


def apply_landing(src):
    shared = src/'kit/shared.py'
    j = src/'scenes/J'
    kit=shared.parent
    (kit/'data').mkdir(exist_ok=True)
    for name in ('landing.py','attitude.py','data/touch.npz'):
        shutil.copyfile(ROOT/'refine'/name,kit/name)
    # Use the same posed feet for soil masks, camera, dust and hardware.
    patch(shared,'REST_ROT=tuple(radians(a) for a in (-4.4,.5,-76.7))',
          'import landing\nREST_ROT=landing.ROTEND')
    patch(shared,'REST_POS=(0.,0.,-.030)','REST_POS=landing.XYZEND')
    raw=shared.read_text()
    old=raw[raw.index('# XYZ rotations below are degrees.'):raw.index('def key_touchdown(')]
    patch(shared,old,'J_SETTLE=landing.POSES[251:]\nJ_PROBES=landing.PROBES\n\n')
    anchor='    # Preserve the graded grid as quads for subsequent dressing.'
    patch(shared,anchor,'    if contact_frame is not None:landing.surface(xs,ys,z)\n'+anchor)
    patch(shared,"('Aft',9),('Right',0)","('Aft',11),('Right',0)")
    patch(shared,'pos=lm@Vector((LM_PAD_R*sin(i*pi/2),-LM_PAD_R*cos(i*pi/2),0))',
          'pos=Vector(landing.END[leg])')
    base=j/'base.py'
    patch(base,'RIGHT_LOAD=(-1.197,4.391,.064)',"import landing\nRIGHT_LOAD=landing.START['Right']")
    patch(base,'FRONT_LOAD=(-4.149,-.866,.341)',"FRONT_LOAD=landing.START['Front']")
    raw=base.read_text()
    patch(base,raw[raw.index('PAD_CENTRES='):raw.index('DUST_PASS=')],'PAD_CENTRES=landing.END\n')
    raw=base.read_text()
    patch(base,raw[raw.index('# Positions and tangents'):raw.index('def lm_matrix')],
          'INSERT_ORIGIN=J_SETTLE[0][1]\npose=landing.pose\n\n')
    patch(base,'end=Vector(JOINT)+Vector(PROBE_HINGE)','end=Vector(landing.bearing(side,j))+Vector(PROBE_HINGE)')
    patch(base,'    lib.key_touchdown(lm,317,cabin=cab)\n    _linear(lm)','')
    patch(base,'    ground.parent=stage',
          '''    lib.key_touchdown(lm,317,cabin=cab)
    _linear(lm)
    global DUST_FINAL
    DUST_FINAL=landing.EMISSION[-1]
    ground.parent=stage''')
    patch(base,'for f,pos,d in DUST_PASS:','for f,pos,d in landing.dust(DUST_PASS):')
    # The new approach moves the exclusion footprint. Retry at a
    # different source slab if one candidate deposit is now in view.
    patch(j/'region_range.py','        for _ in range(60):',
          """        for trial in range(1200):
            if trial and trial%60==0:
                cx,cy,length,yaw=SLABS[rng.randrange(N_SLABS)]
                w=(.10+.24*rng.random()**2.8)*length""")
    f=j/'region_press.py' 
    patch(f,"CONTACT = {'Right': B.PADS, 'Front':B.FRONT, 'Left':329, 'Aft':326}",
          "CONTACT={side:B.landing.CONTACT[side] for side in ('Right','Front','Left','Aft')}")
    patch(f,"SENSOR = {'Right':B.BLUE, 'Aft':253, 'Left':255}","SENSOR=B.landing.SENSORS")
    raw=f.read_text()
    patch(f,raw[raw.index('def sole('):raw.index('def stroke(')],'sole=B.landing.sole\n\n')
    patch(f,'hinge=Vector(p)+Euler(r).to_matrix()@Vector((-B.LM_PAD_R+B.PROBE_HINGE[1],0.,B.JOINT[2]+B.PROBE_HINGE[2]))',
          "hinge=Vector(B.landing.hinge('Right',j))")
    # Use the actual curved track where the south probe passes
    # inside the nozzle radius. Parameterize by ground arc-length from
    # the probe's inner turnaround (~1.05 m furrow, continuous like AS11-40-5921)
    # with uneven crumbled banks and organic width variation (no 3-pit bunching
    # and no ruler-straight slot).
    patch(f,'d,t=line(x,y,(.22,-.50),path[18,:2])',
          '''k0=int(np.argmin(np.hypot(path[:,0],path[:,1])))
        seg=path[k0:min(len(path),k0+43),:2]
        arc=np.r_[0.,np.cumsum(np.hypot(np.diff(seg[:,0]),np.diff(seg[:,1])))]
        tot=max(float(arc[-1]),.5)
        d=np.full_like(x,10.)
        t=np.zeros_like(x)
        side_s=np.ones_like(x)
        for q,(pa,pb) in enumerate(zip(seg[:-1],seg[1:])):
            dq,tq=line(x,y,pa,pb)
            hit=dq<d
            d[hit]=dq[hit]
            t[hit]=(arc[q]+tq[hit]*(arc[q+1]-arc[q]))/tot
            side_s[hit]=np.sign((x[hit]-pa[0])*(pb[1]-pa[1])-(y[hit]-pa[1])*(pb[0]-pa[0]))
        # Irregular soil-clod wall wobble & asymmetric bank crumble (AS11-40-5921)
        d=np.maximum(0.,d+.0085*course*side_s+.0055*jitter+.0045*bearing)''')
    patch(f,'w=.024+.013*t+.0055*jitter+.0041*bearing',
          'w=.027+.016*t+.010*course+.007*jitter+.005*bearing')
    patch(f,'tear*=1.-.90*bell((t-a+.023*course)/.058)',
          'tear*=1.-.46*bell((t-a+.035*course+.018*bearing)/.072)')
    patch(f,'rise=(.0087+.004*course)*bell((d-w*1.35)/.022)',
          'rise=(.0095+.0065*course+.0035*jitter)*(.85+.35*side_s)*bell((d-w*1.32-.008*bearing)/.026)')
    patch(f,'[(255,0.),(265,.5),(276,1.)]','[(i0,0.),(i0+18,.5),(i0+42,1.)]')
    f=j/'region_gear.py'
    patch(f,"SENSOR_TOUCH={'Left':255,'Aft':253}",'SENSOR_TOUCH=B.landing.SENSORS')
    patch(f,"self.keys=[(PAD_CONTACT[side]+dt,-.001*mm) for dt,mm in TAKEUP[side]]",
          '''self.keys=[(j,0.) for j in range(PAD_CONTACT[side],361)]
        self.orientation={}
        neutral=self.l.rotation_euler.to_quaternion()
        self.l.rotation_mode='QUATERNION'
        for j,dz in self.keys:
            end=V(B.landing.bearing(side,j))
            q=(BALL-HEAD).rotation_difference(end-HEAD)@neutral
            self.orientation[j]=Matrix.Translation(HEAD)@q.to_matrix().to_4x4()
            self.l.rotation_quaternion=q
            self.l.keyframe_insert('rotation_quaternion',frame=j)
            self.pad.location=end
            self.pad.keyframe_insert('location',frame=j)
        finish_keys(self.l,self.pad)''')
    patch(f,'P=g.l.matrix_local@V((s*PIN_X,0,YOKE_Z+dz))',
          'P=g.orientation[j]@V((s*PIN_X,0,YOKE_Z+dz))')
    patch(f,'length=(K-P).length','length=(K-g.orientation[g.keys[0][0]]@V((s*PIN_X,0,YOKE_Z))).length')
    # Keep the soil deformation resolver. The shorter skid makes a lower lip.
    patch(j/'region_press.py',"strength=.044 if side=='Right' else .037",
          "strength=.032 if side=='Right' else .029")
    # Positive y is north. The north pad moved inboard, slightly east of
    # south. Rotate the lobe, its shoulder, and the fractures together.
    fn=j/'region_press.py'
    patch(fn,'front=np.maximum(0.,.49*np.cos(t)-.87*np.sin(t))',
          'front=np.maximum(0.,.264*np.cos(t)-.9645*np.sin(t))')
    patch(fn,'flank=np.maximum(0.,np.cos(t-.215))**4',
          't=(t+1.22+pi)%tau-pi\n    flank=np.maximum(0.,np.cos(t-.215))**4')
    patch(fn,'bias=.142+.66*front+.70*flank+.389*bell',
          'bias=.134+.83*front+.38*flank+.23*bell')
    patch(fn,'cos(a-.8)','cos(a+.5)')
    patch(fn,'cos(a-.6)','cos(a+.7)')
    patch(j/'shot_s3.py','cos(theta+.69)','cos(theta+1.31)')
    patch(j/'shot_s3.py','cos(theta-1.03)','cos(theta+.69)')
    patch(j/'shot_s3.py','rise=(.0145+.003*np.cos(4*theta))','rise=(.0065+.0017*np.cos(4*theta))')
    patch(j/'shot_s3.py','pulse*=1.-.5*np.exp','pulse*=1.-.19*np.exp')
    patch(j/'shot_s3.py','strength*=np.where(fast,.37,1.)',
          'strength*=np.where(fast,.72,1.38)')
    # Use the speed required to reach the split stone in vacuum at 2.6°.
    # Suppress the slow suspended fraction. Keep independent surface skips.
    fn=j/'shot_s4_flight.py'
    patch(fn,'50.5/6.', '50.5/17.82')
    patch(fn,'13./50.5','23./50.5')
    patch(fn,'''(16.,23.,3.8),
                          (11.8,16.,2.3),(9.,11.8,1.3)''','''(17.82,23.,4.3)''')
    gear(j)


def gear(j):
    """Thermal coverings after AS11-40-5918, 5919, 5920 and 5925.

    Preserve the moving metal yokes and the physical lower six sole rings.
    Extents of the folded blankets are photographic estimates.
    """
    f=j/'region_gear.py'
    patch(f,'axis=rest.transposed()@V((.42,-.91,0))',
          'axis=rest.transposed()@V((.264,-.9645,0))')
    patch(f,'lo,hi=(17,61) if g.fore else (23+g.index,85-g.index)',
          'lo,hi=9,99')
    patch(f,'hi,lo+3*w-12,lo+4*w+3','hi,hi+30,lo+4*w+3')
    patch(f,"face.inputs['Base Color'].default_value=shared._rgba('5E4D41')",
          """face.inputs['Base Color'].default_value=shared._rgba('55565A')
        face.inputs['Metallic'].default_value=.15
        face.inputs['Roughness'].default_value=.55""")
    patch(f,'if not (g.high or g.fore):\n        guard(g,carriage)',
          'guard(g,carriage)')
    patch(f,'(-.66*LENGTH,-.085*LENGTH) if upper else (-LENGTH+.121,-.75*LENGTH)',
          '(-.752*LENGTH,-.085*LENGTH) if upper else (-LENGTH+.06,-.75*LENGTH)')
    patch(f,'if h==z0 or h==z1:r-=.004',
          '''if upper:
                    r+=.016*max(0.,min(1.,(-h/LENGTH-.625)/.04))
                else:
                    r-=.022*max(0.,min(1.,(.16-(h+LENGTH))/.10))
                if h==z0 or h==z1:r-=.004''')
    patch(f,"g.emit(b,'Cylinder and gland',g.l)",
          """# Rolled adhesive joint at the change from silver to gold.
    band=[]
    for q,rad in ((-.013,.111),(-.009,.126),(-.005,.131),(.018,.130),(.026,.129),(.032,.121)):
        band.append([radial(tau*i/96)*(rad+.0016*cos(tau*i*7/96))+
                     Z*(h+q+.003*sin(tau*i*4/96)) for i in range(96)])
    b.skin(band,m.film)
    g.emit(b,'Cylinder and gland',g.l)""")
    old=f.read_text()
    old=old[old.index('    if g.fore:\n        # A little more of the machined'):old.index('        ring=[]',old.index('# A little more of the machined'))]
    patch(f,old,'''    for row,(z,r) in enumerate(((.044,.072),(.050,.080),(.056,.094),(.062,.095),
                               (.074,.099),(.088,.098))):
''')
    patch(f,'((.118,.094),(.120,.108),(.126,.111),(.132,.108))',
          '((.054,.088),(.056,.096),(.062,.097),(.068,.094))')
    # The north leg in the foreground has its own fine cloth mesh.
    f=j/'region_foot.py'
    patch(f,'levels=[.145,.150,.156,.162,.167]',
          'levels=[.058,.062,.067,.072,.078,.086,.097,.111,.126,.139,.145,.150,.156,.162,.167]')
    patch(f,'if t<.169:r-=.023*ramp(.169,.145,t)',
          'if t<.169:r-=.010*ramp(.110,.058,t)')
    patch(f,"turn(k,'Cuff mouth',[(.072,.143),(.078,.144),(.081,.146),(.081,.15),(.08,.152)],k.steel,shaft)",
          "turn(k,'Cuff mouth',[(.069,.052),(.078,.055),(.086,.058),(.086,.064),(.084,.068)],k.taut,shaft)")


def stage(work, keys):
    src=work/'src'
    for name in ('kit','tools','reference',*sorted({'scenes/'+k.split('.')[0] for k in keys})):
        shutil.copytree(ROOT/name,src/name,dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    regions={k.split('.')[0] for k in keys}
    if 'D' in regions:
        import rigbuild
        rigbuild.folded(src,patch)
    if regions.intersection({'F','G','J'}):
        import rigbuild
        rigbuild.deployed(src,patch,regions,'D' not in regions)
    if any(k.startswith('J.') for k in keys):
        apply_landing(src)
    if any(k.startswith(('LB.','LC.')) for k in keys):
        from padbuild import patchpad
        patchpad(src,patch,keys)
    if "LC.S4" in keys:
        import tower
        tower.prepare(src,patch)
    return src


def bake(src, dest, k, binary, threads):
    a,s=k.split('.')
    meta=json.loads((src/'reference/shots.json').read_text())[k]
    d=dest/k
    d.mkdir(parents=True, exist_ok=True)
    env=dict(os.environ,C2V_ASSETS=str(ROOT/'assets'),C2V_SETUP_ONLY='1',
             C2V_GAS_TMP=str(d),PYTHONDONTWRITEBYTECODE='1',
             OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    previous=None
    start=time.monotonic()
    for script,name in [('build','base'),('lock','locked'),('lookpass','graded')]:
        if script=='lookpass' and not meta['look']:
            break
        cmd=[str(binary),'-b','--factory-startup','--disable-autoexec']
        if previous:cmd+=[str(previous)]
        previous=d/(name+'.blend')
        cmd+=['-t',str(threads),'--python-exit-code','1','-P',str(src/'tools'/(script+'.py')),
              '--',a,s,str(previous)]
        with (d/(script+'.log')).open('w') as fp:
            subprocess.run(cmd,cwd=src,stdout=fp,stderr=subprocess.STDOUT,env=env,check=True)
        print('Baked',k,name,round(time.monotonic()-start,2),'s',flush=True)
    with previous.open('rb') as f:
        sha=hashlib.file_digest(f,'sha256').hexdigest()
    (d/'scene.json').write_text(json.dumps(dict(key=k,sha256=sha,name=previous.name))+'\n')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--blender',type=Path,required=True)
    p.add_argument('--work',type=Path,default=ROOT/'out/refine/bake')
    p.add_argument('--threads',type=int,default=8)
    p.add_argument('keys',nargs='+')
    opt=p.parse_args()
    work=opt.work.resolve()
    src=stage(work,opt.keys)
    for k in opt.keys:
        bake(src,work/'build',k,opt.blender.resolve(),opt.threads)


if __name__=='__main__':
    main()
