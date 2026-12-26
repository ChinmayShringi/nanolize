"""Re-simulate the startup cloud using a flight-specific suction history.

Run in Blender 4.5.17 (no autoexec) with -- <baseline LB.S3 blend> <bake>
--shot S3. The existing camera, wet deck, deflector, lamps, other VDBs
and colour pass are preserved. Use a separate cache for each resolution.
"""
import os,sys,math,hashlib,json
from pathlib import Path
import bpy

BASE=Path(__file__).resolve().parents[1]
os.environ.setdefault('C2V_ASSETS',str(BASE/'assets'))
sys.path[:0]=[str(BASE/x) for x in ('refine','scenes/LB','kit/pad','kit')]
import buildup


def intake(dt):
    """Increment in the stream function of a softened annular sink.

    Retain the ejection of the start gases before the five cores begin
    doing measurable work. An estimate of the induced velocity follows
    the square root of total jet momentum flux. A late, broader draft is
    retained, driven by the impinging column. Units of potential are m².
    This correction to a projected gas field is not a nozzle-flow CFD run.
    """
    t=-3.075
    n=128
    h=dt/n
    q=0.
    for k in range(n):
        s=(k+.5)*h
        b=buildup.combined(t+s)
        q+=h*(dt-s)*1770.*(.129+.871*math.sqrt(max(0.,b)))
    return q+.5*3640.*max(0.,dt-.561)**2


def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def run():
    source,output=map(lambda x:Path(x).resolve(),sys.argv[sys.argv.index('--')+1:][:2])
    src=source
    output.mkdir(exist_ok=True,parents=True)
    os.chdir(output)
    dest=output/'build/LB.S3'
    dest.mkdir(exist_ok=True,parents=True)
    os.environ['C2V_SIMCACHE']=str(output/'cache')
    bpy.ops.wm.open_mainfile(filepath=str(src),use_scripts=False)
    import base,gas,shared,region_burst as pulse,region_burst_flow as induction
    import region_burst_eddies as shear
    assert base.SID=='S3'
    s=bpy.context.scene
    base.STACK=s.objects['STACK_SV.Stack']
    rig=s.objects['BASE_Solid.Solids']
    if len(rig.children)<6:
        rig=shared.flow_solids('Impingement',stack=base.STACK)
    base.SOLIDS=tuple(sorted(rig.children,key=lambda o:o.name))
    assert len(base.SOLIDS)>=6
    print('SOLIDS',len(base.SOLIDS),base.RIM,base.PEAK,flush=True)
    # Remove the old volume objects from this in-memory derivative only.
    mat=bpy.data.materials['BURST_EMIT_Start.start']
    root=s.objects['BURST_S3_start.VDB']
    for child in list(root.children):
        vol=child.data
        bpy.data.objects.remove(child,do_unlink=True)
        bpy.data.volumes.remove(vol)
    bpy.data.objects.remove(root,do_unlink=True)
    c=base.package('BURST')
    pulse.RES=190
    # A small decrease in vertical discharge at the perimeter retains
    # the bottom dark smoke layer even while the centre begins to clear.
    original=pulse.outlet
    def outlet(sources,i):
        original(sources,i)
        j=(3,4,1,2)[i//3]
        delay=(buildup.cross(j,1.)-buildup.cross(5,1.))-.397
        for k in range(2):
            src=sources[2*i+k]
            src['speed']*=.945 if k else .91
            src['start']+=.153*base.RATE*delay
            src['stop']+=.18*base.RATE*delay
            if k:
                src['fuel']*=.935 if j in (3,4) else .98
            else:
                src['smoke']*=1.056
    pulse.outlet=outlet
    root=pulse.start_flow(c,mat)
    induction.suction=intake
    induction.DOWN_ACCEL=91.
    induction.DOWN_DELAY=.463
    induction.SECTORS=(1.011,.905,.925,.971,1.034,1.096,1.041,.968)
    induction.VERSION='AS506-'+sha(Path(__file__))[:16]+'-'+sha(BASE/'refine/buildup.py')[:12]
    induction.entrain(root,base.DECK_Z,base.RIM,base.VEHICLE_D*.5,
                      base.frame_at(base.PEAK),base.RATE,base.PEAK-base.PUFF)
    shear.refine(root)
    print('NEW VOLUMES',len(root.children),flush=True)
    assert len(root.children)>73
    s.frame_set(1)
    s.render.use_file_extension=True
    bpy.context.preferences.filepaths.save_version=0
    bpy.ops.file.pack_all()
    assert not [v.name for v in bpy.data.volumes if not v.packed_file]
    p=dest/'graded.blend'
    assert 'FINISHED' in bpy.ops.wm.save_as_mainfile(filepath=str(p),compress=True)
    meta=dict(key='LB.S3',sha256=sha(p),name=p.name,base_sha256=sha(src),
              vdb_count=len(root.children),version=induction.VERSION,
              suction_m2=[(f,intake(max(0.,base.T(f)+3.075))) for f in range(1,106)])
    (dest/'scene.json').write_text(json.dumps(meta)+'\n')
    print('BAKED',p,meta['sha256'],flush=True)

if __name__=='__main__':run()
