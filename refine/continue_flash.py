"""Cut a single 64 Hz ignition simulation for two cameras on the ML-1.

No synthetic in-between volumes. Select by event time and keep the
offsets, advected noise coordinates, radiation field and shader intact.
Usage: blender -b ... -- LB.S3-sim-dir LB.S4-graded.blend output-tree
"""
import sys,math,hashlib,json
from pathlib import Path
import bpy
sys.path.insert(0,str(Path(__file__).resolve().parent))
from buildup import time
from retime import curves,set_curve
PREFIX='BURST_S3_start.VDB'
MAT='BURST_EMIT_Start.start'
PERIOD=12


def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def raw(f):
    return int(math.floor(1.5+(time('LB.S4',f)-time('LB.S3',1))*64.))


def phase(key,table):
    nt=bpy.data.materials[MAT].node_tree
    for k in (0,1):
        n=nt.nodes['Parcel weight '+str(k)]
        path=n.outputs[0].path_from_id('default_value')
        v=next(fc for fc in curves(nt) if fc.data_path==path)
        pairs=[(f,abs(math.sin((t+.5*k*PERIOD)*math.pi/PERIOD))) for f,t in table]
        set_curve(v,pairs)
    for k in (0,1):
        n=nt.nodes['Parcel weight '+str(k)]
        path=n.outputs[0].path_from_id('default_value')
        v=next(fc for fc in curves(nt) if fc.data_path==path)
        assert max(abs(v.evaluate(f)-abs(math.sin((t+.5*k*PERIOD)*math.pi/PERIOD)))
                   for f,t in table)<.0001


def save(key,dest,src,sim,meta,exposures):
    sc=bpy.context.scene
    sc.frame_set(1)
    bpy.context.preferences.filepaths.save_version=0
    missing=[v.name for v in bpy.data.volumes if not v.packed_file and v.users]
    assert not missing,missing[:5]
    folder=dest/'build'/key
    folder.mkdir(exist_ok=True,parents=True)
    p=folder/'graded.blend'
    assert 'FINISHED' in bpy.ops.wm.save_as_mainfile(filepath=str(p),compress=True)
    info=dict(key=key,name=p.name,sha256=sha(p),
              base_sha256=src,sim_sha256=sim,grid_version=meta['version'],
              vdb_count=len(exposures),exposures=exposures)
    (folder/'scene.json').write_text(json.dumps(info,indent=2)+'\n')
    print('BAKED',p,info['sha256'],len(exposures),exposures[-1],flush=True)


def run(folder,other,out,test=False):
    src=folder/'graded.blend'
    meta=json.loads((folder/'scene.json').read_text())
    assert sha(src)==meta['sha256']
    bpy.ops.wm.open_mainfile(filepath=str(src),use_scripts=False)
    root=bpy.data.objects[PREFIX]
    stage={int(o.name[-4:]):o for o in root.children}
    assert min(stage)<26 and max(stage)>(78 if test else 105)
    cutoff=56 if test else 105
    keep=[]
    for f,ob in sorted(stage.items()):
        if f<=cutoff:
            keep.append((f,f))
            continue
        m=ob.data
        bpy.data.objects.remove(ob,do_unlink=True)
        bpy.data.volumes.remove(m)
    phase('LB.S3',[(f,f) for f in range(-1,108)])
    if not test:
        save('LB.S3',out,meta['base_sha256'],meta['sha256'],meta,keep)
    # Make the exposure map before loading camera 4. frame 1 = T-2.22.
    table=[(f,raw(f)-(49 if test else 0)) for f in range(-1,73)]
    keep=[(f,t) for f,t in table if 1<=f<=70 and t in stage]
    print('HANDOFF',cutoff,keep[:3],keep[-3:],flush=True)
    assert keep[0][0]==1 and keep[-1][0]>=8
    assert all(a+1==b for (a,t),(b,u) in zip(keep,keep[1:]))
    assert all(t>cutoff for f,t in keep)
    assert max(abs(time('LB.S4',f)-time('LB.S3',raw(f))) for f,t in keep)<=.5/64.
    bpy.ops.wm.open_mainfile(filepath=str(other),use_scripts=False)
    sc=bpy.context.scene
    assert MAT not in bpy.data.materials and PREFIX not in bpy.data.objects
    names=[PREFIX+'_%04d'%t for f,t in keep]
    with bpy.data.libraries.load(str(src),link=False) as (items,sink):
        assert set(names+[PREFIX])<=set(items.objects)
        sink.objects=[PREFIX]+names
    root,*children=sink.objects
    c=bpy.data.collections.new('Launch • following cloud')
    sc.collection.children.link(c)
    c.objects.link(root)
    assert root.parent is None
    for (f,t),ob in zip(keep,children):
        assert ob.parent==root and ob.data.packed_file and ob.data.materials[0].name==MAT
        c.objects.link(ob)
        for prop in ('hide_render','hide_viewport'):
            v=next(fc for fc in curves(ob) if fc.data_path==prop)
            set_curve(v,[(f-.5,0.),(f+.5,1.)] if f==1 else [(f-1.,1.),(f-.5,0.),(f+.5,1.)])
            for k in v.keyframe_points:k.interpolation='CONSTANT'
            v.update()
    phase('LB.S4',table)
    for f in range(1,71):
        active=[ob.name for ob in children if next(v for v in curves(ob)
                    if v.data_path=='hide_render').evaluate(f)<.5]
        assert active==[PREFIX+'_%04d'%t for g,t in keep if g==f],(f,active)
    if not test:save('LB.S4',out,sha(other),meta['sha256'],meta,keep)
    else:print('OK • handoff test',len(keep))


if __name__=='__main__':
    a,b,c,*extra=sys.argv[sys.argv.index('--')+1:]
    run(Path(a).resolve(),Path(b).resolve(),Path(c).resolve(),bool(extra))
