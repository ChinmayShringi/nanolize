"""Numerical timeline and evaluated-mesh checks for the upper stages.

Python for timing. Blender for timing plus physical intersection tests.
Blender arguments after -- are the linked D.S1 directory and a QA folder.
"""
import sys,json
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import boost_nav as b


def timing():
    values=[]
    for i,(start,measured,thrust) in enumerate(b.SIVB):
        samples=np.arange(0.,2.5,1./b.HZ)+.5/b.HZ
        model=thrust*sum(b.ramp(start+s,i) for s in samples)/b.HZ
        assert abs(model/measured-1.)<1e-6
        values.append(dict(start=start,measurement_Ns=measured,model_Ns=model,normalized=.9))
    # CR-61291 pp.27,28,50. The largest differences are ~150 mm
    # because each component of r is printed to the nearest 100 mm.
    radius=np.array([6464432.19,6468173.19,6469648.31,6471789.69,6472793.75,6475284.25,
                     6478664.63,6481949.88,6485142.81,6559712.19,6560099.56,6560209.69,
                     6560265.50,6560279.31,6560289.19,6560488.63,6560694.,6560838.19,6561112.81])
    maximum=float(np.max(np.abs(np.linalg.norm(b.DATA[:,1:4],axis=1)-radius)))
    assert maximum<.18,maximum
    moments=[0.,.25,.5,1.,1.5,2.,3.2,5.7,7.9]
    axial=[[t,*b.separation(t+b.SEPARATE)] for t in moments]
    assert np.all(np.diff(np.array(axial)[:,1])>0)
    assert axial[3][1]>5.511
    off=[(t,*b.tower(t+b.LET)[:3]) for t in moments[:6]]
    assert off[2][2]<3.<off[3][2] and off[3][1]<0.
    return dict(impulse=values,max_radius_diff_m=maximum,
                separation_time_gap_speed_SI=axial,tower_time_x_z_pitch_SI=off)


def body(objects,dg,xf,window):
    from check_adapter import vertices
    out=[]
    for ob in objects:
        if ob.name.startswith(('S-II retrorocket ','S-IVB ullage ','Tower separation ',
                               'LIFE_','S-IVB · free expansion')):continue
        m,f=vertices(ob,dg,True)
        if m is None or not len(f):continue
        p=m@xf[:3,:3].T+xf[:3,3]
        if float(p[:,2].min())>window[1] or float(p[:,2].max())<window[0]:continue
        out.append((ob.name,p,f))
    return out


def collisions(first,second):
    from mathutils.bvhtree import BVHTree
    low=np.array([p.min(axis=0) for _,p,f in second])
    high=np.array([p.max(axis=0) for _,p,f in second])
    seen={}
    for k,p,f in first:
        hits=np.where(np.all((p.max(axis=0)>=low)&(p.min(axis=0)<=high),axis=1))[0]
        if len(hits)==0:continue
        a=BVHTree.FromPolygons(p,f,all_triangles=True)
        for j in hits:
            label,q,t=second[j]
            if j not in seen:seen[j]=BVHTree.FromPolygons(q,t,all_triangles=True)
            if a.overlap(seen[j]):yield k+' / '+label


def check(path,key):
    import bpy
    from shot import revise
    bpy.ops.wm.open_mainfile(filepath=str(path/'locked.blend'),use_scripts=False)
    scene=bpy.context.scene
    revise(key,scene)
    cases={'D.Cover':('BASE.LES','SERVICE_CSM.Root',(97.9,102.75),range(49,67)),
           'D.Stage':('BASE.SII','STAGE_SIVB.Datum',(66.,73.6),range(43,71))}
    a,b,span,frames=cases[key]
    groups=[scene.objects[k].children_recursive for k in (a,b)]
    contacts={}
    for f in frames:
        scene.frame_set(f)
        dg=bpy.context.evaluated_depsgraph_get()
        xf=np.asarray(scene.objects['STAGE_Stack'].matrix_world.inverted())
        x,y=(body(objects,dg,xf,span) for objects in groups)
        if not x:continue
        assert y
        for pair in collisions(x,y):
            contacts.setdefault(pair,[]).append(f)
        print('SWEEP',key,f,len(x),len(y),len(contacts),flush=True)
    return dict(frames=[frames.start,frames.stop-1],station_m=span,intersections=contacts)


def main():
    review=timing()
    print(review,flush=True)
    if '--' in sys.argv:
        path,out=(Path(a).resolve() for a in sys.argv[sys.argv.index('--')+1:])
        for key in ('D.Cover','D.Stage'):
            review[key]=check(path,key)
            (out/'boost.json').write_text(json.dumps(review,indent=2)+'\n')
        assert not any(review[key]['intersections'] for key in ('D.Cover','D.Stage'))
        print('QC COMPLETE',flush=True)


if __name__=='__main__':main()
