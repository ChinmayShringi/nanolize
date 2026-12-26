"""Survey the stowed assembly on actual evaluated mesh buckets."""
import json,sys,math
from pathlib import Path
from types import SimpleNamespace

import numpy as np,bpy
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_adapter import open_scene,pose
from check_boost import body,collisions
import lmrig as r
from mathutils.bvhtree import BVHTree
from saturn import name


def candidates(g,leg,dg,remain):
    # Each candidate moves the whole rigid sensor about the existing
    # pad hinge. The two halves of the stow clip are relocated separately.
    s=bpy.context.scene
    pivot=s.objects['FOIL_LM.'+leg+' Probe pivot']
    pad=pivot.parent
    fixed=[o for o in remain+list(g.children_recursive) if o not in pad.children_recursive
           and not name(o).endswith(('Stow latch','Stow fork','Probe dock'))]
    M=np.array(g.matrix_world.inverted())
    base=body(fixed,dg,M,(-.1,1.97))
    others=[]
    for label,p,f in base:
        a=p.min(0)
        b=p.max(0)
        if b[0]<-.062 or a[0]>.062 or b[1]<-2.52 or a[1]>-1.4:continue
        others.append((label,BVHTree.FromPolygons(p,f,all_triangles=True)))
    parts=body(pivot.children_recursive,dg,np.array(pivot.matrix_world.inverted()),(-2.,0.))
    good=[]
    hist=[]
    for d in np.arange(2.115,2.346,.002):
        z=math.asin((r.FOLD[1]+d)/1.599)
        ang=math.pi+z
        c,s=math.cos(ang),math.sin(ang)
        R=np.array([[1.,0.,0.],[0.,c,-s],[0.,s,c]])
        hits=set()
        for _,p,f in parts:
            t=BVHTree.FromPolygons(p@R.T+r.FOLD,f,all_triangles=True)
            for ob,q in others:
                if t.overlap(q):hits.add(ob)
        if not hits:good.append(round(d,3))
        if not hist or hist[-1][-1]!=sorted(hits):hist.append([round(d,3),sorted(hits)])
    print('RANGE',leg,hist,flush=True)
    return good


def inspect(s,search=False):
    dg=bpy.context.evaluated_depsgraph_get()
    obj=s.objects
    desc=obj['FOIL_LM.Descent']
    gears=[o for o in desc.children if o.name.endswith(' gear')]
    rest=[o for sub in desc.children if sub not in gears for o in (sub,*sub.children_recursive)]
    M=np.array(desc.matrix_world.inverted())
    inside=body(rest,dg,M,(-1.,1.468))
    entries=[]
    candidates_by_leg={}
    members=[]
    for g in gears:
        leg=g.name.split('.')[-1].split()[0]
        items=body(g.children_recursive,dg,M,(-.81,1.31))
        low=[(x,p,t) for x,p,t in items if p[:,2].min()<1.31]
        entries.extend(list(collisions(low,inside)))
        if members:entries.extend(list(collisions(low,members)))
        members+=low
        if search and leg!='Front':candidates_by_leg[leg]=candidates(g,leg,dg,rest)
    print('LOWER',len(entries),entries[:12],flush=True)
    return dict(lower=entries,trial=candidates_by_leg)


if __name__=='__main__':
    folder,out,*args=sys.argv[sys.argv.index('--')+1:]
    s=open_scene(SimpleNamespace(directory=Path(folder)),'D.S2',12)
    data=pose(s)
    print('CLEAR',data,flush=True)
    data.update(inspect(s,bool(args)))
    Path(out).write_text(json.dumps(data,indent=2)+'\n')
