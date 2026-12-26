"""Test the spatial sweep of the HDA itself on an empty Blender stage.

Use the actual beveled close-up for the links and a moving blast hood.
HDA 1's cover did not deploy, so test each cover position, not just
the visible one. Compare different members, omitting internal welds.
"""
import sys,json
from pathlib import Path
import numpy as np,bpy
from mathutils.bvhtree import BVHTree
sys.path.insert(0,str(Path(__file__).resolve().parent))
from holddown import metal
from check_boost import body
from casting import node,decorate,finish
import toggle


def members(dg,g):
    out=[]
    for name,p,f in body(g,dg,np.eye(4),(2.,8.)):
        label=name[7:].split('.')[0] if name.startswith('506 ML ') else name[4:].split('.')[0]
        out.append((label,p.min(0),p.max(0),BVHTree.FromPolygons(p,f,all_triangles=True),p[:,::2],f))
    return out


def run(index,stride):
    sc=bpy.context.scene
    root=node(None,'anchor',(0.,2.8))
    g=decorate(sc,'LB.S6',root,index,finish(metal()))
    groups={ob.name.split(' • ')[1].split('.')[0]:list(ob.children_recursive)
            for ob in g.children if ob.type=='EMPTY'}
    groups['ground']=[ob for ob in g.children if ob.type=='MESH']
    print({k:len(v) for k,v in groups.items()},flush=True)
    fixed={}
    pairs={}
    edge={}
    unexpected={}
    frames=np.arange(19.,86.01,stride)
    for t in frames:
        real=(t-1.)*.02-.06
        sc.frame_set(int(t),subframe=t%1.)
        dg=bpy.context.evaluated_depsgraph_get()
        sets={}
        _,B,C,_,_=toggle.links(real)
        centers={'HDA base':(toggle.A,toggle.D),'HDA hood fasteners':(toggle.A,),
                 'HDA upper pins':(B,), 'HDA centre':(C,)}
        for name,items in groups.items():
            steady=(name=='ground' or (name=='hood' and (index==1 or real<.61))
                    or (name!='hood' and real>.57))
            if name in fixed and steady:sets[name]=fixed[name]
            else:
                if name=='hood' and index>1 and real>=.61:
                    fixed.pop(name,None)
                sets[name]=members(dg,items)
                if steady:fixed[name]=sets[name]
        for i,u in enumerate(sets):
            for v in list(sets)[i+1:]:
                if t>19. and u in fixed and v in fixed:continue
                for a,x,y,k,pa,fa in sets[u]:
                    for b,h,w,r,pb,fb in sets[v]:
                        if (x>w).any() or (h>y).any():continue
                        overlap=k.overlap(r)
                        if overlap:
                            name=' | '.join(sorted([a,b]))
                            p=pairs.setdefault(name,[real,real])
                            p[1]=real
                            # The simplified meshes include solid shafts
                            # through journal centres. Only those small
                            # cylindrical regions can be discounted.
                            clearance=999.
                            for i,(part,pts,tr) in enumerate(((a,pa,fa),(b,pb,fb))):
                                if part not in centers:continue
                                f=np.asarray(overlap)[:,i]
                                points=pts[tr[f]].reshape(-1,2)
                                farthest=np.min([np.sum((points-o)**2,axis=1)
                                                   for o in centers[part]],axis=0).max()
                                clearance=min(clearance,float(np.sqrt(farthest)))
                            edge[name]=max(clearance,edge.get(name,0.))
                            if clearance>.1145:
                                unexpected.setdefault(name,real)
        if real>=.56:
            for u in ('centre','lower','upper','separator'):fixed[u]=sets[u]
    for name,span in sorted(pairs.items()):
        print('CONTACT',name,*[round(i,4) for i in span],flush=True)
    return dict(parts=index,sample_step_frames=stride,samples=len(frames),
                bearings=pairs,outer_radius_m=edge,off_axis=unexpected)


if __name__=='__main__':
    a,b,c=sys.argv[sys.argv.index('--')+1:]
    pairs=run(int(a),float(b))
    Path(c).write_text(json.dumps(pairs,indent=2)+'\n')
    assert not pairs["off_axis"],pairs["off_axis"]
