"""Check the complete rear TSM stroke in the actual assembled scene.

Use Blender with -- FILE KEY OUTPUT. Includes the detailed mast and
conduit overlays in the close-ups. Angles are independent of exposure.
"""
import sys
from pathlib import Path
from math import cos,sin,radians
import json
import bpy,numpy as np
from mathutils.bvhtree import BVHTree
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_boost import body
import mast


def check(sc,name,step=.5):
    dg=bpy.context.evaluated_depsgraph_get()
    tail=next(o for o in sc.objects if o.name.endswith(name))
    root=tail.parent
    while not root.name.endswith(('Mast1-2','Mast3-2','Mast3-4')):root=root.parent
    bases=[o for o in root.children_recursive if o not in tail.children_recursive]
    xf=np.array(root.matrix_world.inverted())
    T=np.array(tail.matrix_world.inverted())
    static=body(bases,dg,xf,(.79,3.67))
    in_arm=body(tail.children_recursive,dg,T,(-1.,1.))
    ext=[o for o in in_arm if o[0].startswith('506 ') and 'TSM' in o[0]]
    assert ext and static,(tail.name,[o[0] for o in in_arm])
    xfm=xf@np.array(tail.matrix_world)
    print(tail.name,'pivot',xfm.round(6).tolist(),len(static),len(ext),flush=True)
    assert np.allclose(xfm[:3,3],[0.,0.,3.25],atol=.001)
    tests={}
    for allowance in (0.,.03):
        parts=[ob for ob in static if (ob[1][:,0].max()>-.33 and ob[1][:,0].min()<2.45
                  and ob[1][:,1].max()>-.4 and ob[1][:,1].min()<.4)]
        trees=[(label,BVHTree.FromPolygons(p,f,all_triangles=True,epsilon=allowance)) for label,p,f in parts]
        hits={}
        for angle in np.arange(0.,86.01,step):
            c,s=cos(radians(angle)),sin(radians(angle))
            r=np.array(((c,0,s),(0,1,0),(-s,0,c)))
            for key,p,f in ext:
                q=p@r.T+xfm[:3,3]
                b=BVHTree.FromPolygons(q,f,all_triangles=True)
                for label,t in trees:
                    if b.overlap(t):
                        k=key+' / '+label
                        if k not in hits:hits[k]=[angle,angle]
                        hits[k][-1]=angle
        print(tail.name,allowance,len(hits),list(hits.items())[:12],flush=True)
        tests[str(allowance)]=hits
    return tests


if __name__=='__main__':
    file,key,path,*extra=sys.argv[sys.argv.index('--')+1:]
    bpy.ops.wm.open_mainfile(filepath=str(Path(file).resolve()),use_scripts=False)
    sc=bpy.context.scene
    mast.apply(sc,key)
    sc.frame_set(1)
    q={n:check(sc,'M.Tail'+str(n),2. if extra else .5) for n in ([2] if extra else (1,2,3))}
    Path(path).write_text(json.dumps(q,indent=2)+'\n')
    assert not any(d['0.0'] for d in q.values())
