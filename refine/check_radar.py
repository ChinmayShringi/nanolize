"""Sweep the visible antenna through both positions in the LM-5 structure."""
import json
from pathlib import Path
import sys

import bpy
from mathutils import Vector as V, Matrix, Euler
from mathutils.bvhtree import BVHTree
from math import radians
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import radar


def geometry(o,transform):
    return [transform@v.co for v in o.data.vertices],[tuple(p.vertices) for p in o.data.polygons]


def test(name,folder):
    key=folder.parent.parent.name+':'+folder.name
    path=folder/'locked.blend'
    bpy.ops.wm.open_mainfile(filepath=str(path),use_scripts=False)
    sc=bpy.context.scene
    sc.frame_set(1)
    radar.apply(sc,name,hover=name=='J')
    bpy.context.view_layer.update()
    dish=sc.objects['LM-5 LR array']
    world=dish.parent
    inv=world.matrix_world.inverted()
    members=world.children_recursive
    tests,brackets=[],[]
    rotor=[]
    for ob in members:
        if ob.type!='MESH' or ob.hide_render:continue
        what=ob.get('Landing radar')
        if what=='antenna':
            rotor.append(geometry(ob,Matrix.Identity(4)))
            continue
        m=inv@ob.matrix_world
        bb=[m@V(p) for p in ob.bound_box]
        if max(v.x for v in bb)<.3 or max(v.y for v in bb)<.3 or min(v.z for v in bb)>1.68 or min(v.x for v in bb)>2.0 or min(v.y for v in bb)>2.0:continue
        target=brackets if what else tests
        coords,polys=geometry(ob,m)
        if polys:target.append((ob.name,what or ob.name,BVHTree.FromPolygons(coords,polys)))
    assert len(rotor)==2 and brackets and tests
    clearance=float('inf')
    contacts={}
    alone=[]
    for n in range(49):
        u=n/48.
        a,b=[pair[0]+u*(pair[1]-pair[0]) for pair in (radar.A,radar.B)]
        rot=Euler((radians(b),0.,-radians(a))).to_matrix()
        for pts,faces in rotor:
            verts=[radar.AXIS+rot@p for p in pts]
            clearance=min(clearance,min(v.z for v in verts))
            movable=BVHTree.FromPolygons(verts,faces)
            for label,what,ob in tests+brackets:
                hit=movable.overlap(ob)
                if hit:contacts.setdefault(label,[]).append((n,len(hit)))
    for aname,kind,a in brackets:
        if kind not in ('fire curtain','shield supports'):continue
        for label,what,ob in tests:
            if kind=='shield supports' and not any(t in label for t in ('DPS','gimbal','Bell','nozzle')):continue
            if a.overlap(ob):alone.append(label)
    root=dish.parent
    c=radar.SHIELD
    r=sc.objects['LM-5 LR suspended shield'].rotation_euler.to_matrix()
    radius=min((c+r@V((t,.195*s,0))).xy.length for t in np.linspace(-.302,.302,511) for s in (-1.,1.))
    # Conservative radius of a whole 759 mm nozzle swept about an axis
    # 1.10 m above the lip. The curtain lower corners sit above the lip.
    margin=radius-.759-1.1*np.sin(np.deg2rad(6.))
    print('SWEEP',key,len(tests),list(contacts)[:8],alone,round(clearance,4),round(margin,4),flush=True)
    return dict(key=key,poses=49,other_meshes=len(tests),angles=radar.B,
                array_bottom_m=clearance,screen_bell_margin_m=margin,intersections=contacts,screen_intersections=alone)


if __name__=='__main__':
    out, *paths=sys.argv[sys.argv.index('--')+1:]
    info=[test(Path(p).name[0],Path(p).resolve()) for p in paths]
    Path(out).write_text(json.dumps(info,indent=2)+'\n')
    for d in info:
        assert not d['screen_intersections'] and d['screen_bell_margin_m']>.1
        assert not d['intersections'],(d['key'],list(d['intersections']))
