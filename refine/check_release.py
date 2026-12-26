"""Check a solved holddown in the moving Blender scene, m, seconds and exposures."""
import argparse
import json
from pathlib import Path
import sys

import bpy
from mathutils.bvhtree import BVHTree
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_adapter import vertices
from shot import revise
from holddown import TRAVEL,THROAT,R,X,Y,BORE,taper


def volume():
    worst=0.
    for h in np.linspace(0.,TRAVEL,501):
        r,z=taper(h)
        q=(r[1:]**2+r[:-1]**2+r[1:]*r[:-1])/3
        relative=abs(np.sum(q*np.diff(z))/(R**2*TRAVEL)-1.)
        worst=max(worst,float(relative))
        assert np.all(np.diff(z)>0.) and np.all(np.diff(r[z>h+.016])<=1.e-10)
    assert worst<1.e-10
    return worst


def boxes(items,dg):
    names=[]
    matrices=[]
    for ob in items:
        ev=ob.evaluated_get(dg)
        if ev.type not in ('MESH','CURVE') or ev.hide_render:continue
        M=np.asarray(ev.matrix_world)
        xyz=np.asarray(ev.bound_box)@M[:3,:3].T+M[:3,3]
        matrices.append(xyz)
        names.append(ob)
    b=np.asarray(matrices)
    return names,np.min(b,axis=1),np.max(b,axis=1)


def bvh(ob,dg):
    p,faces=vertices(ob,dg,True)
    if p is None or not len(faces):return
    return BVHTree.FromPolygons(p,faces,all_triangles=True)


def test(a,b,dg,t,history):
    obs,lo,hi=a
    others,left,right=b
    subset=np.where(np.all((right.max(axis=0)>=lo)&(left.min(axis=0)<=hi),axis=1))[0]
    cache={}
    def tree(o):
        if o not in cache:cache[o]=bvh(o,dg)
        return cache[o]
    for i in subset:
        x=obs[i]
        for j in np.where(np.all((right>=lo[i])&(left<=hi[i]),axis=1))[0]:
            y=others[j]
            p,q=tree(x),tree(y)
            if p is None or q is None:continue
            hits=p.overlap(q)
            if hits:
                tag=x.name+' / '+y.name
                h=history.setdefault(tag,[t,t,0,0])
                h[1]=t
                h[2]+=1
                h[3]=max(h[3],len(hits))


def inspect(file,step):
    bpy.ops.wm.open_mainfile(filepath=str(file.resolve()),use_scripts=False)
    sc=bpy.context.scene
    revise('LB.S6',sc)
    shoe=sc.objects['STACK_SV.Shoe1']
    arm=sc.objects['TOWER_P.M.Anchor1']
    vehicle=shoe.parent
    sc.frame_set(1)
    fixed=list(arm.children_recursive)
    hand=next(k for k in fixed if k.name.startswith('506 ML contact'))
    draw=next(o for o in arm.children if o.name.startswith('506 ML draw pin'))
    # All arm components against the stage surfaces within reach, including
    # the moving jaw. Pre-filter at rest by swept bounds, allowing for the
    # 1.68 m vertical travel. No yaw programme during this take.
    items,lo,hi=boxes(vehicle.children_recursive,bpy.context.evaluated_depsgraph_get())
    keep=(lo<(8.5,1.3,8.1)).all(axis=1)&(hi>(4.89,-1.3,2.7)).all(axis=1)
    moving=[o for o,k in zip(items,keep) if k]
    print('SHOE SWEEP',len(moving),len(fixed),flush=True)
    frames=sorted({1.,16.,19.,20.,24.,30.,34.,37.,39.,40.,41.,42.,43.,48.,57.,67.,80.,88.,
                   *np.arange(1.,88.5,step),*np.arange(17.5,53.,.5)})
    readings=[]
    hits={}
    for t in frames:
        sc.frame_set(int(t),subframe=t%1.)
        dg=bpy.context.evaluated_depsgraph_get()
        test(boxes(moving,dg),boxes(fixed,dg),dg,t,hits)
        toe,_=vertices(hand,dg)
        pts,_=vertices(draw,dg)
        dr=pts[:97*64].reshape(97,64,3)
        z=dr[:,:,2].mean(axis=1)-THROAT
        v=dr[:,:,:2]-np.array([X,-Y])
        r=np.linalg.norm(v,axis=2).mean(axis=1)
        h=shoe.matrix_world.translation.z-.710
        y=z-h
        nominal=np.interp(y,[-.016,0.,.010,.023,.032],[BORE,BORE,.0322,.034,.036])
        mask=(y>=-.016)&(y<=.032)
        gap=(float((nominal-r)[mask].min()) if mask.any() else None)
        readings.append(dict(frame=float(t),T_s=(t-1)/50.-.06,lift_m=h,
             stem_station_error_m=float(abs(z[0])),tip_m=float(z[-1]),
             toe_clear_m=float(toe[:,2].min()-(6.193+h)),radial_fit_m=gap))
        if t in (1,20,24,36,40,41,44,48,57,80,88):
            print('DRAW',t,len(hits),round(h,4),gap,list(hits.items())[-2:],flush=True)
    stroke=next((a['frame'] for a in readings if a['lift_m']>=TRAVEL-1.e-5 and a['frame']%1==0),None)
    return dict(frame_count=len(readings),launch_exposure=19,first_complete=stroke,
                relative_volume_error=volume(),contacts=hits,trace=readings)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('file',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--step',type=int,default=1)
    args=ap.parse_args(sys.argv[sys.argv.index('--')+1:])
    qa=inspect(args.file,args.step)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(qa,indent=2)+'\n')
    # At 50 fps f19 = T+.30. AS-506 fig 9-1 ends .60 s later.
    assert qa['first_complete']==49
    assert max(a['stem_station_error_m'] for a in qa['trace'])<1.e-5
    assert min(a['radial_fit_m'] for a in qa['trace'] if a['radial_fit_m'] is not None)>0.
    assert all(t[1]<=19. for t in qa['contacts'].values())
    print('OK',qa['frame_count'])
