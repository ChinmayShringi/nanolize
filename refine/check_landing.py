"""Independent measurements on the packed Blender scene, without the solver.

Ray heights are sampled on the pre-load bed at five radii on each sole.
Use the terminal plane for lateral displacement. Also report horizontal
motion and cumulative curved path, which are not equivalent when rocking.
"""
import bpy
from mathutils import Vector
from mathutils.bvhtree import BVHTree
from pathlib import Path
import sys, json
import numpy as np

SIDES=['Front','Left','Aft','Right']
Z=Vector((0,0,1))
CG=Z*3.62
CONTACT=[319,329,328,317]
LENGTH=3.135684933152564

def floor(scene,side):
    ob=scene.objects['PRESS_'+side+' bed']
    return BVHTree.FromPolygons([ob.matrix_world@v.co for v in ob.data.vertices],
                                [f.vertices[:] for f in ob.data.polygons])

def diff(bed,p):
    q=bed.ray_cast((p.x,p.y,1.),(0.,0.,-1.))[0]
    if q is not None:return p.z-q.z
    return float('nan')

def inspect(scene):
    root=scene.objects['LM_Core.Eagle']
    objs=scene.objects
    probes={s:objs['LM_Core.'+s+' Probe pivot'] for s in SIDES[1:]}
    soles=[objs['LM_Core.Sole'+(f'.{i:03d}' if i else '')] for i in range(4)]
    primary=[objs['LM_Core.'+s+' primary'] for s in SIDES]
    joints=[objs['LM_Core.'+s+' pad joint'] for s in SIDES]
    pistons=[sorted([o for o in objs if o.type=='EMPTY' and o.name.startswith('GEAR_LM.'+s+'.Piston')],key=lambda o:o.name)
             for s in SIDES]
    sleeves=[sorted([o for o in objs if o.type=='EMPTY' and o.name.startswith('GEAR_LM.'+s+'.Cylinder')],key=lambda o:o.name)
             for s in SIDES]
    assert all(len(pair)==2 for pair in pistons+sleeves),(pistons,sleeves)
    beds=[floor(scene,side) for side in SIDES]
    rows={}
    first={}
    sensor={}
    toe={}
    for side,obj in probes.items():
        # Evaluate the metal contact end. Fold lattices affect the shank
        # only and retain the last 20 mm at their machined coordinates.
        inv=obj.matrix_world.inverted()
        cells=[]
        for child in obj.children_recursive:
            if child.type!='MESH' or child.hide_render:continue
            m=inv@child.matrix_world
            for a in child.data.vertices:
                q=m@a.co
                if q.z< -1.68:cells.append(q)
        assert len(cells)>=64
        toe[side]=cells
    max_shaft_error=0.
    max_pin_error=0.
    reach=10.
    for j in [*range(242,263),*range(263,305,2),*range(305,362)]:
        scene.frame_set(j+1-scene['J_start'])
        gaps={}
        tips={}
        pin=[]
        pos=[]
        for i,(side,leg,bed) in enumerate(zip(SIDES,soles,beds)):
            if i:
                t=probes[side].matrix_world@(Z*-1.7)
                matrix=probes[side].matrix_world
                depth=min(diff(bed,matrix@pt) for pt in toe[side])
                if side=='Left' and j>=247:reach=min(reach,t.xy.length)
                if np.isfinite(depth):
                    tips[side]=round(depth*1000,4)
                    # Probe tip is a wrapped tube with a switch shoe.
                    if depth<=0.:sensor.setdefault(side,j)
            a=primary[i].matrix_world
            b=joints[i].matrix_world
            center=b.translation
            max_shaft_error=max(max_shaft_error,(a@(Z*-LENGTH)-center).length)
            extension=[]
            for k,l in enumerate(pistons[i]):
                pp=l.matrix_world.translation
                pc=sleeves[i][k].matrix_world.translation
                mark=a@Vector(((k*2-1)*.155,0,-.625*LENGTH))
                delta=(pc-pp).length
                max_pin_error=max(max_pin_error,(pp-mark).length,
                                  (pc-l.matrix_world@(Z*delta)).length)
                extension.append(delta)
            pin.append(extension)
            pos.append(list(b@(Z*-.1)))
            if j<305:continue
            points=[leg.matrix_world@v.co for v in leg.data.vertices]
            c=sum(points,Vector())/len(points)
            heights=[diff(bed,c.lerp(v,r)) for r in (.025,.25,.50,.75,1.) for v in points]
            if np.isfinite(heights).any():
                gaps[side]=round(float(np.nanmin(heights))*1000.,4)
                if gaps[side]<=0:first.setdefault(side,j)
            else:gaps[side]=None
        mat=root.matrix_world
        rows[j]=dict(src=j+1-scene['J_start'],xyz=list(mat.translation),
                     cg=list(mat@CG),axis=list(mat.to_3x3()@Z),
                     q=list(mat.to_quaternion()),min_mm=gaps,centres=pos,probe_mm=tips,secondary_m=pin)
    xyz=lambda j:np.array(rows[j]['cg'])
    v=(xyz(317)-xyz(316))*24.
    velocity=np.diff([xyz(j) for j in range(305,362)],axis=0)*24
    pose=mat.to_3x3()@Z
    track=np.asarray([rows[j]['centres'] for j in range(317,362)])
    ref=track[np.array(CONTACT)-317,np.arange(4)]
    drift=track-ref
    normal=np.array(pose)
    shift=drift-(drift@normal)[...,None]*normal
    active=np.arange(317,362)[:,None]>=np.array(CONTACT)
    shift[~active]=0.
    sliding=np.linalg.norm(shift,axis=2)
    sweep=np.linalg.norm(np.diff(shift,axis=0),axis=2)
    extension=1000.*(np.asarray(rows[361]['secondary_m'])-np.asarray(rows[305]['secondary_m']))
    # Integrate the visible outer windrow. This is a directional test
    # on the crest, not a mass estimate.
    direction=drift[-1,3,:2]
    u=direction/np.linalg.norm(direction)
    soil=objs['SITE_Core.Right soil']
    center=soles[3].matrix_world.translation
    pts=[soil.matrix_world@p.co for p in soil.data.shape_keys.key_blocks[1].data]
    h=np.nan_to_num([diff(beds[3],p) for p in pts])
    rel=np.array([tuple((p-center).xy) for p in pts])
    radius=np.linalg.norm(rel,axis=1)
    w=np.where(radius>.442,np.maximum(0,h),0.)
    ahead=rel@u>0
    share=float(w[ahead].sum()/w.sum())
    fmt=lambda x:(x*1000.).round(3).tolist()
    out=dict(first_contact=first,sensors=sensor,probe_radius_m=reach,
             velocity_mps=v.tolist(),side_order=SIDES,peak_shift_mm=fmt(sliding.max(0)),
             net_mm=fmt(sliding[-1]),travel_mm=fmt(sweep.sum(0)),horizontal_mm=fmt(drift[-1,:,:2]),
             end_stroke_mm=extension.round(2).tolist(),
             pin_gap_mm=max_pin_error*1000,main_gap_mm=max_shaft_error*1000,
             peak_planar_speed_mps=float(np.linalg.norm(velocity[11:,:2],axis=1).max()),
             advance_unit=u.tolist(),berm_forward_fraction=share,frame_data=rows)
    for k,val in list(out.items())[:-1]:print(k,val,flush=True)
    for j in (316,317,318,319,327,328,329,330,336,361):
        print(j,rows[j]['min_mm'],flush=True)
    return out

def main():
    args=sys.argv[sys.argv.index('--')+1:]
    path=Path(args[0]).resolve()
    bpy.ops.wm.open_mainfile(filepath=str(path/'J.S3/locked.blend'),use_scripts=False)
    r=inspect(bpy.context.scene)
    if len(args)>1:Path(args[1]).write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    assert r['first_contact']==dict(zip(SIDES, CONTACT))
    v=r['velocity_mps']
    assert abs(np.linalg.norm(v[:2])-.64008)<.002 and abs(v[2]+.51816)<.002
    assert max(r['peak_shift_mm'])<76.2 and r['berm_forward_fraction']>.55
    assert r['pin_gap_mm']<1. and r['main_gap_mm']<1.
    assert r['sensors']==dict(Left=247,Right=254,Aft=256) and r['probe_radius_m']<.75

if __name__=='__main__':main()
