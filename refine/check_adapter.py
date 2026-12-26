"""Blender diagnostic for the fairing, clear bore and ejection stroke.

Run on packed D.S2 and D.S6. All geometry comes from the evaluated meshes,
including bevels and displacement keys. Units m, frame numbers one based.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import bpy
import numpy as np
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree

sys.path.insert(0,str(Path(__file__).resolve().parent))
from adapter import IU,HINGE,SM,LM,RH,PIVOT,center,apply,radius
from shot import revise
import lmrig
from rendezvous import (pitch,drift,relative,attitude,SPANS,INITIAL_GAP,INBOUND,OUTBOUND,
                        GAP_4,FINAL_START,RETURN_START,TURN_START,CAPTURE,CHECKS,ACCEL)


def vertices(ob,dg,faces=False):
    ev=ob.evaluated_get(dg)
    if ev.hide_render:return None,None
    if ev.type not in ('CURVE','MESH'):return None,None
    from_curve=ev.type=='CURVE'
    me=ev.to_mesh() if from_curve else ev.data
    try:
        if not me or not me.vertices:return None,None
        pts=np.empty((len(me.vertices),3),'f')
        me.vertices.foreach_get('co',pts.ravel())
        points=apply(pts,ev.matrix_world)
        if not faces:return points,None
        mesh=np.empty((len(me.loop_triangles),3),'i')
        me.loop_triangles.foreach_get('vertices',mesh.ravel())
        return points,mesh
    finally:
        if from_curve:ev.to_mesh_clear()


def open_scene(args,key,f):
    file=args.directory/key/'locked.blend'
    bpy.ops.wm.open_mainfile(filepath=str(file.resolve()),use_scripts=False)
    scene=bpy.context.scene
    revise(key,scene)
    scene.frame_set(f)
    return scene


def pose(s):
    d=bpy.context.evaluated_depsgraph_get()
    stack=s.objects['STAGE_Stack']
    lm=s.objects['EAGLE_LM.Eagle']
    minimum=(99.,'')
    maximum=(0.,'')
    clearance=(99.,'')
    count=0
    for o in lm.children_recursive:
        p,_=vertices(o,d)
        if p is None:continue
        count+=len(p)
        z=p[:,2]-stack.location.z
        r=np.hypot(p[:,0],p[:,1])
        clearance=min(clearance,(float(np.min(radius(np.maximum(z,IU))-.045-r)),o.name))
        minimum=min(minimum,(float(z.min()-84.3495),o.name))
        if (z<HINGE).any():
            maximum=max(maximum,(float(r[z<HINGE].max()),o.name))
    vals={}
    for o in (s.objects['MOUNTS_Collar'],s.objects['PANELS_SLA panel']):
        p,_=vertices(o,d)
        z=p[:,2]-stack.location.z
        r=np.hypot(p[:,0],p[:,1])
        for mark in (IU,HINGE,SM):
            if np.any(abs(z-mark)<.001):
                vals[o.name+' at '+str(mark)]=round(float(r[abs(z-mark)<.001].max()),6)
    return dict(vertices=count,skin=vals,through_radius=maximum,clearance_to_liner=clearance,
                floor=minimum,hinge=RH,centroid=center()[:],bore_margin=2.914-maximum[0])


def sweep(s,step=4):
    """Broad phase per object. The rigid extraction axis is +Z.

    At the initial frames test the animated deforming springs. In the
    subsequent coast keep the settled connector assembly and independently
    move the LM through the plane. Filter to objects in the swept annulus.
    """
    fixed=s.objects['STAGE_SIVB.Datum']
    moving=s.objects['EAGLE_LM.Eagle']
    floor=s.objects['STAGE_Stack'].location.z
    dg=bpy.context.evaluated_depsgraph_get()
    def packs(root,swept):
        lbs=[]
        for o in root.children_recursive:
            if o.type not in ('MESH','CURVE') or o.hide_render:continue
            if not swept and not o.name.startswith('MOUNTS_'):continue
            corners=apply(np.asarray(o.bound_box),o.matrix_world)
            if swept and min(corners[:,2])>floor+HINGE+.415:continue
            if np.max(np.hypot(*corners[:,:2].T))<2.68:continue
            p,tri=vertices(o,dg,True)
            if p is None or not len(tri):continue
            z=p[:,2]-floor
            r=np.hypot(*p[:,:2].T)
            if np.max(r)<2.68:continue
            if swept and np.min(z)>HINGE+.415:continue
            if not swept and np.min(r)>2.945:continue
            lbs.append((o.name,p,tri))
        return lbs
    def overlaps(A,B,totals,frame):
        if not len(A) or not len(B):return
        lo=np.array([np.min(p,axis=0) for _,p,t in B])
        hi=np.array([np.max(p,axis=0) for _,p,t in B])
        cached={}
        for tag,p,t in A:
            indices=np.where(np.all((np.max(p,axis=0)>=lo)&(np.min(p,axis=0)<=hi),axis=1))[0]
            if not len(indices):continue
            bv=BVHTree.FromPolygons(p,t,all_triangles=True)
            for j in indices:
                name2,q,f=B[j]
                if j not in cached:cached[j]=BVHTree.FromPolygons(q,f,all_triangles=True)
                if bv.overlap(cached[j]):
                    tot=name2+' / '+tag
                    if name2.startswith('MOUNTS_SLA.Split shoe') and tag.startswith('FOIL_LM.Mount'):
                        contact.append((frame,float(q[:,2].max()-p[:,2].min())))
                    if tot not in totals:totals[tot]=[frame,frame,0]
                    totals[tot][1]=frame
                    totals[tot][2]+=1
    totals={}
    contact=[]
    groups=[]
    coords=[]
    fr=[*range(0,19),*range(19,379,step)]
    for dt in fr:
        s.frame_set(-743+dt)
        if dt<=19:
            a,b=packs(moving,True),packs(fixed,False)
            z=moving.location.z
            if dt in (0,12,19):groups.append((dt,len(a),len(b)))
        delta=moving.location.z-z
        coords.append((dt,float(moving.location.z-LM)))
        shifted=[(n,p+(0,0,delta),t) for n,p,t in a]
        overlaps(shifted,b,totals,dt)
    print('SWEEP',len(totals),groups,sorted(totals.items())[:7],flush=True)
    return dict(groups=groups,frame_count=len(fr),last=coords[-1],intersections=totals,
                seat_error_m=max((abs(z) for dt,z in contact),default=0))


def crossing(s,step):
    """Per-frame evaluated triangles after bevels and shape keys.

    Exclude the four retained hinges from collisions of a panel with
    its own base. Test both vehicles against every moving panel. Keep
    the antenna moving through the end of its deployment after the cut.
    """
    csm=s.objects['SERVICE_CSM.Root']
    lm=s.objects['EAGLE_LM.Eagle']
    doors=[s.objects['PANELS_Door'+str(i)] for i in range(1,5)]
    def group(obs):
        return [ob for ob in obs if ob.type in ('MESH','CURVE') and not ob.name.startswith('LIFE_')]
    leaves=[group(door.children_recursive) for door in doors]
    other=group(csm.children_recursive)
    eagle=group(lm.children_recursive)
    dish=[ob for ob in other if ob.name.startswith('ARRAY_')]
    lower=group([ob for ob in s.objects if ob.name.startswith(('MOUNTS_SLA.Shear lip','MOUNTS_Collar'))])
    antenna=set(dish)
    hull=[ob for ob in other if ob not in antenna]
    results={}
    volumes={}
    static={}
    def bounds(objects):
        li=[]
        boxes=[]
        for ob in objects:
            ev=ob.evaluated_get(dg)
            if ev.hide_render:continue
            corners=np.asarray(ev.bound_box)
            tr=np.asarray(ev.matrix_world)
            if np.all(corners==-1):continue
            boxes.append(corners@tr[:3,:3].T+tr[:3,3])
            li.append(ob)
        b=np.asarray(boxes)
        return li,np.min(b,axis=1),np.max(b,axis=1)
    def bvh(ob):
        cache=static if ob in stationary else volumes
        if ob not in cache:
            v,tri=vertices(ob,dg,True)
            cache[ob]=BVHTree.FromPolygons(v,tri,all_triangles=True) if v is not None and len(tri) else None
        return cache[ob]
    def test(kind,A,B,f):
        a,lo,hi=A
        b,blo,bhi=B
        il=np.where(np.all((np.max(bhi,axis=0)>=lo)&(np.min(blo,axis=0)<=hi),axis=1))[0]
        for i in il:
            js=np.where(np.all((hi[i]>=blo)&(lo[i]<=bhi),axis=1))[0]
            for j in js:
                x,y=bvh(a[i]),bvh(b[j])
                if x and y and x.overlap(y):
                    k=kind+' '+a[i].name+' / '+b[j].name
                    if k not in results:results[k]=[f,f,0]
                    results[k][1]=f
                    results[k][2]+=1
    stationary=set(eagle+lower)
    frames=sorted(set([*range(12,40),*range(40,205,step),50,105,204]))
    for f in frames:
        s.frame_set(f)
        dg=bpy.context.evaluated_depsgraph_get()
        volumes.clear()
        if f==12:
            vehicle=bounds(eagle)
            lip=bounds(lower)
            print('CHECK OBJECTS',len(vehicle[0]),len(other),len(dish),[len(g) for g in leaves],flush=True)
        panels=[bounds(g) for g in leaves]
        booms=bounds(dish)
        skin=bounds(hull)
        test('CSM / LM',skin,vehicle,f)
        test('HGA / LM',booms,vehicle,f)
        for i,panel in enumerate(panels):
            test('panel / LM',panel,vehicle,f)
            test('panel / service',panel,skin,f)
            test('panel / HGA',panel,booms,f)
            test('panel / rim',panel,lip,f)
            for right in panels[i+1:]:test('panel pair',panel,right,f)
        if f in (12,13,19,35,55,75,105,130,160,204):
            print('TRIANGLES',f,len(results),list(results.items())[-4:],flush=True)
    return dict(frame_count=len(frames),last=frames[-1],intersections=results)


def kinematics():
    t=np.arange(0,FINAL_START,.02)
    s=np.array([relative(ti) for ti in t])
    v=np.diff(s)/.02
    g=INITIAL_GAP+relative(FINAL_START)
    assert abs(g-GAP_4)<1.e-7
    assert max(v)<.7*.3048+1.e-5
    assert abs(v[-1]+.030)<1.e-5
    return dict(peak_range_m=float(s.max()+INITIAL_GAP),peak_origin_travel_m=float(s.max()),
                peak_at_s=float(t[np.argmax(s)]),approach_speed_mps=INBOUND,departure_mps=OUTBOUND,
                checks=CHECKS,max_acceleration_mps2=float(np.max(np.abs(np.diff(v)))/.02),
                final_velocity_mps=float(v[-1]),gap_S4_m=g,times_s=[TURN_START,RETURN_START,FINAL_START,CAPTURE])


def folded(s):
    # Verify the installed, folded gear on the evaluated D model. Existing
    # welds, fabric overlaps and the pivot bearings are intentionally joined.
    # Test the rods and switch packs from the pivot up to their stow locks
    # against the hull, the diagonal bracing and every fork and crossbar.
    body=s.objects['FOIL_LM.Descent']
    dg=bpy.context.evaluated_depsgraph_get()
    names=['Front','Left','Aft','Right']
    gear=[s.objects['FOIL_LM.'+side+' gear'] for side in names]
    fixed=[]
    for root in body.children:
        if root not in gear:fixed.extend([root,*root.children_recursive])
    def geometry(items):
        return [o for o in items if o.type in ('MESH','CURVE') and not o.hide_render]
    def box(objects):
        v=np.array([apply(np.asarray(o.bound_box),o.matrix_world) for o in objects])
        return v.min(axis=1),v.max(axis=1)
    def tree(ob):
        v,t=vertices(ob,dg,True)
        if v is not None and len(t):return BVHTree.FromPolygons(v,t,all_triangles=True)
    fixed=geometry(fixed)
    out={}
    hits=[]
    for name,g in zip(names,gear):
        pad=s.objects['FOIL_LM.'+name+' pad joint']
        strut=s.objects['FOIL_LM.'+name+' primary']
        assert 'LM5_hinge' in g
        foot=strut.matrix_world@V((0,0,-lmrig.LENGTH))
        error=(foot-pad.matrix_world.translation).length
        assert error<1.e-5
        row=out[name]=dict(pad_radius_m=-pad.matrix_local.translation.y,pad_attachment_error_m=error)
        row['foot_angle_deg']=math.degrees(pad.rotation_euler.x)
        row['hinge_radius_m']=-strut.matrix_local.translation.y
        row['length_m']=(strut.matrix_world.translation-pad.matrix_world.translation).length
        assert abs(pad.rotation_euler.x-lmrig.ANGLE)<1.e-6
        assert abs(row['length_m']-lmrig.LENGTH)<1.e-5
        if name=='Front':continue
        pivot=s.objects['FOIL_LM.'+name+' Probe pivot']
        forks=[ob.matrix_world.translation for ob in g.children
               if ob.name.startswith('FOIL_Ply.Stow fork')]
        fork=sum(forks,V((0,0,0)))/2
        centre=pivot.matrix_world@V((0,0,-1.599))
        offset=g.matrix_world.to_3x3().inverted()@(fork-centre)
        row['clip_error_m']=(offset-V((0,.022,0))).length
        assert row['clip_error_m']<1.e-5
        bodyparts=set(pad.children_recursive)
        others=fixed+geometry([p for p in g.children_recursive if p not in bodyparts])
        lo,hi=box(others)
        for probe in geometry(pivot.children_recursive):
            pts=apply(np.asarray(probe.bound_box),probe.matrix_world)
            a=tree(probe)
            for j in np.where(np.all((pts.max(axis=0)>=lo)&(pts.min(axis=0)<=hi),axis=1))[0]:
                b=tree(others[j])
                if a and b and a.overlap(b):hits.append((probe.name,others[j].name))
    print('STOW',out,'intersections',hits[:16],flush=True)
    assert not hits,hits[:6]
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument('directory',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--step',type=int,default=2)
    p.add_argument('--geometry-only',action='store_true')
    p.add_argument('--ejection-only',action='store_true')
    args=p.parse_args(sys.argv[sys.argv.index('--')+1:])
    s=open_scene(args,'D.S2',12)
    out=pose(s)
    out['motion']=kinematics()
    out['folded']=folded(s)
    print('CLOSED',out,flush=True)
    # Check that the *area centroid* continues along a straight inertial
    # trajectory rather than following the tumble after hinge release.
    pins=[]
    centres=[]
    seats=[]
    lengths=[]
    doors=[s.objects['PANELS_Door'+str(i)] for i in range(1,5)]
    for f in range(12,106):
        s.frame_set(f)
        if f<=35:
            pins.append([list(o.matrix_local@PIVOT) for o in doors])
            for i in range(1,9):
                seat=s.objects['PANELS_Fit.Roller seat %02d'%i]
                tip=s.objects['MOUNTS_SLA.Sliding roller %02d'%i]
                a,b,c=[seat.matrix_world@seat.data.vertices[j].co for j in (0,1,7)]
                normal=(b-a).cross(c-a).normalized()
                seats.append(abs((tip.matrix_world.translation-a).dot(normal))-.018)
                lengths.append(tip.location.z)
        if f>=35:centres.append([list(o.matrix_local@center()) for o in doors])
    out['pivot_max_drift_m']=float(np.max(np.linalg.norm(np.array(pins)-pins[0],axis=-1)))
    out['roller_clearance_m']=min(seats),max(seats)
    out['rocker_m']=min(lengths),max(lengths)
    out['com_max_second_difference_m']=float(np.max(np.linalg.norm(np.diff(centres,n=2,axis=0),axis=-1)))
    s.frame_set(105)
    out['csm_travel_f105_m']=float(s.objects['SERVICE_CSM.Root'].matrix_local.translation.z-SM)
    out['separation_target_m']=drift((105-12)/24)
    t=SPANS[-1][1]
    out['turn']={'pitch_deg':pitch(t),'drift_m':drift(t),
                 'alignment':(attitude(t)@V((0,0,1)))[:]}
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    if not args.geometry_only:
        if not args.ejection_only:
            out['crossing']=crossing(s,args.step)
            args.output.write_text(json.dumps(out,indent=2)+'\n')
        s=open_scene(args,'D.S6',-743)
        s.frame_set(-745)
        dg=bpy.context.evaluated_depsgraph_get()
        # End rings of the flying sleeve and centre conductor, just before
        # the knife enters. Allow the designed 20 micrometre cut plane.
        stub,_=vertices(s.objects['MOUNTS_SLA.Flying stub'],dg)
        lead,_=vertices(s.objects['MOUNTS_SLA.Severed lead'],dg)
        centre=lead[-7*7*6:].reshape(7,7,6,3)[0,-1].mean(axis=0)
        out['unsevered_m']=float(np.linalg.norm(stub[-8:].mean(axis=0)-centre))
        print('KNIFE',out['unsevered_m'],flush=True)
        out['sweep']=sweep(s,args.step)
        args.output.write_text(json.dumps(out,indent=2)+'\n')
        assert not out.get('crossing',{}).get('intersections',{})
        assert all(k.startswith('MOUNTS_SLA.Split shoe') and ' / FOIL_LM.Mount' in k and b<=12
                   for k,(a,b,n) in out['sweep']['intersections'].items())
        assert out['sweep']['seat_error_m']<2.e-5
        assert out['unsevered_m']<2.7e-5
    assert out['bore_margin']>0 and out['clearance_to_liner'][0]>0
    assert out['pivot_max_drift_m']<5.e-6 and out['com_max_second_difference_m']<2.e-5
    assert min(seats)>0 and max(seats)<.001
    assert abs(out['csm_travel_f105_m']-out['separation_target_m'])<1.e-5
    print('QC COMPLETE',flush=True)


if __name__=='__main__':main()
