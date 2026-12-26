"""Independent dynamics and evaluated-blend checks for the two dock scenes.

python3 refine/check_formation.py
blender -b ... --python refine/check_formation.py -- build_dir new_F_build qa
"""
import json,sys
from pathlib import Path
from math import pi,hypot
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import formation_nav as n
from sunlight import lighting


def physics():
    # Free spring followed by independent RCS checks. Reintegrate
    # with a 250 us trapezoid. Compare 20 min with a nonlinear trajectory.
    p=np.array([n.LM_MASS,n.CM_MASS])
    v=np.array([n.LM_DV,n.CM_DV])
    assert abs(p[0]*v[0]-p[1]*v[1])<1.e-9
    pulse=[]
    for mass,burns,speed in zip(p,(n.EAGLE,n.COLUMBIA),v):
        on=sum(w for _,w,_ in burns)
        change=sum(a*w for _,w,a in burns)
        assert abs(change-speed)<1.e-6
        pulse.append(dict(mass_kg=mass,open_s=on,delta_mps=change,impulse_Ns=mass*change))
    h=.00025
    t=(np.arange(int(103./h))+.5)*h
    pos=[]
    for dv,burns in zip(v,(n.EAGLE,n.COLUMBIA)):
        w=np.minimum(pi/2.,t*n.REL/.254)
        u=dv*np.sin(w)
        for start,width,a in burns:u-=a*np.clip(t-start,0.,width)
        assert abs(u[-1])<1.e-7
        pos.append(np.cumsum(u)*h)
    gap=np.sum(pos,axis=0)
    times=[.5,1.,1.29,1.7,1.72,3.,4.2,46.,49.,59.,99.,103.]
    offsets=[[t,gap[round(t/h)-1],sum(n.planes(t))] for t in times]
    err=max(abs(b-c) for _,b,c in offsets)
    assert err<1.e-6
    # Check linearized radial solution against two independent Kepler
    # propagations. Use the same circular reference orbit and mid-burn
    # radial axis. This is a differential sanity check, not an orbit fit.
    mu=n.N**2*n.R**3
    q=np.array([[n.R,0.],[n.R,0.]])
    v0=np.array([[0.,n.N*n.R],[0.,n.N*n.R]])
    axis=n.N*n.SEP_WINDOW*.5
    force=-n.SEP_V/n.SEP_WINDOW*np.array([np.cos(axis),np.sin(axis)])
    h=.125
    def acc(q,t):
        a=-mu*q/np.linalg.norm(q,axis=1)[:,None]**3
        if t<n.SEP_WINDOW:a[1]+=force
        return a
    compare=[]
    for i in range(round(1200./h)):
        t=i*h
        v0+=.5*h*acc(q,t+.5*h)
        q+=h*v0
        v0+=.5*h*acc(q,t+.5*h)
        if t+h in [1.,4.,9.,120.,1200.]:
            theory=hypot(*n.radial(n.SEP_TIME+t+h))
            measured=np.linalg.norm(q[1]-q[0])
            compare.append([t+h,theory,measured])
    assert abs(compare[-1][1]-compare[-1][2])<2.
    assert abs(compare[2][1]-compare[2][2])<.001
    sun=[dict(get=t,longitude=lon,latitude=lat,**lighting(t,lon,lat)) for t,lon,lat in [
        (360720.,116.21,1.11),(362392.9,31.86,.99),(365774.,-140.2,-1.12),
        (369185.,39.39,1.02),(369939.9,23.47314,.67416)]]
    assert 10.6<sun[-1]['elevation_deg']<10.9
    return dict(maneuvers=pulse,contact_s=n.FREE,clear_mps=n.REL,braking=offsets,
                max_integration_error_m=err,sep_Hill_Kepler_m=compare,lighting=sun)


def coupling(src,key):
    import bpy
    from mathutils import Vector as V
    from shot import revise
    from check_boost import body,collisions
    from probe import NOSE,SEAT,WELL
    outward=key=='F.S1'
    filepath=src/key/('graded.blend' if outward else 'locked.blend')
    bpy.ops.wm.open_mainfile(filepath=str(filepath),use_scripts=False)
    scene=bpy.context.scene
    revise(key,scene)
    objs=scene.objects
    a=objs['BASE_Ascent' if outward else 'EAGLE_LM.Ascent']
    b=objs['BASE_CM' if outward else 'MIRROR_CSM.CM']
    mover=objs['PROBE_CSM.Probe']
    active=[o for o in objs if o.name.startswith('PROBE_')]
    passive=[o for o in objs if o.name.startswith('DROGUE_')]
    swept={}
    history=[]
    samples=([1,19,21,24,29,41,51,57,60,61,63,65,70,78,88,98,104,119] if outward
             else [1,10,19,24,31,33,34,35,36,37,39,41,50,70,90,121,169,175,177,178,179,180,185])
    for f in range(1,samples[-1]+1):
        scene.frame_set(f)
        transform=a.matrix_world.inverted()
        plane=transform@b.matrix_world@V((0,0,NOSE))
        tip=transform@mover.matrix_world@V((0,0,.680))
        gap=plane.z-SEAT
        head=tip.z-SEAT+WELL
        history.append([f,gap,head,hypot(tip.x,tip.y)])
        if f not in samples:continue
        dg=bpy.context.evaluated_depsgraph_get()
        left,right=[body(grp,dg,np.asarray(transform),(5.9,6.442)) for grp in (active,passive)]
        contacts=list(collisions(left,right)) if left and right else []
        for k in contacts:swept.setdefault(k,[]).append(f)
        print('JOINT',key,f,round(gap,6),round(head,6),len(contacts),*contacts[:1],flush=True)
    if outward:
        assert history[-1][2]>WELL
        sep=max(abs(gap-n.slip((f-19)/24.)) for f,gap,z,x in history)
    else:
        sep=abs(history[35][1]-.254)
        assert abs(history[179][1])<2.e-5
    assert sep<2.e-5,sep
    engaged=[row for row in history if (outward and row[0]<60) or (not outward and row[0]>=36)]
    error=max(max(abs(row[2]),row[3]) for row in engaged)
    assert error<2.e-5,error
    return dict(frames=history,max_plane_error_m=sep,max_pilot_error_m=error,overlap_samples=samples,
                cross_vehicle_contacts=swept)


if __name__=='__main__':
    result=physics()
    if '--' not in sys.argv:print(json.dumps(result,indent=2))
    else:
        first,second,qa=map(Path,sys.argv[sys.argv.index('--')+1:])
        for key,base in [('F.S1',second),('D.S5',first)]:
            result[key]=coupling(base,key)
            (qa/'formation.json').write_text(json.dumps(result,indent=2)+'\n')
        print('QC COMPLETE')
