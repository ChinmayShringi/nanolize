"""LOI-1. Resolve a short sewn length of webbing under SPS acceleration.

The original hatch has 269 sections of 52 vertices each plus the fold,
the turned hem, fibres and stitches. Integrate the centreline with an
inextensible chain. Transport the whole cross-section by shortest rotation.
"""
import math
import numpy as np
import bpy
from mathutils import Vector as V,Quaternion as Q
from retime import set_curve

MASS=96061.6*.45359237
ACCELERATION=20500.*4.4482216152605/MASS
START=15
DURATION=64
COUNT=24
SUB=12
AXIS=np.array([0.,math.sin(math.radians(33)),math.cos(math.radians(33))])


def resample(v):
    s=np.r_[0.,np.linalg.norm(v[1:]-v[:-1],axis=1).cumsum()]
    scale=np.linspace(0.,s[-1],COUNT+1)
    return np.array([np.interp(scale,s,row) for row in v.T]).T


def travel(path):
    # Metric integration at 288 Hz. Damped in the cabin frame due to air
    # and internal flexure. Link and bend constraints, fixed at ferrule.
    rest=np.diff(path,axis=0)
    length=np.linalg.norm(rest,axis=1)
    p=path.copy()
    dt=1./(24*SUB)
    previous=path.copy()
    previous[:,0]+=dt*.011*np.linspace(0.,1.,COUNT+1)**1.5
    blend=np.linspace(0.,1.,COUNT+1)**1.02
    out=[]
    error=0.
    for frame in range(-2,DURATION+4):
        for step in range(SUB):
            phase=max(0.,min(1.,(frame-START+step/SUB)/3.36))
            force=-AXIS*ACCELERATION*phase**2*(3.-2.*phase)
            x=p.copy()
            p+=(p-previous)*math.exp(-dt*2.86)+force*dt*dt
            p+=dt*dt*11.*(path-p)*(1-blend[:,None])
            previous=x
            for k in range(14):
                p[:2]=path[:2]
                if k<5:
                    # Curvature penalty approximating a limp, sewn strap.
                    bend=(p[:-2]+p[2:])*.5-p[1:-1]
                    p[2:-1]+=.012*bend[1:]
                for offset in (0,1):
                    delta=p[offset+1::2]-p[offset:-1:2]
                    correction=delta*(1-length[offset::2,None]/np.linalg.norm(delta,axis=1)[:,None])
                    p[offset:-1:2]+=.5*correction
                    p[offset+1::2]-=.5*correction
                    p[:2]=path[:2]
        # Final constraint pass from the clamped end.
        d=np.diff(p,axis=0)
        d*=length[:,None]/np.linalg.norm(d,axis=1)[:,None]
        pose=np.vstack((p[0],p[0]+np.cumsum(d,axis=0)))
        error=max(error,float(max(abs(np.linalg.norm(np.diff(pose,axis=0),axis=1)-length))))
        out.append((frame,pose))
    assert error<1.e-7
    print('LOI',round(ACCELERATION,4),'m/s^2; tape length',length.sum(),
          'end positions',*[tuple(a[-1].round(5)) for f,a in out if f in (1,15,26,49,64)],flush=True)
    return out


def bind(points,base):
    # Closest segment in the reference pose; the stitched return shares
    # the final moving frame rather than receiving its own forces.
    delta=base[1:]-base[:-1]
    rel=points[:,None,:]-base[None,:-1,:]
    v=np.sum(rel*delta[None,:,:],axis=2)/np.sum(delta*delta,axis=1)
    v=np.clip(v,0.,1.)
    distance=np.sum((rel-v[:,:,None]*delta[None,:,:])**2,axis=2)
    j=np.argmin(distance,axis=1)
    a=np.clip(j+v[np.arange(len(j)),j],0,COUNT-.00001)
    i=np.floor(a).astype(int)
    return i,(a-i)[:,None]


def tangent(pose):
    t=np.gradient(pose,axis=0)
    return t/np.linalg.norm(t,axis=1)[:,None]


def keys(ob,points,base,poses):
    i,w=bind(points,base)
    rel=points-base[i]*(1-w)-base[i+1]*w
    tang=tangent(base)
    ob.shape_key_clear()
    ob.shape_key_add(name='Stowed',from_mix=False)
    bank=ob.data.shape_keys
    bank.use_relative=False
    for f,pose in poses:
        transform=np.asarray([V(v).rotation_difference(V(u)).to_matrix()
                              for v,u in zip(tang,tangent(pose))])
        r=np.einsum('ijk,ik->ij',transform[i]*(1-w[:,:,None])+transform[i+1]*w[:,:,None],rel)
        p=pose[i]*(1-w)+pose[i+1]*w+r
        block=ob.shape_key_add(name='LOI '+str(f),from_mix=False)
        block.interpolation='KEY_LINEAR'
        block.data.foreach_set('co',np.ascontiguousarray(p,dtype='f').ravel())
        bank.eval_time=block.frame
        bank.keyframe_insert('eval_time',frame=f)
    for fc in bank.animation_data.action.fcurves:
        for k in fc.keyframe_points:k.interpolation='LINEAR'


def apply(scene):
    source=53
    scene.frame_set(source)
    graph=bpy.context.evaluated_depsgraph_get()
    tape=scene.objects['LIFE_Tape.Out']
    actors={}
    for o in scene.objects:
        if not o.name.startswith('LIFE_') or o.type!='MESH' or not o.data.shape_keys:continue
        assert o.matrix_basis.to_quaternion().angle<.0001
        g=o.evaluated_get(graph)
        v=np.empty((len(o.data.vertices),3),'f')
        g.data.vertices.foreach_get('co',v.ravel())
        actors[o]=v.astype('d')
    assert len(actors)>=4 and tape in actors
    path=resample(actors[tape].reshape(269,52,3).mean(axis=1))
    # No coast cut or celestial rotation reset in this exposure.
    for action in bpy.data.actions:
        if action.users:
            for curve in action.fcurves:
                x=curve.evaluate(source)
                set_curve(curve,[(0,x),(DURATION+1,x)])
    scene.frame_end=DURATION
    poses=travel(path)
    for o,vertices in actors.items():keys(o,vertices,path,poses)
    moon=scene.objects['MOON_M98.Moon']
    position=moon.location.copy()
    direction=position.normalized()
    moon.animation_data_clear()
    # Place the changing limb in the lower quadrant of the port. Preserve
    # the angular relationship between the patch and the incoming sunlight.
    up=V((0,1,0))
    sweep=Q(up.cross(direction).normalized(),math.radians(21.3))
    direction=sweep@direction
    # The horizon is a reconstruction, not a photogrammetric match.
    # Use a low, slightly descending pass and a retrograde SPS attitude.
    right=(V(AXIS)-direction*V(AXIS).dot(direction)).normalized()
    camera=scene.camera
    camera.animation_data_clear()
    camera.data.animation_data_clear()
    camera.rotation_mode='QUATERNION'
    d=camera.data
    d.sensor_width=36
    d.lens=40.
    d.shift_x=d.shift_y=0.
    d.dof.focus_object=None
    d.dof.aperture_fstop=15.
    d.dof.use_dof=True
    for f in range(-1,DURATION+3):
        t=(f-START)/24
        u=(f-1)/(DURATION-1)
        moon.location=direction*(1737400.+156000.-323.*t)+right*(2410.*t)
        moon.keyframe_insert('location',frame=f)
        pulse=math.exp(-max(0,t)*5.)*max(0.,min(1.,t*24.))
        aim=V((.062+.044*u,0.,.021-.001*u))
        p=V((.101+.012*u,-.396+.004*u,.021))
        p+=V((.000451*math.sin(53*t),.000637*math.sin(48*t),.000463*math.sin(72*t)))*pulse
        camera.location=p
        camera.rotation_quaternion=(aim-p).to_track_quat('-Z','Y')@Q(V((0,0,1)),.021)
        camera.keyframe_insert('location',frame=f)
        camera.keyframe_insert('rotation_quaternion',frame=f)
        # Open focused cleanly on the crisp cratered lunar horizon (matching E.S4),
        # then pull helical-diopter focus smoothly onto the swinging webbing strap
        # as the SPS engine ignites at f15..f28.
        rack=min(1.,max(0.,(f-15.)/13.))
        rack=rack*rack*(3.-2.*rack)
        near_d=.224+.006*u
        d.dof.focus_distance=1./((1.-rack)/120.+rack/near_d)
        d.dof.keyframe_insert('focus_distance',frame=f)
    scene.frame_set(1)
