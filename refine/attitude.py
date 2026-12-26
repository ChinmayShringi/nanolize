"""The same IMU/optical solution in both moving-site and moving-LM sets."""
from pathlib import Path
from functools import lru_cache
import numpy as np

TOUCH=2739.90
J1=TOUCH-316./24.
DAC=2657.5
START=J1-1014./24.


@lru_cache(maxsize=1)
def table():
    with np.load(Path(__file__).parent/'data'/'descent.npz') as f:
        data={k:f[k] for k in f.files}
    assert abs(data['j1']-J1)<1.e-8
    return data


def at(t):
    d=table()
    u=(np.asarray(t)-float(d['epoch']))/float(d['period'])
    i=np.clip(np.floor(u).astype(int),0,len(d['site'])-2)
    assert np.min(u)>=-1.e-6 and np.max(u)<len(d['site'])-1+1.e-6
    k=(u-i)[...,None]
    def mix(a):
        return a[i]+(a[i+1]-a[i])*k
    q=mix(d['q'])
    return mix(d['site']),q/np.linalg.norm(q,axis=-1,keepdims=True)


def at_j(frame):
    return at(J1+(np.asarray(frame)-1.)/24.)


def up(q):
    w,x,y,z=np.moveaxis(q,-1,0)
    return np.stack([2*(x*z+w*y),2*(y*z-w*x),1-2*(x*x+y*y)],-1)


def flight(t):
    """Include the terminal position correction solved for the probes.

    The offline fit and the impulse solver use the uncorrected input at().
    """
    p,q=at(t)
    j=(np.asarray(t)-J1)*24.+1.
    if np.max(j)<=105.:return p,q
    with np.load(Path(__file__).parent/'data'/'touch.npz') as f:
        r=f['handoff']
    assert np.max(j)<len(r)-5
    delta=np.stack([np.interp(j,np.arange(len(r))-4,k) for k in r.T],axis=-1)
    return p+delta,q


def mount(scene,spans):
    from retime import curves,set_curve
    root=scene.objects['BASE_SITE']
    pivot=scene.objects['BASE_ATTITUDE']
    assert root.parent==pivot and pivot.rotation_mode=='QUATERNION'
    assert len(curves(root))==3 and len(curves(pivot))==4
    f,t=[],[]
    for a,b,g in spans:
        s=np.r_[a-.46,a:b+1,b+.46]
        f.extend(s)
        t.extend(g+(s-a)/24.)
    p,q=flight(t)
    q[:,1:]*=-1
    for ob,values,attr in [(root,-p,'location'),(pivot,q,'rotation_quaternion')]:
        for fc in curves(ob):
            assert fc.data_path==attr
            set_curve(fc,list(zip(f,values[:,fc.array_index])))
    print('LM-5',round(t[0],3),round(t[-1],3),'from',p[0],'to',p[-1],flush=True)


def dac(scene):
    """Right-hand window. Retain a horizontal slice of the rotated film gate."""
    from mathutils import Matrix
    d=table()
    cam=scene.camera
    assert cam.parent is None and not len(cam.constraints)
    lens=cam.data
    for obj in [cam,lens]:
        obj.animation_data_clear()
    cam.rotation_mode='QUATERNION'
    cam.location=d['dac_origin']
    axes=d['dac_axes']*np.array([[1.,-1.,-1.]])
    cam.rotation_quaternion=Matrix(axes.tolist()).to_quaternion()
    lens.type='PERSP'
    lens.sensor_fit='HORIZONTAL'
    lens.sensor_width=36.
    lens.lens=float(d['lens'][3])*36./580.
    lens.shift_x=lens.shift_y=0.
    lens.clip_start=.012
    lens.dof.use_dof=True
    lens.dof.focus_object=None
    lens.dof.focus_distance=80.
    # Match a small gate's depth of field at the virtual sensor scale.
    lens.dof.aperture_fstop=23.
    lens.dof.aperture_blades=6
    print('16 MM',cam.name,tuple(cam.location),tuple(cam.rotation_quaternion),lens.lens,flush=True)


def footprint(p,axis,z):
    """Ground and local grade beneath a ~1.5 m exit. Near touchdown the
    effective emitting plane settles from an 11 cm to a 2 cm clearance.
    """
    axis=axis/axis[:,2:]
    h=0.
    for _ in range(5):
        loc=p-(p[:,2:]-np.asarray(h).reshape(-1,1))*axis
        x,y=loc[:,:2].T
        h=z(x,y)
    v=np.arange(12)*np.pi/6.
    ground=(4.*h+z(x[:,None]+.75*np.cos(v),y[:,None]+.75*np.sin(v)).sum(1))/16.
    u=np.clip((p[:,2]-ground-.225)/4.4,0.,1.)
    nominal=ground+.02+.09457*u*u*(3.-2.*u)
    # Aim along the broad west grade where a hollow would occult an
    # entire flat layer. Near the site let the split stone interrupt it.
    rise=sum(z(x-63.,y+dy) for dy in (-6.,0.,6.))/3.
    pitch=np.clip((rise-nominal)/63.,0.,.025)*np.clip((p[:,2]-10.)/13.,0.,1.)
    def smooth(v):
        return np.convolve(np.pad(v,(4,4),mode='edge'),
                           np.array([1,8,28,56,70,56,28,8,1])/256.,mode='valid')
    return np.stack([x,y,smooth(nominal)],axis=-1),smooth(pitch)


def stays(scene):
    """Straight forward RCS braces tucked against the cheek, as seen
    in AS11-40-5862. The sill and hood already carry attachment bosses.
    """
    from mathutils import Vector
    # The upper outboard lip of the right knee enclosure continued
    # beyond the pressure pane on the oblique 10 mm sight line. Fold
    # it towards the operator. Give the pinched inboard return depth.
    panel=scene.objects['CABIN_C.Knee panel']
    assert panel.location.x<0 and len(panel.data.vertices)==8
    for i,y in [(4,-1.773),(7,-1.735),(5,-1.7387),(6,-1.7237)]:
        corner=panel.data.vertices[i]
        assert corner.co.z>.47
        corner.co.y=y-panel.location.y
    panel.data.update()
    for suffix,sign in [('',1),('.001',-1)]:
        brace=scene.objects['HULL_E.Front brace'+suffix]
        assert abs(brace.scale.z-.27)<.0001 and brace.location.x*sign>1.
        for stem in ('Sill shoe','Quad stay','Lower stay','Stay knuckle','Cheek socket','Socket pin'):
            ob=scene.objects['HULL_I.'+stem+suffix]
            assert ob.location.x*sign>0
            ob.hide_render=True
        a=Vector((sign*.504,-1.961,3.515))
        b=Vector((sign*1.535,-1.480,4.782))
        u=(b-a).normalized()
        a-=u*.015
        b+=u*.009
        brace.location=(a+b)*.5
        brace.rotation_mode='QUATERNION'
        brace.rotation_quaternion=(b-a).to_track_quat('Z','Y')
        z=[v.co.z for v in brace.data.vertices]
        brace.scale.z=(b-a).length/(max(z)-min(z))


def expose(scene):
    """Expose for the sunlit mare on the fixed DAC, including its
    shaded jamb. Hold grading keys inherited from the late dust pass.
    """
    from retime import curves
    def hold(ob,f):
        for fc in curves(ob):
            v=fc.evaluate(f)
            for k in fc.keyframe_points:
                k.co.y=v
                k.interpolation='LINEAR'
            fc.update()
    for ob in scene.objects:
        if ob.type=='LIGHT' and ob.data.type=='AREA':
            hold(ob.data,200.)
            if ob.data.animation_data:ob.data.animation_data_clear()
            ob.data.energy*=.048
    for name in ('MARE_G.Tranquility','MARE_G.Split stone'):
        hold(scene.objects[name].active_material.node_tree,10.)
    hold(scene.node_tree,12.)
