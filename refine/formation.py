"""LM-5 and CSM-107, from ring release to separation over the near side.

Four independent camera setups reuse the original physical spacecraft.
Meters from the mated ring plane, Z up at GET 100:12:00. For each
undocking excerpt integrate the axial impulse before placing the models.
"""
from math import pi,radians as rad,cos,sin
import bpy
from mathutils import Matrix,Quaternion as Q,Vector as V
import numpy as np
from cabin import X,Y,Z,read_vectors,write_vectors
from retime import sample_action,timeline,curves
from rendezvous import setup,linear_cam
from window import view
import hardware,probe,azimuth,formation_nav as nav

# Relative to 100:12:00, inclusive frames
CUTS={'F.S1':(-.75,119),'F.Clear':(46.,70),'F.S2':(99.,70),
      'F.Window':(361.,144),'F.S3':(403.,88),'F.S4':(455.,105),
      'F.Inverted':(1529.75,204),'F.Goodbye':(1614.75,144),
      'F.Depart':(nav.SEP_TIME-1.,268)}
R0=Q(Y,rad(84.)) @ Q(Z,rad(-89))
AXIS=R0@Z
LOS=V((cos(rad(18)),0.,-sin(rad(18))))
SEAT=probe.SEAT
NOSE=probe.NOSE
ROLLED=Q(Z,rad(60+probe.ROLL)) @ Q(Y,pi)


def track(ob,rows):
    pos=[]
    att=[]
    for f,p,q in rows:
        pos.append((f,p))
        if att and att[-1][1].dot(q)<0:q=-q
        att.append((f,q))
    write_vectors(ob,'location',pos)
    write_vectors(ob,'rotation_quaternion',att)


def moon(scene,samples):
    obj=scene.objects['BASE_Moon']
    write_vectors(obj,'location',[(f,nav.R*V(nav.down(t))) for f,t in samples])


def shotcam(cam,f,eye,point,up,roll):
    q=view(point-eye,up)@Q(Z,rad(roll))
    if q.dot(cam.rotation_quaternion)<0:q=-q
    cam.rotation_quaternion=q
    cam.location=eye
    cam.data.dof.focus_distance=(point-eye).length
    cam.keyframe_insert('location',frame=f)
    cam.keyframe_insert('rotation_quaternion',frame=f)
    cam.data.dof.keyframe_insert('focus_distance',frame=f)


def jets(scene,key,cam_frames):
    # Remap nozzle aperture, irradiance, expanding gas and reflection
    # together. The SM imparts +X on trim, then -X at SEP. All jets
    # point *away* from their thrust direction.
    if key=='F.Depart':
        a=25.
        b=a+nav.SEP_WINDOW*24
        xs=[0.,a-2.,a,a+2.,b-2.,b,b+1.,cam_frames+1.]
        ys=[0.,14.,16.,18.,20.,23.,24.,70.]
    elif key=='F.Inverted':
        xs=[0.,cam_frames+1.]
        ys=[0.,0.]
    else:
        seq=nav.EAGLE if key=='F.Clear' else nav.COLUMBIA
        xs=[0.,16.,25.,30.,39.,45.,45.+seq[-1][1]*24.,71.]
        ys=[0.,16.,23.,30.,37.,45.,51.,71.]
    samples=timeline([(0,cam_frames+1,lambda t:float(np.interp(t,xs,ys)))])
    for i in range(4):
        mouth=scene.objects[f'LIFE_F.Check {i+1}']
        lamp=scene.objects[f'S2_Valve {i+1}']
        if key!='F.Clear':
            num='1' if key=='F.Depart' else '3'
            jet=scene.objects['SERVICE_Jet '+num+('' if i==0 else f'.{i:03d}')]
            assert jet.parent.name=='SERVICE_Quad '+'ABCD'[i]
            for ob,d in [(mouth,.254),(lamp,.333)]:
                ob.parent=jet
                ob.matrix_parent_inverse=Matrix.Identity(4)
                ob.location=d*Z
                ob.rotation_mode='QUATERNION'
                ob.rotation_quaternion=Q(X,pi)
        sample_action(lamp.data,samples,trans=lambda fc,f,v:.42*v)
        sample_action(mouth,samples)
        for ob in mouth.children:sample_action(ob,samples)
    tree=bpy.data.materials['LIFE_EMIT_Expansion'].node_tree
    sample_action(tree,samples)
    for node in tree.nodes:
        if node.type=='EMISSION':
            s=node.inputs['Color']
            if not s.is_linked:
                s.default_value=(*(v*.38 for v in s.default_value[:3]),1.)
            else:
                trim=tree.nodes.new('ShaderNodeVectorMath')
                trim.operation='SCALE'
                trim.inputs[3].default_value=.38
                tree.links.new(s.links[0].from_socket,trim.inputs[0])
                tree.links.new(trim.outputs[0],s)


def brake(scene,key,samples):
    cam=scene.camera
    lm,csm=(scene.objects[n] for n in ('BASE_Eagle','BASE_Columbia'))
    lm_rows=[]
    cm_rows=[]
    if key=='F.S1':
        # Follow the pilot all the way out of the throat. At f88 its
        # tip is still inside. Continue the existing dolly into space.
        cam.data.lens=35.5
        for fc in (*curves(cam),*curves(cam.data)):
            fc.extrapolation='LINEAR'
    if key=='F.S2':
        cam.data.lens=30.5
        cam.data.shift_x=.050
        cam.data.shift_y=-.031
    if key=='F.Clear':
        setup(cam)
        cam.data.lens=48.
    for f,t in samples:
        u=(f-1.)/69.
        q=R0@Q(Z,rad(-.105*t))
        r=q@ROLLED
        if key=='F.S2':
            q=q@Q(Z,rad(16.+4.4*u+.65*probe.ease(u)))
            r=r@Q(X,rad(1.2+.28*u))
        dl,dc=nav.planes(t)
        l=-dl*AXIS-q@(SEAT*Z)
        c=dc*AXIS-r@(NOSE*Z)
        lm_rows.append((f,l,q))
        cm_rows.append((f,c,r))
        if key=='F.Clear':
            target=l+q@V((1.,-.62,4.46))
            eye=l+q@V((7.95-1.12*u,-8.45-.72*u,7.3-.95*u))
            shotcam(cam,f,eye,target,q@Z,9.-4.*u)
    track(lm,lm_rows)
    track(csm,cm_rows)
    if key=='F.Clear':linear_cam(cam)
    if key!='F.S1':jets(scene,key,70)
    print('UNMATE',key,'m',nav.planes(samples[4][1]),nav.planes(samples[-5][1]),flush=True)


def inspect(scene,key,samples):
    # The beacon was tested while the vehicles were on station. By
    # 100:19:04 it was off. Put the flash before the new yaw maneuver.
    if key=='F.Window':
        import window
        window.apply(scene)
        return
    if key=='F.S4':return
    scene.camera.data.lens=20.6
    lm=scene.objects['BASE_Eagle']
    p0=read_vectors(lm,'location')
    q0=read_vectors(lm,'rotation_quaternion')
    q=Q(q0(45)).normalized()@Q(Z,rad(67.))
    fixes=[]
    for f,t in samples:
        k=Q(q0(f)).normalized()
        p=V(p0(f))+k@(3.*Z)
        fixes.append((f,p-q@(3.*Z),q.copy()))
    track(lm,fixes)


def matte_nozzle(scene):
    """Apply uniform dark matte charcoal silicide-coated niobium finish to ALL DPS bell slots across F.*."""
    from fields import Field
    seen={}
    for name in ('KEEL_DPS outside','KEEL_DPS inside','KEEL_DPS roll','KEEL_DPS rim detail'):
        ob=scene.objects.get(name)
        if ob is None or ob.type!='MESH':continue
        for slot in ob.material_slots:
            orig=slot.material
            if orig is None:continue
            if orig.name not in seen:
                m=orig.copy()
                if m.use_nodes:
                    g=Field(m)
                    surf=next((n for n in g.n if n.type=='BSDF_PRINCIPLED'),None)
                    if surf is not None:
                        for label,op,limit in (('Roughness','MAXIMUM',.86),('Metallic','MINIMUM',.04)):
                            s=surf.inputs[label]
                            g.set(s,g.math(op,g.src(s),limit))
                        col=surf.inputs['Base Color']
                        if col.is_linked:
                            sc=g.node('VectorMath')
                            sc.operation='SCALE'
                            sc.inputs[3].default_value=.075
                            g.set(sc.inputs[0],col.links[0].from_socket)
                            g.set(col,sc.outputs[0])
                        else:
                            col.default_value=(*(v*.075 for v in col.default_value[:3]),1.)
                seen[orig.name]=m
            slot.material=seen[orig.name]


def apply(key,scene):
    assert scene['coupling']=='D.S5'
    hardware.apply(key,scene)
    matte_nozzle(scene)
    if key in ('F.S1','F.Goodbye'):
        from rendezvous import restyle_probe
        restyle_probe(scene)
    azimuth.floodlight(scene)
    epoch,n=CUTS[key]
    scene.frame_end=n
    scene['GET_at_1']=360720.+epoch
    samples=[(f,epoch+(f-1)/24.) for f in range(-3,n+5)]
    assert probe.STROKE==nav.STROKE
    positions=([(f,min(probe.STROKE,nav.slip(t))) for f,t in samples] if key=='F.S1'
               else [(0,probe.STROKE),(n+5,probe.STROKE)])
    probe.sleeve(scene,positions,True)
    moon(scene,samples)
    if key in ('F.S1','F.S2','F.Clear'):
        brake(scene,key,samples)
    elif key in ('F.Window','F.S3','F.S4'):
        inspect(scene,key,samples)
    else:parting(scene,key,samples)
    import mare
    mare.align(scene,key,samples)
    scene.frame_set(1)


def frame(z,y):
    z=z.normalized()
    x=y.cross(z).normalized()
    return Matrix((x,z.cross(x),z)).transposed().to_quaternion()


def parting(scene,key,samples):
    # The thrust vector at SEP is down in the local vertical at mid-burn.
    # The two craft have an along-track offset to keep the exhaust clear.
    # A progression of three inferred cameras: looking up toward the
    # deployed legs, looking back down at Columbia, then a two-shot.
    cam=scene.camera
    setup(cam)
    n=scene.frame_end
    lm=scene.objects['BASE_Eagle']
    cm=scene.objects['BASE_Columbia']
    at=nav.SEP_TIME+.5*nav.SEP_WINDOW
    vertical=V(nav.down(at))
    travel=Y.cross(vertical)
    # Orient the CSM windows toward Eagle. The LM front faces the
    # CSM. AP11TCDB §8.2.33 gives a 7-degree change in SEP attitude.
    forward=(vertical+travel*.207+Y*.066).normalized()
    # Observer convention: 0.0 deg bank puts the LM belly up in
    # the CSM view when the CSM hatch points at the lunar horizon.
    q0=frame(travel,-forward)@Q(Y,rad(7.))
    r0=frame(-vertical,travel)@Q(Z,rad(-13.))
    if key=='F.Inverted':
        scene.frame_set(1)
        pane=scene.objects['CONE_Aperture.011']
        offset=cm.matrix_world.inverted()@pane.matrix_world
        for ob in pane.children:
            if 'Rendezvous glass' in ob.name:ob.hide_render=True
        cam.data.clip_start=.012
        cam.data.dof.aperture_fstop=3.8
    lm_rows=[]
    cm_rows=[]
    for f,t in samples:
        u=(f-1.)/(n-1)
        down=V(nav.down(t))
        dir=Y.cross(down)
        delta=t-at
        x,y=nav.radial(t)
        # Residual drift is bounded by 0.1 ft/s during station keeping.
        # Coast in the shared inertial frame until the burn.
        center=forward*(20.8+.003*min(0.,delta))
        center+=-x*down+y*dir
        q=q0@Q(Z,rad(delta*.017))
        r=r0@Q(Z,rad(-delta*.011))
        l=q@(-3.*Z)
        c=center-r@(3.2*Z)
        lm_rows.append((f,l,q))
        cm_rows.append((f,c,r))
        if key=='F.Inverted':
            # Near the CM, turned back toward the LM. Keep the
            # four footpads and the three extended probes in shot.
            point=q@V((.74-.69*u,0.,-.48+.52*u))
            w=Matrix.LocRotScale(c,r,None)@offset
            eye=w.translation-.116*(point-w.translation).normalized()
            eye+=w.to_quaternion()@V((-.014+.009*u,0.,.029))
            up=-travel
            cam.data.lens=26.
            shotcam(cam,f,eye,point,up,8.-3.*u)
        elif key=='F.Goodbye':
            # Angular diameter ~13 degrees, comparable to the CSM
            # in the lunar module window photographs AS11-37-5444/45.
            eye=l+q@V((.62,-2.23,4.35))
            target=center+r@V((-.32+.74*u,.25-.35*u,1.6))
            cam.data.lens=39.
            shotcam(cam,f,eye,target,travel,-10.+3.*u)
        elif key=='F.Depart':
            # A slow, clear pull away with the LM in the foreground.
            eye=(.28-.45*u)*center+(1.-.1*u)*29*Y-(.57-.32*u)*27*travel
            target=center*(.49-.09*u)
            cam.data.lens=26.
            shotcam(cam,f,eye,target,-travel,-16.+2.*u)
            cam.data.dof.focus_distance=27.
            cam.data.dof.keyframe_insert('focus_distance',frame=f)
        else:raise ValueError(key)
    track(lm,lm_rows)
    track(cm,cm_rows)
    linear_cam(cam)
    if key=="F.Inverted":scene.view_settings.exposure+=.95
    if key=='F.Depart':
        tree=scene.node_tree
        node=tree.nodes['LOOK_Highlands']
        rgb=node.inputs[2]
        assert not rgb.is_linked
        rgb.default_value=(*(v*2.85 for v in rgb.default_value[:3]),1.)
        scene.view_settings.exposure+=.29
    if key!='F.Goodbye':jets(scene,key,n)
