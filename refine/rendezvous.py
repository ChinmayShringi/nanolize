"""CSM separation, transposition, capture and extraction.

A11 Mission Report tables 7-II / III, §4.4, §8.6.1; flight journal
003:17:00-003:24:04. The two compressed scenes are explicitly marked
on screen. Their short attitude holds and camera positions are inferred.
"""
import math
from math import pi,radians as rad,cos,sin

import bpy
from mathutils import Vector as V,Quaternion as Q,Matrix

from adapter import SM,LM
from probe import STROKE
from cabin import write_vectors,read_vectors
from retime import curves,set_curve

Z=V((0.,0.,1.))
X=V((1.,0.,0.))
CG=3.30
DV=.7*.3048
BURN=7.1
ROLL=2.0
SPANS=((20.,31.),(38.,45.),(50.,56.),(64.,70.),(78.,78.+180/1.75-30))
TURN_COUNT,RETURN_COUNT=238,124
CAPTURE=419.1
FINAL_START=CAPTURE-(71+35)/24
RETURN_START=FINAL_START-RETURN_COUNT*48/24
TURN_START=RETURN_START-TURN_COUNT*16/24
NOSE=6.97
FACE=LM+6.44
SHOULDER=STROKE
APPROACH=.030
INITIAL_GAP=SM+2*CG-FACE-NOSE
GAP_4=SHOULDER+APPROACH*(CAPTURE-FINAL_START)
TURN_CHECK=157.2
FINAL_CHECK=360.5
ACCEL=.060
EXTRACT_COUNT=182
EJECT_AT=67
EJECT=-743


def impulse(t,at,duration,increment):
    dt=max(0.,t-at)
    on=min(dt,duration)
    return increment*on*(dt-.5*on)/duration


def drift(t):
    # 0.7 ft/s over 7.1 seconds is the integral, not a step. The counter
    # was preloaded by 100 ft/s. Follow the small correction pair reported
    # at the debrief (§5.14). No usable continuous EMS trace survives here.
    return (impulse(t,0.,BURN,DV)+impulse(t,10.4,1.,-.2*.3048)
            +impulse(t,14.,.5,.1*.3048))


# Two symmetric checks with bounded RCS acceleration. For a rectangular
# pulse, the final displacement is the impulse times the interval since
# the *centroid* of the pulse. Solve for cruise velocity at the last cut.
OUTBOUND=.6*.3048
INBOUND=(GAP_4-INITIAL_GAP-drift(FINAL_START)
         +OUTBOUND*(FINAL_START-TURN_CHECK)+APPROACH*(FINAL_START-FINAL_CHECK))/(FINAL_CHECK-TURN_CHECK)
CHECKS=((TURN_CHECK,INBOUND-OUTBOUND),(FINAL_CHECK,-APPROACH-INBOUND))


def relative(t):
    return drift(t)+sum(impulse(t,mid-.5*abs(dv)/ACCEL,abs(dv)/ACCEL,dv) for mid,dv in CHECKS)


def clamp(x):return min(1.,max(0.,x))


def ease(x):
    x=clamp(x)
    return x*x*(3-2*x)


def pitch(t):
    # Preserve the mean pitch speed *in motion*. Four handoffs arrested
    # the commanded pitch before the automatic manoeuvre took hold. A
    # finite, continuous ramp at each stop prevents instantaneous torques.
    phi=0.
    for a,b in SPANS:
        dt=b-a
        ramp=min(.625,.07*dt)
        rate=1.75*dt/(dt-ramp)
        phi+=impulse(t,a,ramp,rate)-impulse(t,b-ramp,ramp,rate)
    return min(180.,max(0.,phi))


def attitude(t):
    # +pitch sends the nose along +Y and the hatch toward the stage.
    # Match the 60 deg relative roll and the reported two-degree index
    # error. Sign of the residual is a choice, magnitude is observed.
    a=rad(pitch(t))
    return Q(X,-a)@Q(Z,pi-a*(60+ROLL)/180.)


def move_keys(fc,new_time):
    keys=[(new_time(k.co.x),k.co.y) for k in fc.keyframe_points]
    if keys:set_curve(fc,keys)


def separate(scene):
    cs=scene.objects['SERVICE_CSM.Root']
    # Remove the 1.22 m/s editorial kick in shot_s2._departure as well
    # as the earlier 54-frame approximation underneath it.
    for fc in curves(cs):
        if fc.array_index==2:
            if fc.data_path=='location':
                set_curve(fc,[(f,SM+drift((f-12)/24)) for f in range(-8,219)])
            elif fc.data_path=='delta_location':
                set_curve(fc,[(-8,0.),(218,0.)])
    # Extend the near-transparent portion of the four aft jets, keeping
    # the original startup transient with the stagger of its four valves.
    for jet in 'ABCD':
        tail='S2.RCS.'+jet+'3'
        nozzle=scene.objects['LIFE_Free.'+tail]
        mat=bpy.data.materials['LIFE_EMIT_'+tail]
        for block in (nozzle,mat.node_tree):
            for fc in curves(block):
                move_keys(fc,lambda f:f+(12+24*BURN-66)*min(1.,max(0.,(f-20.)/46.)))
                if fc.data_path=='hide_render':
                    for kp in fc.keyframe_points:kp.interpolation='CONSTANT'
    # Deployment is mechanical. Activation (debrief §5.15) is later.
    # Give the arm the time it needs to pass the spent panels. Apollo 8
    # report table 8-II is a comparison for elapsed time, not LM-5 data.
    def deploy(f):
        if f<=50:return f
        return 50.+(f-50.)*140/46 if f<=96 else 190.+(f-96.)*14/9
    for target in ['ARRAY_CSM.HGA','ARRAY_HGA.Pitch','ARRAY_HGA.Index']:
        for fc in curves(scene.objects[target]):
            move_keys(fc,deploy)
    for key in bpy.data.shape_keys:
        if key.name.startswith('ARRAY_'):
            for fc in curves(key):
                move_keys(fc,deploy)
    print('SEPARATION',DV,BURN,drift(93/24),flush=True)


def setup(cam):
    cam.constraints.clear()
    cam.animation_data_clear()
    cam.data.animation_data_clear()
    cam.rotation_mode='QUATERNION'
    cam.data.type='PERSP'
    cam.data.sensor_fit='HORIZONTAL'
    cam.data.sensor_width=36.
    cam.data.shift_x=cam.data.shift_y=0.
    cam.data.dof.focus_object=None
    cam.data.dof.aperture_fstop=7.1


def aim(cam,eye,point,f,lens,angle):
    cam.location=eye
    cam.rotation_quaternion=(point-eye).to_track_quat('-Z','Y')@Q(Z,rad(90-angle))
    cam.data.lens=lens
    cam.data.dof.focus_distance=(point-eye).length
    cam.keyframe_insert('location',frame=f)
    cam.keyframe_insert('rotation_quaternion',frame=f)
    cam.data.keyframe_insert('lens',frame=f)
    cam.data.dof.keyframe_insert('focus_distance',frame=f)


def linear_cam(cam):
    for d in (cam,cam.data):
        for fc in curves(d):
            for k in fc.keyframe_points:k.interpolation='LINEAR'


def antenna(scene):
    # A virtual camera catches the rest of the same separation burn and
    # boom swing. These are the handles of S2 played at the native rate.
    cam=scene.camera
    setup(cam)
    for f in range(102,209):
        u=(f-106)/98.
        move=ease(u)
        eye=V((7.87-.23*u,-1.06-.98*u,.36+1.14*u))
        # Hold a little air above the foreshortened dishes and the panel.
        target=V((.93+.32*move,-.97-.38*move,1.40+1.35*move))
        aim(cam,eye,target,f,26.75-2.5*u,15.+2.1*u)
        cam.data.dof.aperture_fstop=6.3
    linear_cam(cam)


def pulse(scene,wide):
    # Remove the former asymmetric check in the shot built at 120 degrees.
    # Reuse its two optically thin SM jets in two opposing pairs (same
    # impulse on each quad). Shorten brightness for long exposures.
    for ob in scene.objects:
        if ob.name.startswith('LIFE_Free.'):
            ob.animation_data_clear()
            ob.hide_render=True
    (time,delta)=CHECKS[0 if wide else 1]
    start=TURN_START if wide else RETURN_START
    rate=24./(16 if wide else 48)
    moment=1.+(time-start)*rate
    duration=abs(delta)*rate/ACCEL
    a,b=moment-duration/2,moment+duration/2
    motor='3' if wide else '1'
    for j,tail in enumerate(('A1','C3')):
        src=scene.objects['LIFE_Free.S3.RCS.'+tail]
        for fc in curves(src.active_material.node_tree):
            if 'Emission' in fc.data_path:
                gain=.081 if wide else .059
                set_curve(fc,[(a-.34,0.),(a+.12,gain),(a+.38,gain*.44),
                              (b-.26,gain*.22),(b+.22,0.)])
        for i in (j,j+2):
            obj=src if i==j else src.copy()
            if i!=j:scene.collection.objects.link(obj)
            jet='SERVICE_CSM.Jet '+motor+('' if i==0 else '.%03d'%i)
            obj.parent=scene.objects[jet]
            obj.matrix_parent_inverse=Matrix.Identity(4)
            obj.location=(0,0,.254)
            for f,hide in ((a-2,True),(a-1,False),(b+1,True)):
                obj.hide_render=hide
                obj.keyframe_insert('hide_render',frame=f)
            for fc in curves(obj):
                for k in fc.keyframe_points:k.interpolation='CONSTANT'


def earth(scene,epochs):
    # Pin both endpoints of the packed S2/S4 ephemeris. Interpolate the
    # sightline with a midpoint estimate for gravitational curvature.
    # The spacecraft is already ~14,000 km from the planet centre.
    start=V((-8216825.,11046084.,-2678083.5))
    end=V((-7951736.5,13586321.,-4222458.))
    mid=(start+end)*.5
    accel=-3.986004418e14*mid/mid.length**3
    q0=Q((.23928836,-.20271797,.60285270,-.73363137)).normalized()
    q1=Q((.34112814,-.12041222,.56933737,-.73823249)).normalized()
    planet=scene.objects['EARTH_Atlas.Earth']
    write_vectors(planet,'location',[(f,start+(end-start)*(t/FINAL_START)
                                    +.5*t*(t-FINAL_START)*accel) for f,t in epochs])
    write_vectors(planet,'rotation_quaternion',[(f,q0.slerp(q1,clamp(t/FINAL_START)))
                                               for f,t in epochs])


def turn(key,scene):
    cs=scene.objects['SERVICE_CSM.Root']
    cam=scene.camera
    wide=key=='D.Turn'
    setup(cam)
    n=TURN_COUNT if wide else RETURN_COUNT
    xyz,qr,epochs=[],[],[]
    for f in range(-2,n+4):
        u=(f-1)/(n-1)
        t=TURN_START+(f-1)*16/24 if wide else RETURN_START+(f-1)*48/24
        epochs.append((f,t))
        pivot=V((0,0,SM+CG+relative(t)))
        q=attitude(t)
        qr.append((f,q))
        xyz.append((f,pivot-q@(CG*Z)))
        z=pivot.z+cs.parent.location.z
        if wide:
            h=z*.49-.83+1.25*ease((u-.25)/.39)
            eye=V((24+12*u,-12+4*u,h+6.4-12*u))
            aim(cam,eye,V((0.,.75,h)),f,32.-7.9*u,14.-2.5*u)
        else:
            # Begin over the LM shoulder. Steer toward the common docking
            # axis as the gap closes. The projected axis remains left to
            # right through the cut to the close-up on the probe.
            eye=V((6.64-1.18*u,-6.55+.76*u,-4.55+4.72*u))
            a=(V((0,0,-1.28))-eye).normalized()
            b=(V((0,0,z-.61))-eye).normalized()
            d=(.5*a+.50*b).normalized()
            lens=14.6+12.5*ease((u-.18)/.82)
            aim(cam,eye,eye+d*9.34,f,lens,15.5+8.5*u)
    write_vectors(cs,'location',xyz)
    write_vectors(cs,'rotation_quaternion',qr)
    linear_cam(cam)
    pulse(scene,wide)
    earth(scene,epochs)
    print('TRANSPOSITION',key,n,'clock',t,'pitch',pitch(t),'relative',relative(t),flush=True)


def terminal(scene):
    # The old cut jumped ahead 33.45 cm. Continue to the shoulder at
    # 0.030 m/s and remove the fast lateral arc on the final approach.
    # Preserve a slight correction in attitude without moving the probe
    # sideways through the walls of the receiving cone.
    cs=scene.objects['SERVICE_CSM.Root']
    cam=scene.camera
    root=Q(Z,rad(60+ROLL))@Q(V((0,1,0)),pi)
    xyz,qr=[],[]
    for f in range(-10,90):
        t=(f-1)/24
        g=GAP_4-APPROACH*t
        # At the end of the tracking shot, a few millimetres of lateral
        # offset are still allowed within the cone.
        u=ease((f-1)/71)
        r=Q(Z,rad(ROLL))@Q(X,rad(-.18*u))@Q(V((0,1,0)),rad(.11*u))@Q(Z,rad(.33*u-ROLL))@root
        off=V((.004*u,.009*u,0.))
        pt=V((0,0,FACE+g))+off
        xyz.append((f,pt-r@(NOSE*Z)))
        qr.append((f,r))
    write_vectors(cs,'location',xyz)
    write_vectors(cs,'rotation_quaternion',qr)
    for fc in curves(cam):
        if fc.data_path=='location' and fc.array_index==2:
            for k in fc.keyframe_points:k.co.y-=.152
            fc.update()


def roll_index(scene):
    cs=scene.objects['SERVICE_CSM.Root']
    rot=read_vectors(cs,'rotation_quaternion')
    frames=sorted(set(k.co.x for fc in curves(cs) if fc.data_path=='rotation_quaternion'
                      for k in fc.keyframe_points))
    samples=[(f,Q(Z,rad(ROLL))@Q(rot(f)).normalized()) for f in frames]
    write_vectors(cs,'rotation_quaternion',samples)


def extract(scene):
    # All release hooks share frame -743 in the packed scene. Transform
    # action times, also for the departing feet and the retained springs.
    # Planet and drifting fragments have only late post-release keys.
    # Avoid extrapolating those hundreds of frames before their epoch.
    seen=set()
    for ob in (*scene.objects,*bpy.data.shape_keys,*bpy.data.curves):
        if ob.name.startswith('LIFE_Free.'):
            ob.animation_data_clear()
            ob.hide_render=True
            continue
        if not ob.animation_data or not ob.animation_data.action:continue
        act=ob.animation_data.action
        if act in seen:continue
        seen.add(act)
        for fc in act.fcurves:
            if fc.range()[0]<-680:
                move_keys(fc,lambda f:(f-EJECT)/4+EJECT_AT)
                fc.extrapolation='CONSTANT'
    cam=scene.camera
    setup(cam)
    for f in range(-2,EXTRACT_COUNT+4):
        u=(f-1)/(EXTRACT_COUNT-1)
        stroke=impulse((f-EJECT_AT)/6.,0.,.52,.21)
        eye=V((9.19+1.38*u,-7.44-.6*u,-1.44+1.42*u))
        aim(cam,eye,V((.24,-.18,-2.26+.49*stroke)),f,40.8-6.24*u,16.)
    linear_cam(cam)
    print('EXTRACTION',len(seen),'synchronous actions',flush=True)


def restyle_probe(scene):
    """Rebuild probe head as TN D-6854 Fig. 8/A-4 broad dome + heavier support beams.

    Keep the tip plane exact at z = 0.6800 m (probe.NOSE datum) and stay clear
    of DROGUE_Fit.Capture seat (r_min = 0.076 m) and the 3 animated capture
    latches at -30, +90, +210 deg so check_formation.py stays contact-free.
    """
    from math import atan2,hypot,tau
    import numpy as np
    pilot=scene.objects.get('PROBE_CSM.Probe head | crowned pilot')
    if pilot is not None and pilot.type=='MESH':
        if pilot.data.users>1:pilot.data=pilot.data.copy()
        me=pilot.data
        mats=list(me.materials)
        # Build broad crowned spherical-cap dome (OD 136 mm -> r_max = 0.068 m,
        # 8 mm clear of DROGUE_Fit.Capture seat at 0.076 m; sphere R = 0.0769 m
        # centred at z = 0.6031 m so apex sits exact at z = 0.6800 m) with 3
        # crisp dark-recessed capture-latch slots at -30, +90, +210 deg.
        dark_slot=bpy.data.materials.new('Probe latch slot recess')
        dark_slot.use_nodes=True
        bs=next((n for n in dark_slot.node_tree.nodes if n.type=='BSDF_PRINCIPLED'),None)
        if bs:
            bs.inputs['Base Color'].default_value=(.015,.016,.018,1.)
            bs.inputs['Roughness'].default_value=.72
            bs.inputs['Metallic'].default_value=.15
        slot_mid=len(mats)
        mats.append(dark_slot)
        n_az=120
        R_sph,z_c=0.0769,0.6031
        profile=[
            (0.050,0.6250,0),(0.064,0.6250,0),(0.0680,0.6300,1),
            (0.0680,0.6390,2),(0.0668,0.6460,2),
            (math.sqrt(max(0.,R_sph**2-(0.6530-z_c)**2)),0.6530,2),
            (math.sqrt(max(0.,R_sph**2-(0.6600-z_c)**2)),0.6600,2),
            (math.sqrt(max(0.,R_sph**2-(0.6665-z_c)**2)),0.6665,1),
            (math.sqrt(max(0.,R_sph**2-(0.6720-z_c)**2)),0.6720,1),
            (math.sqrt(max(0.,R_sph**2-(0.6762-z_c)**2)),0.6762,3),
            (math.sqrt(max(0.,R_sph**2-(0.6788-z_c)**2)),0.6788,3),
            (math.sqrt(max(0.,R_sph**2-(0.6798-z_c)**2)),0.6798,3),
            (0.0001,0.6800,3),
        ]
        vv,ff,ids=[],[],[]
        slot_centers=(-pi/6.,pi/2.,7.*pi/6.)
        in_slot=[]
        for j,(r_nom,z,mid) in enumerate(profile):
            row_slot=[]
            for i in range(n_az):
                a=tau*i/n_az
                r=r_nom
                slotted=False
                # Carve 3 distinct recessed capture-latch windows (+/-19 deg) holding r=0.051 m
                if 0.626<=z<=0.665 and r_nom>0.051:
                    d_ang=min(abs((a-sc+pi)%tau-pi) for sc in slot_centers)
                    if d_ang<rad(19.5):
                        t_ang=max(0.,min(1.,(rad(19.5)-d_ang)/rad(2.5)))
                        t_z=max(0.,min(1.,(0.665-z)/0.005))
                        w=t_ang*t_z
                        r=r_nom+(0.0505-r_nom)*w
                        slotted=w>0.35
                vv.append((r*cos(a),r*sin(a),z))
                row_slot.append(slotted)
            in_slot.append(row_slot)
            if j>0:
                a0=(j-1)*n_az
                m_slot=min(mid,len(mats)-2) if len(mats)>1 else 0
                for i in range(n_az):
                    ni=(i+1)%n_az
                    ff.append((a0+i,a0+ni,a0+n_az+ni,a0+n_az+i))
                    is_dark=(in_slot[j-1][i] and in_slot[j-1][ni]) or (in_slot[j][i] and in_slot[j][ni])
                    ids.append(slot_mid if is_dark else m_slot)
        me.clear_geometry()
        me.from_pydata(vv,[],ff)
        for m in mats:me.materials.append(m)
        if ids:me.polygons.foreach_set('material_index',ids)
        me.polygons.foreach_set('use_smooth',np.ones(len(ff),bool))
        me.update()
        # Hide legacy proof-rub decals floating inside the old narrow nose
        for ob in scene.objects:
            if ob.name.startswith('PROBE_CSM.Probe head | proof rub'):
                ob.hide_render=True
    # Rebuild the three radial support beams (Capture strut | drawn*, originally
    # a 2-ring tube from z=0.037 to 0.2903 with r=0.018 m) as multi-ring sturdy
    # flanged structural beams (rx=0.029 m, ry=0.022 m -> ~1.6x visibly broader)
    # matching TN D-6854 Fig. 8/A-4, tapering smoothly back to r=0.018 m at ends.
    beams=0
    for ob in scene.objects:
        if ob.type=='MESH' and ob.name.startswith('PROBE_CSM.Capture strut | drawn'):
            if ob.data.users>1:ob.data=ob.data.copy()
            me=ob.data
            mats=list(me.materials)
            z0,z1=0.0370,0.2903
            n_z,n_c=22,32
            vv,ff=[],[]
            for j in range(n_z):
                u=j/(n_z-1)
                z=z0+(z1-z0)*u
                w=min(1.,(z-z0)/0.024,(z1-z)/0.024)
                w=w*w*(3.-2.*w)
                rx=0.0180*(1.+0.62*w)
                ry=0.0180*(1.+0.24*w)
                for i in range(n_c):
                    a=tau*i/n_c
                    # Slight superellipse (p=3) gives crisp structural beam flanks
                    ca,sa=cos(a),sin(a)
                    s_x=math.copysign(abs(ca)**.80,ca)
                    s_y=math.copysign(abs(sa)**.80,sa)
                    vv.append((rx*s_x,ry*s_y,z))
                if j>0:
                    a0=(j-1)*n_c
                    for i in range(n_c):
                        ni=(i+1)%n_c
                        ff.append((a0+i,a0+ni,a0+n_c+ni,a0+n_c+i))
            me.clear_geometry()
            me.from_pydata(vv,[],ff)
            for m in mats:me.materials.append(m)
            me.polygons.foreach_set('use_smooth',np.ones(len(ff),bool))
            me.update()
            beams+=1
        elif ob.type=='MESH' and ob.name.startswith('PROBE_CSM.Capture strut | signal lead'):
            if ob.data.users>1:ob.data=ob.data.copy()
            for v in ob.data.vertices:
                v.co.x+=0.010
            ob.data.update()
    if pilot is not None or beams:
        print('PROBE_HEAD dome r=68mm slots=3 beams=',beams,flush=True)


def polish_space_look(key,scene):
    """Environment, Earth ocean/cloud contrast, sin^2 Earthshine bounce, and
    compositor shadow-fill polish for D.S2..D.S6 (never touches spacecraft meshes/shaders)."""
    # 1) Deepen Earth's open ocean albedo toward authentic Apollo 70mm deep navy
    #    and lift sunlit cloud cores toward true white matching S-IVB paint.
    geo=bpy.data.materials.get('EARTH_Atlas.Geography')
    if geo and geo.use_nodes:
        for n in geo.node_tree.nodes:
            if n.type=='MIX_RGB' and n.blend_type=='MIX':
                c1=n.inputs['Color1'].default_value
                if abs(c1[0]-.0022)<.001 and abs(c1[2]-.020)<.004:
                    n.inputs['Color1'].default_value=(.0007,.0028,.0098,1.)
    cloud=bpy.data.materials.get('EARTH_Atlas.Cloud veil')
    if cloud and cloud.use_nodes:
        for n in cloud.node_tree.nodes:
            if n.type=='MIX_RGB' and n.blend_type=='MIX':
                c2=n.inputs['Color2'].default_value
                if abs(c2[0]-.279)<.02 and abs(c2[2]-.356)<.02:
                    n.inputs['Color2'].default_value=(.58,.62,.68,1.)
                    n.inputs['Color1'].default_value=(.07,.10,.16,1.)
    # 2) Physically scaled wide-disc Earthshine bounce from Earth's sunlit cloud
    #    hemisphere (SUN-type irradiance in W/m^2 + true Earth angular diameter:
    #    ~108 deg / 0.56 W/m^2 in D.S2 tapering by sin^2 angular radius down to
    #    ~42 deg / 0.05 W/m^2 in D.S6). Gently biases toward the visible sunlit
    #    Earth limb (still 150 deg opposite LOOK_Sun) so both lower SLA panels
    #    receive matching cool slate-blue Earthshine while vacuum shadows stay crisp.
    earth_ob=scene.objects.get('EARTH_Atlas.Earth')
    if earth_ob is not None and 'RDV_Earthshine' not in scene.objects:
        earth_spec={
            'D.S2':(.56,108.,.58),'D.Arm':(.44,98.,.52),'D.Turn':(.20,76.,.25),'D.S3':(.17,72.,.22),
            'D.S4':(.11,66.,.18),'D.S5':(.09,62.,.16),'D.Extract':(.06,48.,.12),'D.S6':(.05,42.,.10),
        }.get(key,(.12,64.,.20))
        scene.frame_set(max(1,scene.frame_current))
        edir=earth_ob.location.copy()
        if edir.length>1.:
            edir.normalize()
            cam_dir=scene.camera.matrix_world.translation.copy()
            if cam_dir.length>1.:
                cam_dir.normalize()
                edir=(edir+cam_dir*earth_spec[2]).normalized()
            ld=bpy.data.lights.new('RDV_Earthshine','SUN')
            ld.angle=rad(earth_spec[1])
            ld.color=(.72,.83,.98)
            ld.energy=earth_spec[0]
            ld.cycles.max_bounces=1
            lob=bpy.data.objects.new('RDV_Earthshine',ld)
            scene.collection.objects.link(lob)
            lob.location=edir*40.
            lob.rotation_euler=(-edir).to_track_quat('-Z','Y').to_euler()
            lob.visible_camera=False
            lob.visible_glossy=True
    # 3) Dial back extreme blue shadow-toe saturation in FILM_stock (~35% less blue
    #    cast in D.S4/D.S5 shadows, gentle shoulder for bright Earth clouds, subtle film grain).
    if scene.use_nodes and scene.node_tree:
        nt=scene.node_tree
        ns=nt.nodes
        speed_map={'D.S2':.017,'D.Arm':.016,'D.Turn':.013,'D.S3':.013,
                   'D.S4':.015,'D.S5':.014,'D.Extract':.012,'D.S6':.011}
        if 'FILM_stock_Toe' in ns:
            ns['FILM_stock_Toe'].inputs[1].default_value=.0024
        if 'FILM_stock_Speed' in ns and key in speed_map:
            ns['FILM_stock_Speed'].inputs[0].default_value=speed_map[key]
        if 'FILM_stock_Return' in ns:
            ns['FILM_stock_Return'].inputs[2].default_value=(.97,1.00,1.11,1.)
        if 'FILM_stock_Silver' in ns:
            ns['FILM_stock_Silver'].inputs[2].default_value=(.08,.18,.40,1.)
        if 'FILM_stock_Shoulder' in ns:
            ns['FILM_stock_Shoulder'].inputs[1].default_value=-.27
        grain=ns.get('FILM_lens_grain')
        noise_one=ns.get('FILM_lens_noise_one')
        if grain and noise_one and 'RDV_base_grain' not in ns:
            ped=.00018
            base_n=nt.nodes.new('CompositorNodeMixRGB')
            base_n.name=base_n.label='RDV_base_grain'
            base_n.blend_type='MULTIPLY'
            base_n.inputs[0].default_value=1.
            base_n.inputs[2].default_value=(ped,ped,ped*1.04,1.)
            nt.links.new(noise_one.outputs[0],base_n.inputs[1])
            add_n=nt.nodes.new('CompositorNodeMixRGB')
            add_n.name=add_n.label='RDV_base_grain_add'
            add_n.blend_type='ADD'
            add_n.inputs[0].default_value=1.
            targets=[l.to_socket for l in grain.outputs[0].links]
            nt.links.new(grain.outputs[0],add_n.inputs[1])
            nt.links.new(base_n.outputs[0],add_n.inputs[2])
            for t in targets:
                nt.links.new(add_n.outputs[0],t)
    # 4) Hide stationary close-up debris specks during the wide D.Turn timelapse
    if key=='D.Turn':
        for ob in scene.objects:
            if ob.name=='S3_Tape.Corner' or ob.name.startswith('MOTION_Foil.Loose seam'):
                ob.hide_render=True


def apply(key,scene):
    if key in ('D.Arm','D.S2'):separate(scene)
    if key=='D.Arm':antenna(scene)
    if key in ('D.Turn','D.S3'):turn(key,scene)
    if key=='D.S4':terminal(scene)
    if key in ('D.S4','D.S5'):restyle_probe(scene)
    if key in ('D.S5','D.S6','D.Extract'):roll_index(scene)
    if key=='D.Extract':extract(scene)
    polish_space_look(key,scene)
