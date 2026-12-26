"""One set of tunnel hardware on both sides of the translunar coast.

Block II AOH §2.13, esp. 2.13-12 (maximum 10 in telescope stroke).
TN D-6854 Figs. A4-A13, extension switches at 0.75 and 9.25 inches.
Keep the same capture well, conical guide, toggle and anvil in D and F.
Re-solve the geometry between the moving head and the fixed tripod. Do
not squash the metal parts to change the stroke.
"""
from math import radians,atan2,sin,cos
from mathutils import Vector as V,Quaternion as Q
from retime import curves,set_curve
from cabin import read_vectors,write_vectors,Z
from adapter import LM

STROKE=10*.0254
WELL=.390
OLD=.680-WELL
NOSE=6.97
ROLL=2.
SEAT=6.440


def ease(x):
    x=min(1.,max(0.,x))
    return x*x*(3.-2.*x)


def update(obj,kind,axis,pairs):
    fc,=[fc for fc in curves(obj) if fc.data_path==kind and fc.array_index==axis]
    set_curve(fc,pairs)


def sleeve(scene,steps,outward):
    objects=scene.objects
    def part(name,i=0):
        return objects['PROBE_CSM.'+name+('' if not i else f'.{i:03d}')]
    bore=part('Probe')
    update(bore,'location',2,[(f,NOSE-OLD+d) for f,d in steps])
    update(part('Guide tube | relay'),'location',2,[(f,-.5*(OLD-d)) for f,d in steps])
    # The shock and swivel are separate articulated telescopes. Work
    # in the radial plane of each arm in mm, as in D/region_probe.
    rest=atan2(196,-286)
    for i in range(3):
        arm=part('Capture strut | attitude',i)
        existing=next(iter(curves(arm)))
        modeled=[]
        extend=[]
        lengths=[]
        for f,d in steps:
            compression=(OLD-d)*1000.
            # Keep the brief, asymmetric catch transient on the inbound
            # trip. A released probe gets no impact on outbound extension.
            phase=radians(1.6)*compression/(OLD*1000)
            if not outward and len(steps)>2:
                phase+=existing.evaluate(f)-rest-radians(1.6)*ease((f-36)/144)
            x=74+196*cos(phase)-286*sin(phase)
            z=508-196*sin(phase)-286*cos(phase)
            modeled.append((f,rest+phase))
            lengths.append((f,x-337,z+335-compression,-152,515-compression))
            extend.append((f,ease((d-.185)/(.23495-.185))))
        set_curve(existing,modeled)
        for k,(name,middle) in enumerate([('Swivel',67.75),('Damper',89.)]):
            a,b,c=[],[],[]
            for row in lengths:
                f=row[0]
                dx,dz=row[2*k+1:2*k+3]
                dist=(dx*dx+dz*dz)**.5
                a.append((f,atan2(dx,dz)))
                b.append((f,(.5*dist+middle)*.001))
                c.append((f,dist*.001))
            update(part(name+' | heel pin',i),'rotation_euler',1,a)
            update(part(name+' | slide',i),'location',2,b)
            update(part(name+' | rod end',i),'location',2,c)
        if outward:
            # The switch positions establish the electrical sequence.
            # The exact cam travel versus piston displacement is inferred.
            catch=part('Probe head | toggle',i)
            shoe=part('Probe head | lip follower',i)
            update(catch,'rotation_euler',1,[(f,radians(-7.*u)) for f,u in extend])
            for fc in curves(shoe):
                if fc.data_path=='location':
                    set_curve(fc,[(f,.05503+.00297*u) for f,u in extend])
                else:
                    set_curve(fc,[(f,float(fc.array_index==0)) for f in (0.,400.)])
    if outward:
        # Ring latches were manually released before undocking. Do
        # not replay the translunar impact or automatic latch closure.
        for j in range(12):
            o=part('Docking latch | trip',j)
            update(o,'rotation_euler',1,[(f,radians(-67)) for f in (0.,400.)])
        for o in objects:
            if o.name.startswith(('PROBE_','DROGUE_')):
                keys=getattr(o.data,'shape_keys',None)
                if keys and keys.animation_data:keys.animation_data_clear()
                if keys:
                    for block in list(keys.key_blocks)[1:]:block.value=0.
    if len(steps)>2:
        # The 0.825 mm passive outer seal in D/region_drogue is springy.
        # Track the actual ring gap, including the instant part way through
        # a frame at which it loses or first makes contact.
        keys=objects['DROGUE_LM.Ring lip • outboard return'].data.shape_keys
        lip=keys.key_blocks['DROGUE_Seated']
        free=.000825
        values=[]
        for f,d in steps:
            if values and (d-free)*(prev-free)<0:
                values.append((f-1+(free-prev)/(d-prev),0.))
            values.append((f,max(0.,1.-d/free)))
            prev=d
        if not curves(keys):lip.keyframe_insert('value',frame=0.)
        c,=curves(keys)
        set_curve(c,values)
    print('TELESCOPE',len(steps),'extend' if outward else 'capture',min(d for f,d in steps),
          max(d for f,d in steps),flush=True)


def inbound(scene,key):
    if key in ('D.Extract','D.S6'):return
    if key!='D.S5':
        # TN D-6854 Fig. 10, AFJ 001:40:06 and 001:47:16. Still
        # retracted under the cover and at the start of parking orbit.
        d=0. if key in ('D.Cover','D.Port','D.Stage','D.Aft','D.Parking') else STROKE
        sleeve(scene,[(0,d),(360,d)],False)
        return
    # Hold the pilot in the receiving cup throughout drawdown. This
    # also removes the lateral error left by a body-only roll correction.
    cs=scene.objects['SERVICE_CSM.Root']
    q=read_vectors(cs,'rotation_quaternion')
    roller=Q(Z,radians(ROLL))
    steps=[]
    path=[]
    for f in range(-1,221):
        d=STROKE*(1.-ease((f-36)/144.))
        u=max(0.,1.-f/36.)
        center=V((.003*u,.007*u,LM+SEAT-WELL+max(0,36-f)*.030/24))
        pose=Q(q(f)).normalized()
        path.append((f,roller@center-pose@((NOSE+WELL+d)*Z)))
        steps.append((f,d))
    write_vectors(cs,'location',path)
    sleeve(scene,steps,False)
    # Move the macro camera to follow the midpoint of the new gap.
    camera=scene.camera
    for fc in curves(camera):
        if fc.data_path=='location' and fc.array_index==2:
            for point in fc.keyframe_points:
                point.co.y-=.5*(OLD-STROKE)*(1.-ease((point.co.x-36)/144.))
            fc.update()
