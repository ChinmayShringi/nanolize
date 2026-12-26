"""F-1 steering geometry, post-tower. A commanded 2° splay.

MPR-SAT-FE-69-9 Table 2-2 line 15 and §11.2. MSFC-IV-4-401-1,
Astrionics System Handbook, Outboard Engine Cant. The 1 s ramp duration
is an estimate. The nominal gimbal axes are 5 inches behind the top
interface plane in CR-61390 fig 4.2-1. No bending, wind steering or
center engine manufacturing offset is inferred from the flight maxima.
"""
from math import radians
import re
from mathutils import Vector as V, Quaternion as Q
from retime import curves
from saturn import INCH,F1,role

MAX=radians(2.)
DATUM=(220.4-5.)*INCH
PIVOT=V((0.,0.,DATUM))
COMMAND=20.60
RAMP=1.
START=1.+24.*(COMMAND-20.)
STEPS=[(START+i/2.,min(1.,i/48./RAMP)) for i in range(49)]


def linear(ob,channel):
    for line in curves(ob):
        if line.data_path==channel or channel=='all':
            for p in line.keyframe_points:p.interpolation='LINEAR'


def travel(ob,moving):
    points=ob.data.vertices
    if moving:
        ob.shape_key_add(name='Zero command')
        key=ob.shape_key_add(name='Hydraulic retraction')
        points=key.data
        for f,w in (STEPS[0],STEPS[-1]):
            key.value=w
            key.keyframe_insert('value',frame=f)
        linear(ob.data.shape_keys,'all')
    return points


def fixed(p):
    return PIVOT+Q((0.,1.,0.),MAX)@(p-PIVOT)


def sleeve(ob,moving):
    points=travel(ob,moving)
    # The exchanger assembly is clocked 180° around its engine axis.
    # Hold its upper rim stationary in the engine mount frame.
    local=ob.matrix_basis
    back=local.inverted()
    for i,p in enumerate(ob.data.vertices):
        w=max(0.,min(1.,(p.co.z-5.28)/.447))
        if w>0:points[i].co=p.co.lerp(back@fixed(local@p.co),w*w*(3.-2.*w))


def actuate(ob,moving):
    # Boot and lower socket follow the engine. The outer cylinder has a
    # fixed clevis on the thrust structure and a sliding piston. In the
    # parent's gimbaling frame the fixed joint rotates the other way.
    attach=V(ob['joint'])
    head=V(ob['fixed'])
    axis=head-attach
    u=axis.normalized()
    target=fixed(head)-attach
    dial=axis.rotation_difference(target)
    # Keep transverse dimensions. Contract the flexible jacket along
    # the line between the joints only. At 2 degrees the interpolation
    # of this small motion differs from a true arc by <0.3 mm.
    points=travel(ob,moving)
    for i in range(ob['first_moving'],ob['end_moving']):
        v=ob.data.vertices[i].co-attach
        t=u.dot(v)/axis.length
        points[i].co=attach+t*target+dial@(v-t*axis)
    for i in range(ob['end_moving'],len(points)):
        points[i].co=fixed(ob.data.vertices[i].co)
    ob['stroke']=axis.length-target.length
    assert .02<ob['stroke']<.065,ob['stroke']


def apply(key,scene):
    if not key.startswith(('LD.','LE.')) or key=='LE.S4':return
    active=key=='LD.S1'
    origins=sorted([o for o in scene.objects if o.type=='EMPTY' and F1.search(o.name)
                    and o.parent and role(o.parent,'SIC.Datum')],key=lambda o:o.name)
    assert len(origins)==5
    affected=0
    jets=0
    for i,engine in enumerate(origins[:4],1):
        assert engine.name.endswith('.'+str(i))
        assert not curves(engine)
        pos=engine.location.copy()
        basis=engine.matrix_local.to_quaternion()
        for part in engine.children:
            if 'flexible' in part:sleeve(part,active)
            if 'first_moving' in part:
                actuate(part,active)
                affected+=1
        media=[]
        for o in scene.objects:
            if not (o.name.startswith(('CORE_','FAN_EMIT_')) and
                    re.search('[._](Lip|Source)'+str(i)+'$',o.name)):continue
            assert (o.location-pos).xy.length<.0001
            assert all(fc.data_path not in ('location','rotation_quaternion','rotation_euler')
                       for fc in curves(o))
            media.append((o,o.location.copy(),o.matrix_local.to_quaternion()))
            jets+=1
        engine.rotation_mode='QUATERNION'
        for o,_,_ in media:o.rotation_mode='QUATERNION'
        for f,w in STEPS if active else [STEPS[-1]]:
            # Rotate in the tangent plane about the universal joint,
            # applying the same rigid displacement to each gas inlet.
            q=Q((pos.y,-pos.x,0.),MAX*w)
            anchor=pos+PIVOT
            for o,p,r in [(engine,pos,basis),*media]:
                o.rotation_quaternion=q@r
                o.location=anchor+q@(p-anchor)
                if active:
                    o.keyframe_insert('rotation_quaternion',frame=f)
                    o.keyframe_insert('location',frame=f)
        if active:
            for o in [engine]+[a[0] for a in media]:
                linear(o,'location')
                linear(o,'rotation_quaternion')
    assert affected==8 and (jets>=4 or key=='LE.S3'),(key,affected,jets)
    print('OUTBOARD CANT',key,affected,jets,flush=True)
