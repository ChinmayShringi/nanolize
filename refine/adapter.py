"""Re-fit the S-IVB/IU/adapter and folded package, in metres.

The release had a straight cylinder below four sharply tapered quadrants.
Here the field joints, fixed hardware and moving panels follow one generator.
Work in the vehicle datums. Projecting huge Earth-centred world coordinates
back to a panel loses fastener-sized detail in Blender's single precision.
"""
import math
from math import pi,cos,sin
import re

import bpy
import bmesh
import numpy as np
from mathutils import Matrix,Quaternion as Q,Vector as V

from saturn import name,role

# NTRS 19730060772 pp.23,24 and NASA Apollo Training §6.2.1.
IU,HINGE,SM=85.697,87.767,94.232
R0=130*.0254
R1=77*.0254
RH=R0+(R1-R0)*(HINGE-IU)/(SM-IU)
DROP=3.30-RH
HEIGHT=SM-HINGE
LEG_IN=.353
from lmrig import LM
# One tangent line per quadrant, just beyond the aft compression
# strip. The two *roller journals* stand aft of it on the fixed part.
# They are not a pair of coaxial pins through the moving shell.
PIVOT=V((0.,-.0175,0.))


def radius(z):
    return R0+(R1-R0)*(z-IU)/(SM-IU)


def rel(ob,root):
    x=Matrix.Identity(4)
    while ob!=root:
        x=ob.matrix_local@x
        ob=ob.parent
    return x


def apply(points,matrix):
    return points@np.asarray(matrix,dtype=float)[:3,:3].T+np.array(matrix.translation)


def move(ob,datum,fn,split=False):
    """Move control points, including each relative shape key, exactly once."""
    if ob.type not in ('MESH','CURVE'):return
    inv=datum.inverted_safe()
    data=ob.data
    if data.users>1:data=ob.data=data.copy()
    if split:
        # Otherwise the IU liner, below the joint, would also acquire a
        # taper. Keep all panels and face material assignments on either side.
        assert ob.type=='MESH' and data.shape_keys is None
        bm=bmesh.new()
        try:
            bm.from_mesh(data)
            bmesh.ops.bisect_plane(bm,geom=[*bm.verts,*bm.edges,*bm.faces],
                 dist=.00001,plane_co=inv@V((0,0,IU)),plane_no=datum.to_3x3().transposed()@V((0,0,1)))
            bm.to_mesh(data)
        finally:bm.free()
    def changed(a):
        return apply(fn(apply(a,datum)),inv)
    def adjust(group):
        if not len(group):return
        a=np.empty((len(group),3),'f')
        group.foreach_get('co',a.ravel())
        b=changed(a)
        if not np.isfinite(b).all():raise ArithmeticError(ob.name)
        group.foreach_set('co',np.ascontiguousarray(b,'f').ravel())
    if ob.type=='MESH':
        adjust(data.vertices)
        if data.shape_keys:
            for block in data.shape_keys.key_blocks:adjust(block.data)
        data.update()
    else:
        # Swept hoops, cables and seal tubes in the launch assets.
        assert not data.shape_keys,ob.name
        for s in data.splines:
            if len(s.points):
                a=np.array([v.co[:] for v in s.points])
                b=changed(a[:,:3])
                for v,p,w in zip(s.points,b,a[:,3]):v.co=(*p,w)
            for v in s.bezier_points:
                a=changed(np.array([v.co[:],v.handle_left[:],v.handle_right[:]]))
                v.co,v.handle_left,v.handle_right=a


def radial(p,dr):
    r=np.maximum(np.hypot(p[:,0],p[:,1]),.05)
    p[:,:2]*=(1+dr/r)[:,None]
    return p


def taper(p):
    return radial(p,-DROP*(1-p[:,2]/HEIGHT))


def end_sill(p):
    # Preserve the outer skin while clearing the service module return.
    # The new cone took ~2.6 mm out of the inboard chord at the head.
    p=taper(p)
    r=np.hypot(p[:,0],p[:,1])
    # Trunnion hard points interrupt the lower return on the centre
    # of each 90 deg panel. Let the rail run out before the bearing,
    # leaving the conical skin above the interrupted sill continuous.
    z=p[:,2]
    pocket=np.clip((.42-abs(p[:,0]))/.155,0.,1.)*np.clip((.38-z)/.13,0.,1.)
    aim=radius(HINGE+z)
    depth=aim-r
    relief=np.maximum(0.,depth-.042)*.873*pocket
    return radial(p,.48*np.maximum(1.922-r,0.)+relief)


def dress(p):
    # Route the inner stringer and its bonded cable tray outside the
    # envelope of the retracted rendezvous antenna and the RCS outlets.
    p=taper(p)
    z=p[:,2]
    band=np.clip((z-1.06)/.68,0.,1.)*np.clip((5.05-z)/.64,0.,1.)
    gap=radius(HINGE+z)-np.hypot(p[:,0],p[:,1])
    return radial(p,np.maximum(0.,gap-.041)*band*.86)


def lower(p):
    z=p[:,2]
    dr=np.where(z<IU-.0001,0.,radius(z)-3.3)
    # The clear bore also narrows. The old liner had 31 mm of wall.
    # Allow 44.45 mm of honeycomb plus a small allowance for its slope.
    r=np.hypot(p[:,0],p[:,1])
    inside=np.clip((3.298-r)/.029,0.,1.)
    dr-=.014*inside*np.clip((z-85.45)/.245,0,1)
    return radial(p,dr*np.clip((r-2.44)/.38,0,1))


def center():
    # Area centroid of one 90 degree conical shell of uniform mass per
    # area. May differ a little from the full panel with spring and rails.
    z=HEIGHT*(RH+2*R1)/(3*(RH+R1))
    y=RH-(2*math.sqrt(2)/pi)*(2/3)*(RH*RH+RH*R1+R1*R1)/(RH+R1)
    return V((0,y,z))


def panel_motion(door,i,moving):
    # Correct the pivot while retaining the individual throw velocities
    # and angular motion of shot_s2. After release the mass centre must
    # travel on one straight line, even while the panel is tumbling.
    outward=V((cos(i*pi/2),sin(i*pi/2),0))
    if not moving:
        door.delta_location-=DROP*outward
        return
    from cabin import read_vectors,write_vectors
    loc=read_vectors(door,'location')
    read=read_vectors(door,'rotation_quaternion')
    rot=lambda f:Q(read(f)).normalized()
    old=V((0,.88,2.96))
    pin=PIVOT
    seat=-DROP*outward+rot(12)@pin
    com=center()
    change=seat-rot(35)@pin+rot(35)@(com-old)
    positions=[]
    for f in range(-3,218):
        offset=seat-rot(f)@pin if f<=35 else change-rot(f)@(com-old)
        positions.append((f,V(loc(f))+offset))
    write_vectors(door,'location',positions)


def panels(key,sla):
    count=0
    for door in sla.children:
        if not re.search(r'[._]Door[1-4]$',door.name):
            if role(door,'Adapter joints'):move(door,door.matrix_local,taper)
            continue
        i=int(door.name[-1])-1
        honey=next(o for o in door.children if role(o,'Honeycomb'))
        assert abs(honey.location.y-3.3)<.001
        for ob in honey.children_recursive:
            carve=any(role(ob,n) for n in ('Stiffeners','Clipped line','Edge feeder'))
            move(ob,rel(ob,honey),end_sill if role(ob,'End sills') else (dress if carve else taper))
        honey.location.y=RH
        panel_motion(door,i,key=='D.S2')
        count+=1
    assert count==4,(key,count)


def roller_motion(key,scene):
    """Solve the actual bearing surface against each retained roller.

    Work in the journal frame. The rocker has one angular and one
    telescoping degree of freedom. Its bearing point slides over the
    pad as the quadrant passes 45 degrees, then rebounds to its stop.
    """
    if key not in ('D.S1','D.S2'):return
    from cabin import read_vectors
    from retime import curves,set_curve
    for i in range(8):
        seat=scene.objects['PANELS_Fit.Roller seat %02d'%(i+1)]
        rocker=scene.objects['MOUNTS_SLA.Ejector rocker %02d'%(i+1)]
        tip=scene.objects['MOUNTS_SLA.Sliding roller %02d'%(i+1)]
        door=seat.parent.parent
        axle=rocker.parent
        transform=axle.matrix_world.inverted()@door.parent.matrix_world
        offset=rel(seat,door)
        base=[offset@seat.data.vertices[j].co for j in (0,1,7,8)]
        loc=read_vectors(door,'location')
        rot=read_vectors(door,'rotation_quaternion')
        angles,lengths=[],[]
        for f in (0,*range(12,56),217):
            t=min(35.,f)
            M=transform@Matrix.LocRotScale(V(loc(t)),Q(rot(t)).normalized(),None)
            a,b,c,d=[M@p for p in base]
            normal=(b-a).cross(c-a).normalized()
            if normal.z<0:normal.negate()
            assert normal.z>.35
            # Follow the convex lower face between the chamfers. Project
            # the centre along the contact normal by 18 mm plus tolerance.
            u=max(0.,(t-12)/23)
            centre=(a+c)*(.5-.5*(.20+.39*u))+(b+d)*(.5*(.20+.39*u))
            x=centre.x-normal.x*.01835
            z=(normal.dot(centre)-x*normal.x-.01835)/normal.z
            angle=math.atan2(x,z)
            length=math.hypot(x,z)
            if f>35:
                dt=(f-35)/24
                w=1.-math.exp(-16*dt)*(cos(20*dt)+.8*sin(20*dt))
                angle+=(math.radians(70)-angle)*w
                length+=(.115-length)*w
            angles.append((f,angle))
            lengths.append((f,length))
        if key=='D.S1':
            rocker.rotation_euler.y=angles[0][1]
            tip.location.z=lengths[0][1]
        else:
            for obj,points in ((rocker,angles),(tip,lengths)):
                channel,=curves(obj)
                set_curve(channel,points)


def mount_shift(ob):
    n=name(ob)
    for s in ('MOUNTS_SLA.Receiver ','MOUNTS_Release'):
        if n.startswith(s) and n[-1].isdigit():
            i=int(n[-1])-1
            return V((cos(i*pi/2),sin(i*pi/2),0))
    if role(ob,'Pin') or role(ob,'Ejection spring'):
        x=ob.location.copy()
        x.z=0
        return x.normalized()
    return None


def collar(iv):
    for branch in iv.children:
        # Translate supports as assemblies. This preserves the vertical
        # spring stroke, the pin withdrawal and the shoe bearing face.
        out=mount_shift(branch)
        if out is not None:
            branch.delta_location-=LEG_IN*out
            continue
        if branch.name.startswith('MOUNTS_SLA.Axle carrier ') or role(branch,'Hinge'):
            p=branch.location.copy()
            p.z=0.
            branch.delta_location+=p.normalized()*(radius(branch.location.z)-3.30)
            continue
        for ob in [branch,*branch.children_recursive]:
            if ob.type not in ('MESH','CURVE'):continue
            if ob.name.startswith(('JET_','STAGE_Trim.')):continue
            x=rel(ob,iv)
            high=max((x@V(c)).z for c in ob.bound_box)
            if high<IU-.003:continue
            split=role(ob,'Dark liner') or role(ob,'Longerons') or role(ob,'Formed longerons')
            move(ob,x,lower,split)


def fold(lm):
    # The same flight hardware is used for stowage and deployment.
    # Seat and ladder clearances here are reconstruction parameters.
    gears=[o for o in lm.children_recursive if o.name.endswith(' gear') and o.type=='EMPTY']
    assert len(gears)==4,len(gears)
    assert all('LM5_hinge' in gear for gear in gears),'use the rigid LM-5 bake'
    # The rebuilt LM is already stowed at full leg length. Only
    # the plug that remains on Eagle must follow the inboard saddle.
    for ob in lm.children:
        if role(ob,'SLA.Flying disconnect'):
            # Match the rigid -X receiver displacement exactly, including
            # the tangential position of the braid at the knife.
            ob.delta_location.x+=LEG_IN
            # A 26 mm crimp OD on the 24 mm sleeve, leaving 1 mm
            # to the nearest head of the retained anvil screws.
            ferrule=next(c for c in ob.children if role(c,'Cut ferrule'))
            ferrule.scale.x*=13./14.
            ferrule.scale.y*=13./14.
    def scarf(p):
        # The high trunnion casting is kept, as are the seat pad and
        # two trunnion journals. Relieve the outside of the thermal
        # boots and their edge binding at the recessed clevis.
        y=-p[:,1]
        w=np.clip((p[:,2]-2.50)/.18,0.,1.)*np.clip((3.11-p[:,2])/.14,0.,1.)
        w*=np.clip((.24-np.abs(p[:,0]))/.094,0.,1.)
        p[:,1]+=w*np.maximum(0.,y-2.846)*.858
        return p
    for g in gears:
        for ob in g.children_recursive:
            if ob.type not in ('MESH','CURVE') or role(ob,'Mount'):continue
            x=rel(ob,g)
            if max((x@V(p)).z for p in ob.bound_box)>2.5:move(ob,x,scarf)


def fit(key,scene):
    iv=next((o for o in scene.objects if role(o,'SIVB.Datum')),None)
    sla=next((o for o in scene.objects if role(o,'SLA')),None)
    if not sla:
        assert not iv
        return
    collar(iv)
    panels(key,sla)
    if key.startswith('D.'):
        fold(scene.objects['EAGLE_LM.Eagle'])
    bpy.context.view_layer.update()
    roller_motion(key,scene)
    if key.startswith('D.'):
        import sivb_detail
        sivb_detail.upgrade_sla(key,scene)
    bpy.context.view_layer.update()
    print('SLA',key,'hinge',round(RH,5),'half angle',round(math.degrees(math.atan((R0-R1)/(SM-IU))),4),flush=True)
