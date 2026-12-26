"""Guidance support, July 1969. A newly drawn shorthand reconstruction.

All dimensions in this module are millimetres until they enter Blender.
No reproduction of a personal signature or purported facsimile is used.
"""
import math
from math import sin, cos, pi, sqrt
import random
import bpy
from mathutils import Vector as V, Quaternion as Q

from fields import Field

U=.001


def empty(name):
    ob=bpy.data.objects.new(name,None)
    bpy.context.scene.collection.objects.link(ob)
    return ob


def mesh(name,verts,faces,m,parent=None,smooth=False):
    data=bpy.data.meshes.new(name)
    data.from_pydata([tuple(v*U for v in xyz) for xyz in verts],[],faces)
    data.materials.append(m)
    if smooth:
        for p in data.polygons:p.use_smooth=True
    data.update()
    ob=bpy.data.objects.new(name,data)
    bpy.context.scene.collection.objects.link(ob)
    if parent:ob.parent=parent
    return ob


def block(name,center,size,m,bevel=0,parent=None):
    x,y,z=(v*.5 for v in size)
    pts=[(i*x,j*y,k*z) for k in (-1,1) for j in (-1,1) for i in (-1,1)]
    faces=[(0,2,3,1),(4,5,7,6),(0,1,5,4),(3,2,6,7),(2,0,4,6),(1,3,7,5)]
    ob=mesh(name,pts,faces,m,parent)
    ob.location=V(center)*U
    if bevel:
        b=ob.modifiers.new('Rolled edges','BEVEL')
        b.width=bevel*U
        b.segments=4
    return ob


def turn(name,profile,m,parent,n=64):
    pts=[]
    faces=[]
    for j,(z,r) in enumerate(profile):
        for i in range(n):
            pts.append((r*cos(2*pi*i/n),r*sin(2*pi*i/n),z))
            if j:
                a=(j-1)*n+i
                b=(j-1)*n+(i+1)%n
                faces.append((a,b,b+n,a+n))
    faces.extend([tuple(range(n-1,-1,-1)),tuple(range(len(pts)-n,len(pts)))])
    return mesh(name,pts,faces,m,parent,n>8)


def surface(name,rgb,rough=.62,metal=.0,tooth=0.):
    m=bpy.data.materials.new(name)
    m.use_nodes=True
    g=Field(m)
    bs=g.n['Principled BSDF']
    g.set(bs.inputs['Base Color'],(*rgb,1.))
    g.set(bs.inputs['Roughness'],rough)
    g.set(bs.inputs['Metallic'],metal)
    if tooth:
        p=g.node('TexCoord').outputs['Object']
        t=g.node('TexNoise')
        g.set(t.inputs['Vector'],p)
        t.inputs['Scale'].default_value=tooth
        t.inputs['Detail'].default_value=2.8
        t.inputs['Roughness'].default_value=.67
        grain=t.outputs['Fac']
        g.set(bs.inputs['Roughness'],g.remap(grain,.25,.75,max(.03,rough-.135),min(.96,rough+.12)))
        g.gain(bs.inputs['Roughness'],.98)
        bump=g.node('Bump')
        g.set(bump.inputs['Height'],grain)
        g.set(bump.inputs['Distance'],.000013)
        g.set(bump.inputs['Strength'],.28)
        g.set(bs.inputs['Normal'],bump.outputs[0])
        g.tint(bs.inputs['Base Color'],(.64,.603,.542),g.remap(grain,.23,.76,.02,.57))
    return m


# Individual hand-printed drafting strokes on a 6 x 9 grid. Curved glyphs
# use variation-diminishing Chaikin subdivision (zero spline overshoot) so
# curves read as natural 1969 engineering block lettering rather than polygons.
STROKES={
 '1':'173930 1050','2':'0719496866442200 0060','0':'39190702104062675939',
 '3':'08294968664525 25556361401001','4':'4059 590363','6':'583918050210406264451404',
 'A':'003960 1353','B':'0009 094968664505 054564614000','C':'6849290702104061',
 'D':'0009 0939586663513000','E':'69090060 0444','F':'000959 0444',
 'G':'68492907021050626434','I':'1959 3930 1050','L':'090060',
 'M':'0009346960','N':'00096069','O':'39190702104062675939',
 'P':'0009 094968664404','R':'0009 094968664404 3460',
 'S':'6849190715446361401001','T':'0969 3930','V':'093069','W':'0910355069',
 'X':'0960 6900','/':'0069',
}


def _chaikin(pts,iters=2):
    """Variation-diminishing corner-cutting on curved segments; keep sharp corners."""
    if len(pts)<3:return pts
    closed=math.hypot(pts[0][0]-pts[-1][0],pts[0][1]-pts[-1][1])<.25
    cur=list(pts)
    for _ in range(iters):
        n=len(cur)
        nxt=[]
        if not closed:nxt.append(cur[0])
        for i in range(n-1):
            p0,p1=cur[i],cur[i+1]
            # Check angle at p0 and p1; preserve sharp corners (< 105 deg).
            def sharp(idx):
                if not closed and (idx==0 or idx==n-1):return True
                a=cur[(idx-1)%(n-1 if closed else n)]
                b=cur[idx]
                c=cur[(idx+1)%(n-1 if closed else n)]
                ux,uy=b[0]-a[0],b[1]-a[1]
                vx,vy=c[0]-b[0],c[1]-b[1]
                lu,lv=math.hypot(ux,uy),math.hypot(vx,vy)
                if lu<1e-6 or lv<1e-6:return True
                return (ux*vx+uy*vy)/(lu*lv)<.35
            s0,s1=sharp(i),sharp(i+1)
            if s0 and s1:
                if i>0 or closed:nxt.append(p0)
                nxt.append(p1)
            else:
                if s0 and (i>0 or closed):nxt.append(p0)
                q=(.75*p0[0]+.25*p1[0],.75*p0[1]+.25*p1[1])
                r=(.25*p0[0]+.75*p1[0],.25*p0[1]+.75*p1[1])
                nxt.append(q)
                nxt.append(r)
        if closed:
            nxt.append(nxt[0])
        else:
            nxt.append(cur[-1])
        cur=nxt
    return cur


class Pen:
    def __init__(self,seed):
        self.r=random.Random(seed)
        self.v,self.f=[],[]

    def capsule(self,a,b,width,z):
        theta=math.atan2(b[1]-a[1],b[0]-a[0])
        k=len(self.v)
        for x,y,phi in [(*a,theta+pi/2),(*b,theta-pi/2)]:
            for step in range(7):
                u=phi+step*pi/6
                self.v.append((x+.5*width*cos(u),y+.5*width*sin(u),z))
        self.f.append(tuple(range(k,k+14)))

    def line(self,x,y,u,v,w=.3,z=.006,wobble=.045):
        rng=self.r.uniform
        dist=math.hypot(u-x,v-y)
        n=max(1,int(dist/1.4))
        bow=rng(-.011,.011)*min(dist,18.)
        nx,ny=(-(v-y)/(dist+1e-6),(u-x)/(dist+1e-6))
        px,py=x,y
        for j in range(1,n+1):
            t=j/n
            a,b=x+(u-x)*t+nx*bow*sin(pi*t),y+(v-y)*t+ny*bow*sin(pi*t)
            if j<n:
                a+=rng(-wobble,wobble)
                b+=rng(-wobble,wobble)
            self.capsule((px,py),(a,b),w*rng(.92,1.06),z)
            px,py=a,b

    def stroke(self,pts,w,z=.006):
        rng=self.r.uniform
        smooth=_chaikin(pts,iters=2)
        total=max(1,len(smooth)-1)
        for j,(a,b) in enumerate(zip(smooth,smooth[1:])):
            if math.hypot(b[0]-a[0],b[1]-a[1])<1e-4:continue
            t=j/total
            down=.05 if b[1]<a[1] else -.025
            taper=.88 if t>.90 else (1.05 if t<.08 else 1.0)
            self.capsule(a,b,w*(taper+down)*rng(.95,1.04),z)

    def text(self,s,x,y,h,width=None):
        r=self.r.uniform
        pitch=width or h*.775
        for ch in s:
            if ch==' ':
                x+=pitch*r(.67,.77)
                continue
            slant=r(.08,.18)
            rot=r(-.032,.032)
            cr,sr=cos(rot),sin(rot)
            base=y+r(-.03,.03)*h
            size=h*r(.96,1.04)
            fat=r(.90,1.04)
            w=.105+h*.062
            for mark in STROKES[ch].split():
                # Gentle low-frequency per-stroke shift + mild vertex jitter
                sx,sy=r(-.014,.014)*size,r(-.014,.014)*size
                pts=[]
                for a,b in zip(mark[::2],mark[1::2]):
                    lx=size*(float(a)*.093*fat+float(b)*slant/9.+r(-.009,.009))
                    ly=size*(float(b)/9.+r(-.009,.009))
                    pts.append((x+sx+lx*cr-ly*sr,base+sy+lx*sr+ly*cr))
                if len(pts)==2 and math.hypot(pts[1][0]-pts[0][0],pts[1][1]-pts[0][1])>h*.45:
                    mx=.5*(pts[0][0]+pts[1][0])+r(-.018,.018)*size
                    my=.5*(pts[0][1]+pts[1][1])+r(-.018,.018)*size
                    pts=[pts[0],(mx,my),pts[1]]
                self.stroke(pts,w,.006)
            x+=pitch*r(.95,1.04)
        return x


def list_under_cover():
    note=empty('Loose sheet')
    note.rotation_euler.z=math.radians(2.7)
    sheet=surface('Uncoated stock',(.82,.729,.538),.87,0,3500)
    block('List',(2,3,-.119),(130,112,.238),sheet,.071,note)
    blue=surface('Ruled lines',(.295,.413,.433),.81)
    red=surface('Margin',(.557,.267,.202),.79)
    for i in range(-4,5):
        r=block('Rule',(2,12*i-4,.0015),(129.995,.117,.003),blue,parent=note)
        r.visible_shadow=False
    m1=block('Margin',(-30.,3,.0025),(.163,111.9,.004),red,parent=note)
    m2=block('Margin',(-30.65,3,.0022),(.073,111.9,.003),red,parent=note)
    m1.visible_shadow=m2.visible_shadow=False
    ink=surface('Faded navy ballpoint',(.017,.028,.061),.84,0,3100)
    pen=Pen(73)
    pen.text('LGC    PROGRAM ALARMS',-52,34.1,4.05)
    pen.line(-53,32.74,12,32.37,.27,.006)
    pen.text('EXEC OVERFLOW',-25.7,21.46,4.42)
    pen.text('1201',-54.3,9.92,6.36)
    pen.text('NO VAC AREAS',-25.6,10.37,5.16)
    pen.text('1202',-54.55,-2.37,6.54)
    pen.text('NO CORE SETS',-25.14,-2.04,5.4)
    pen.text('GO IF INTERMITTENT',-25.48,-14.6,4.83)
    pen.line(-25.9,-15.56,-17.48,-15.13,.4,.006)
    pen.text('P63 / P64',-25.,-38.44,3.89)
    ink_ob=mesh('Pen strokes',pen.v,pen.f,ink,note)
    ink_ob.visible_shadow=False
    # A faint pencil brace links the two executive-overflow entries.
    lead=surface('Graphite',(.083,.079,.073),.56,.31)
    mark=Pen(14)
    mark.stroke([(26.,15.9),(29.4,15.6),(30.1,8.1),(32.,6.72),(30.,5.9),(29.6,-2.33),(26.,-2.51)],.28,.007)
    pencil_ob=mesh('Pencil strokes',mark.v,mark.f,lead,note)
    pencil_ob.visible_shadow=False
    # Thin architectural acrylic sheet: Fresnel surface glare + clean
    # unrefracted pass-through eliminates the double-image ghost from mixing
    # refracted thick glass with a straight transparent ray.
    acrylic=bpy.data.materials.new('Worn acrylic')
    acrylic.use_nodes=True
    g=Field(acrylic)
    g.n.remove(g.n['Principled BSDF'])
    tr=g.node('BsdfTransparent')
    tr.inputs['Color'].default_value=(.975,.992,.988,1.)
    gl=g.node('BsdfGlossy')
    gl.inputs['Color'].default_value=(.96,.99,1.,1.)
    # Subtle micro-wear across the clear desk cover so specular highlights breathe.
    coord=g.node('TexCoord').outputs['Object']
    wear=g.node('TexNoise')
    g.set(wear.inputs['Vector'],coord)
    wear.inputs['Scale'].default_value=95.
    wear.inputs['Detail'].default_value=3.
    g.set(gl.inputs['Roughness'],g.remap(wear.outputs['Fac'],.25,.75,.075,.145))
    lw=g.node('LayerWeight')
    lw.inputs['Blend'].default_value=.13
    lp=g.node('LightPath')
    refl=g.node('MixShader')
    g.set(refl.inputs[0],lw.outputs['Fresnel'])
    g.set(refl.inputs[1],tr.outputs[0])
    g.set(refl.inputs[2],gl.outputs[0])
    shad=g.node('MixShader')
    g.set(shad.inputs[0],lp.outputs['Is Shadow Ray'])
    g.set(shad.inputs[1],refl.outputs[0])
    g.set(shad.inputs[2],tr.outputs[0])
    g.set(g.n['Material Output'].inputs['Surface'],shad.outputs[0])
    cover=block('Clear console cover',(1,6,.87),(184,113,1.48),acrylic,.42)
    cover.visible_shadow=False
    return lead


def stylus(lead,chrome):
    pen=empty('Lead holder')
    turn('Graphite lead',[(0,.09),(.92,.36),(2.86,.365)],lead,pen)
    turn('Nickel jaw',[(2.39,.50),(2.59,.65),(7.32,1.05),(7.56,1.08),(8.11,1.08),
                       (8.42,1.51),(11.4,3.26),(11.7,3.34)],chrome,pen)
    barrel=surface('Dark green enamel',(.012,.079,.052),.263,.18,2400)
    grip=surface('Milled grip',(.338,.315,.25),.38,.86,4500)
    turn('Shoulder',[(11.64,3.2),(12.02,3.33),(36.,3.27),(37.,3.06)],grip,pen)
    for start in [11.65,16.,20.55,25.,29.,33.42,36.]:
        turn('Incised band',[(start-.24,3.22),(start,3.37),(start+.17,3.42),(start+.36,3.22)],
             chrome,pen)
    turn('Body',[(36.,3.01),(37.,3.27),(38.,3.37),(151.,3.37)],barrel,pen,6)
    turn('Ferrule',[(36.,3.33),(36.28,3.54),(37.84,3.54),(38.04,3.23)],chrome,pen)
    # Cover top face sits at z = 0.87 + 0.74 = 1.61 mm. Ground the graphite tip
    # right onto the acrylic surface (light lift only while gliding between lines)
    # so the lead holder reads as held off-frame right, never floating in midair.
    for f in range(-2,121):
        k=min(1.,max(0.,(f-15)/42.))
        k=k*k*(3-2*k)
        tail=min(1.,max(0.,(f-78)/38.))
        tail=tail*tail*(3-2*tail)
        lift=.55*sin(pi*k)+.35*sin(pi*tail)
        pen.location=V((35.3-10.65*k-4.8*tail+.20*sin(f/4.5),
                        14.3-15.12*k-17.8*tail+.12*sin(f/3.5),
                        1.63+lift))*U
        pen.rotation_mode='QUATERNION'
        pen.rotation_quaternion=V((1.,-.22+.10*k,.44+.05*sin(f/14.))).to_track_quat('Z','Y')
        pen.keyframe_insert('location',frame=f)
        pen.keyframe_insert('rotation_quaternion',frame=f)


def light(name,xyz,aim,w,h,rgb,watts):
    lamp=bpy.data.lights.new(name,'AREA')
    lamp.shape='RECTANGLE'
    lamp.energy=watts
    lamp.size=w*U
    lamp.size_y=h*U
    lamp.color=rgb
    ob=bpy.data.objects.new(name,lamp)
    bpy.context.scene.collection.objects.link(ob)
    ob.location=V(xyz)*U
    ob.rotation_euler=(V(aim)-V(xyz)).to_track_quat('-Z','Y').to_euler()


def apply(scene):
    for coll in list(scene.collection.children):coll.hide_render=True
    for obj in list(scene.collection.objects):obj.hide_render=True
    scene.timeline_markers.clear()
    scene.world=bpy.data.worlds.new('Guidance support room')
    scene.world.color=(.003,.004,.007)
    scene.world.use_nodes=True
    scene.world.node_tree.nodes['Background'].inputs['Strength'].default_value=.11
    enamel=surface('Console enamel',(.063,.085,.089),.46,.13,1400.)
    chrome=surface('Nickel',(.616,.569,.487),.227,.96,3700.)
    block('Console',(0,0,-4.26),(480,300,8.),enamel,.87)
    block('Lip',(-80,0,.84),(16,219,2.29),enamel,.65)
    for y in (-26,24):
        screw=empty('Baffle screw')
        screw.location=V((-76,y,1.8))*U
        turn('Slotted screw',[(0,2.27),(.6,2.27),(1.1,1.75)],chrome,screw)
        block('Slot',(0,0,1.119),(3.31,.535,.063),enamel,.019,screw).rotation_euler.z=.48
    lead=list_under_cover()
    stylus(lead,chrome)
    light('Monitor',(-166.,-54.,252.),(0,3,0),191,164,(.545,.753,.958),.313)
    light('Desk',(48.,128.,166.),(-17.,-7.,0),112,36,(1.,.75,.455),.203)
    light('Strip',(157.,86.,122.),(3.,9.,1.),99,13,(.54,.73,1.),.067)
    light('Frosted tube',(-146.,88.,156.),(0.,0.,0.),61.,6.,(.62,.79,1.),.012)
    data=bpy.data.cameras.new('Guidance support · macro')
    cam=bpy.data.objects.new('Insert',data)
    scene.collection.objects.link(cam)
    scene.camera=cam
    scene.frame_start,scene.frame_end=1,116
    data.lens=67.
    data.sensor_width=36.
    data.clip_start=.002
    data.clip_end=4.
    data.dof.use_dof=True
    data.dof.aperture_fstop=14.
    data.dof.aperture_blades=8
    cam.rotation_mode='QUATERNION'
    for f in range(-2,121):
        t=(f-1)/115.
        eased=max(0.,min(1.,(f-11)/78.))
        eased=eased*eased*(3.-2.*eased)
        cam.location=V((14.3-12.4*t,-107.-3.3*t,240.-16.3*t))*U
        aim=V((-5.-3.76*t,6.1-9.5*eased,0.))*U
        q=(aim-cam.location).to_track_quat('-Z','Y')
        cam.rotation_quaternion=q@Q(V((0,0,1)),math.radians(5.3))
        focus=V((-18.6,14.4-21.1*eased,0.))*U
        data.dof.focus_distance=(focus-cam.location).dot((aim-cam.location).normalized())
        cam.keyframe_insert('location',frame=f)
        cam.keyframe_insert('rotation_quaternion',frame=f)
        data.dof.keyframe_insert('focus_distance',frame=f)
    scene.view_settings.exposure=-.38
    scene.cycles.samples=768
    scene.cycles.time_limit=66.
    scene.cycles.max_bounces=max(5,scene.cycles.max_bounces)
    scene.cycles.transmission_bounces=4
    scene.cycles.transparent_max_bounces=6
    scene.frame_set(1)
    print('CHECKLIST',scene.frame_end,'frames',len(scene.collection.objects),'local objects',flush=True)
