"""S-IC, F-1 and visible stack corrections on packed 4.5 LTS scenes.

The same local model is installed under each animated engine pivot.
Length unit m. Positive z is forward. The different shot departments used
different prefixes and some of them combined the two old ducts into a
single mesh. Match on parent datum AND component, never on a suffix alone.
"""
import math
from math import cos,sin,tau,pi,sqrt
import re

import bpy
import numpy as np
from mathutils import Matrix,Vector as V
from fields import Field

INCH=.0254
EXIT=143.5*INCH
EXT=64.8*INCH
BASE=(112.+115.4)*INCH
PITCH=2.*3.26789
F1=re.compile(r'[._]F1\.([1-5])$')


def name(o):
    return re.sub(r'\.\d{3,}$','',o.name)


def role(o,stem):
    n=name(o)
    return n.endswith('.'+stem) or n.endswith('_'+stem)


def mesh(parent,label,verts,faces,materials,ids=None,smooth=True):
    me=bpy.data.meshes.new('506 '+label)
    me.from_pydata(verts,[],faces)
    for mat in materials:me.materials.append(mat)
    if ids is not None:
        me.polygons.foreach_set('material_index',np.asarray(ids,dtype='i'))
    if smooth:
        me.polygons.foreach_set('use_smooth',np.ones(len(faces),bool))
    me.update()
    ob=bpy.data.objects.new('506 '+label,me)
    bpy.context.scene.collection.objects.link(ob)
    ob.parent=parent
    return ob


class Skin:
    """A bucket of independent strips sharing one material table."""
    def __init__(self):
        self.points=[]
        self.faces=[]
        self.indices=[]

    def strip(self,rows,indices=0,flip=False,closed=True):
        n=len(rows[0])
        assert all(len(row)==n for row in rows)
        start=len(self.points)
        self.points.extend(v for row in rows for v in row)
        for j in range(len(rows)-1):
            for i in range(n if closed else n-1):
                a=start+j*n+i
                b=start+j*n+(i+1)%n
                self.faces.append((a,a+n,b+n,b) if flip else (a,b,b+n,a+n))
                self.indices.append(indices if isinstance(indices,int) else indices[j])

    def finish(self,parent,label,mats):
        return mesh(parent,label,self.points,self.faces,mats,self.indices)


def form(label,rgb,metal,rough,grain=.0006,pitch=82.,contrast=.25):
    if label=='APS bare aluminum':
        rgb=(.77,.79,.80)
        rough=.44
        contrast=.16
    m=bpy.data.materials.new('506 '+label)
    m.use_nodes=True
    g=Field(m)
    bs=g.n.get('Principled BSDF')
    bs.inputs['Metallic'].default_value=metal
    bs.inputs['Roughness'].default_value=rough
    ob=g.node('TexCoord').outputs['Object']
    def field(scale):
        tex=g.node('TexNoise')
        g.set(tex.inputs[0],ob)
        tex.inputs['Scale'].default_value=scale
        tex.inputs['Detail'].default_value=3.6
        tex.inputs['Roughness'].default_value=.61
        return tex.outputs[0]
    coarse=field(pitch*.086)
    fine=field(pitch)
    value=g.mad(coarse,.71,g.mul(fine,.29))
    dark=tuple(x*(1.-contrast) for x in rgb)
    light=tuple(x*(1.+contrast) for x in rgb)
    g.set(bs.inputs[0],g.rgb((*dark,1.),(*light,1.),g.remap(value,.27,.74,0.,1.)))
    bump=g.node('Bump')
    bump.inputs['Strength'].default_value=.549
    bump.inputs['Distance'].default_value=grain
    g.set(bump.inputs['Height'],g.mad(fine,.43,coarse))
    g.set(bs.inputs['Normal'],bump.outputs['Normal'])
    return m


def metal():
    # A visual proxy for the bright wire-reinforced insulation on the
    # extension. Keep the existing quilt geometry, bands and fasteners.
    # Random coloration is in object space so the pattern never swims.
    mats=[
        form('Inconel foil over batting',(.40,.379,.34),.739,.41,.0028,47.,.43),
        form('Joint folds',(.232,.216,.184),.62,.5,.0014,79.),
        form('Steel bands',(.395,.383,.34),.88,.295,.00027,226.),
        form('Woven extension blanket',(.373,.373,.361),.131,.703,.0017,112.,.48),
        form('Baked nickel alloy',(.092,.078,.069),.70,.46,.00064,98.,.38),
        form('Soot in coolant slots',(.026,.017,.013),.32,.63,.00043,94.),
        form('Exhaust slot edge',(.236,.202,.176),.764,.389,.00027,142.),
        form('M-31 face',(.596,.569,.507),.012,.845,.00071,45.),
        form('Heat shield joints',(.185,.167,.134),.09,.813,.00043,93.),
    ]
    # Film and soot streaks extend axially from each row of slot outlets.
    # They are colour variation, not additional wall cooling pipes.
    g=Field(mats[4])
    p=g.node('SeparateXYZ')
    g.set(p.inputs[0],g.node('TexCoord').outputs['Object'])
    x,y,z=p.outputs
    r=g.math('SQRT',g.mad(x,x,g.mul(y,y)))
    def streaks(scale,axial):
        k=g.math('DIVIDE',scale,r)
        return g.noise(g.vec(g.mul(x,k),g.mul(y,k),g.mul(z,axial)))
    factor=g.remap(g.mad(streaks(39.,3.6),.58,g.mul(streaks(127.,6.),.42)),.26,.69,.12,.87)
    g.tint(g.n['Principled BSDF'].inputs[0],(.153,.142,.136),factor)
    g.set(g.n['Principled BSDF'].inputs['Roughness'],g.mad(factor,.28,.314))
    return mats


def torus(a,t,extra=0.):
    # Diameter decreases away from the heat-exchanger discharge.
    # NASA CR-61390 fig 4.2-1, angular variation estimated from side view.
    k=(.5+.5*cos(a))**.85
    r=.164+.218*k
    bump=.0041*sin(27*a+.62*sin(t*7))+.003*sin(t*9+sin(a*6))
    reach=1.341+.029*k+(r+extra+bump)*cos(t)
    h=EXT+r+.024+(r+extra+bump)*sin(t)
    return (reach*cos(a),reach*sin(a),h)


def insulated(parent,mats,close):
    # The centre mount is fixed, outer bells gimbal. In the side view
    # of AS-506 (technical summary, PDF p42) the two exposed returning
    # ducts face the vehicle axis. Clock the centre plumbing by analogy.
    v=Skin()
    n=144 if close else 72
    m=44 if close else 20
    turns=[tau*j/m for j in range(m)]
    def rings(t,pitch=0.):return [torus(t,b,pitch) for b in turns]
    v.strip([rings(tau*i/n) for i in range(n+1)],0,flip=True)
    for i in range(16):
        a=(i+.5)*tau/16
        v.strip([rings(a+u,r) for u,r in ((-.015,.0004),(-.011,.009),
                                           (.008,.013),(.012,.002))],[1,2,1],flip=True)
    # Thermal covers over the one heat exchanger, flex section, pump
    # casing and pipe union. The hose at the heat shield is hidden.
    duct=[(2.012,1.342,.239),(2.188,1.412,.328),(2.362,1.443,.36),
          (2.542,1.442,.360),(2.625,1.434,.349),(2.655,1.434,.369),
          (2.684,1.433,.368)]
    for i in range(24):
        duct.append((2.698+.0245*i,1.43-.00295*i,.34+.017*cos(pi*i)))
    duct.extend([(3.271,1.358,.381),(3.32,1.358,.381),(3.39,1.331,.392),
                 (3.47,1.29,.438),(3.944,1.276,.452),(3.985,1.27,.442),
                 (4.016,1.27,.459),(4.05,1.27,.46),(4.098,1.27,.418),
                 (4.442,1.27,.406),(4.492,1.27,.438),(4.519,1.27,.447),
                 (4.665,1.27,.428),(4.71,1.27,.407),(4.964,1.27,.425),
                 (5.18,1.27,.431),(5.295,1.24,.449),(5.338,1.24,.449),
                 (5.495,1.204,.391),(5.651,1.181,.411),(BASE-.00045,1.181,.401)])
    band=[]
    for (h,offset,r),(b,_,_) in zip(duct,duct[1:]):
        band.append(2 if (h>2.64 and b<2.69 or h>=3.27 and b<3.33 or
                          h>=4.01 and b<4.06 or h>=4.49 and b<4.53) else
                    1 if 2.67<h<3.31 else 0)
    def row(h,offset,r,dy=0.):
        def point(t):
            a=r+.0034*cos(5*t+4*h)+.0038*sin(t*13+h*7)
            return (offset+a*cos(t),dy+a*sin(t),h)
        return [point(t) for t in turns]
    v.strip([row(h,o,r) for h,o,r in duct],band)
    # Two 11.8 in fuel ports flank the 16.1 in oxidizer connection on
    # the one pump. The casing and interfaces are mostly above the seals.
    for side in (-1,1):
        y=25.9*INCH*side
        r0=1.272
        v.strip([row(h,r0,r,t*y) for h,t,r in (
            (4.203,.39,.182),(4.36,.81,.198),(4.51,1.,.216),(4.707,1.,.203),
            (4.726,1.,.225),(4.781,1.,.225),(4.834,1.,.178),(5.21,1.,.175),
            (5.416,1.,.193),(5.51,1.,.16),(BASE-.00045,1.,.177))],
            [0,0,0,1,2,1,0,0,2,0])
    # The inboard side of the annulus is formed against the thrust
    # chamber. Do not let the swept round section pierce its inner wall.
    p=np.array(v.points)
    radius=np.hypot(p[:,0],p[:,1])
    wall=np.interp(p[:,2],[1.54,1.80,2.05,2.48,2.85,3.18,3.40,3.54,3.66,3.88,4.38],
                  [1.47,1.38,1.26,1.06,.84,.59,.46,.398,.398,.51,.55])
    protect=wall+.048
    mask=radius<protect
    radius2=np.where(mask,protect+.037*(radius-protect),radius)
    p[:,:2]*=(radius2/radius)[:,None]
    assert np.min(radius2-wall)>.022
    v.points=p.tolist()
    ob=v.finish(parent,'F1 volute and heat exchanger',mats)
    # Each of the four outboard engine local X axes points outboard.
    ob.rotation_euler.z=pi
    ob['flexible']=True
    return ob


def liner(parent,mats):
    # Six overlapping courses approximate the continuous distribution of
    # turbine film cooling slots (NASA SP-8120 fig. 18). The photo does
    # not resolve the detailed inner overlaps. Leave the regenerative
    # tube wall above the 10:1 joint intact.
    bore=next(o for o in parent.children if role(o,'Carbon'))
    geo=bore.data
    if geo.users>1:
        geo=bore.data=geo.copy()
    h=np.array([.018,.044,.18,.34,.74,.96,1.18,1.54,1.8])
    def station(z):
        return max(math.hypot(w.co.x,w.co.y) for w in geo.vertices if abs(w.co.z-z)<.002)
    r=np.array([station(a) for a in h])
    # Remove the old continuous tube grooves under the new liner.
    for vertex in geo.vertices:
        if vertex.co.z<=1.541:
            v=vertex.co
            rho=np.interp(v.z,h,r)
            s=rho/math.hypot(v.x,v.y)
            v.x*=s
            v.y*=s
    for key,value in [('draw',1.),('braze',0.)]:
        attr=geo.attributes.get(key)
        if attr:
            for node,w in zip(attr.data,geo.vertices):
                if w.co.z<EXT:node.value=value
    geo.update()
    v=Skin()
    angles=np.arange(224)*(tau/224)
    def row(z,offset):
        rho=np.interp(z,h,r)-offset+.0008*np.cos(16.*angles+.3*z)
        return list(zip(rho*np.cos(angles),rho*np.sin(angles),np.full(224,z)))
    for i in range(6):
        lo=.018+(EXT-.018)*i/6.
        hi=.018+(EXT-.018)*(i+1)/6.
        levels=sorted(set([lo+.022,hi-.018,*[x for x in h if lo+.022<x<hi-.018]]))
        ns=[(lo-.001,.0013),(lo+.001,.009),(lo+.006,.010),
            *[(x,.009-(x-lo)*.016) for x in levels],
            (hi-.005,.005),(hi,.002)]
        v.strip([row(z,w) for z,w in ns],[5,6]+[4]*(len(ns)-4)+[5],flip=True)
    return v.finish(parent,'Film cooled liner',mats)


def cover(parent,mats):
    o=next(ob for ob in parent.children if role(ob,'Quilt'))
    if o.data.users>1:o.data=o.data.copy()
    n=len(o.data.materials)
    o.data.materials.append(mats[3])
    for p in o.data.polygons:
        if p.center.z<EXT-.018:p.material_index=n


def hearth(parent,mats,close):
    plate=next(o for o in parent.children if role(o,'Thrust plate'))
    geo=plate.data
    low=plate.location.z+min(w.co.z for w in geo.vertices)
    assert 5.02<low<5.14
    # Figure 4.1-2 in NASA CR-61390. The datum here is the nozzle
    # plane, STA -115.4. Keep the hold-down shoe / umbilical datums
    # untouched, and move the undertray, aft band, studs and trim
    # together. Preserve panel heights above the first circumferential
    # lap. The pad kit already allows 0.710 m at the heel of each shoe.
    for ob in parent.children:
        if ob.type!='MESH' or ob.hide_render:continue
        if ob.name.startswith(('BELLS_F1.Lower shield','STACK_Underside •',
                               'BOOST_Fixed seal')):
            ob.hide_render=True
            continue
        if ob==plate or role(ob,'Thrust web insulation'):
            ob.location.z+=BASE-low
            if ob!=plate:
                # The lapped honeycomb panels in LD must clear the
                # asymmetric pump sleeve of the fixed centre F-1.
                if ob.data.users>1:ob.data=ob.data.copy()
                for v in ob.data.vertices:
                    r=v.co.xy.length
                    if 1.<r<2.13:
                        target=1.752+(r-1.423)*(.378/.707)
                        v.co.x*=target/r
                        v.co.y*=target/r
                ob.data.update()
            continue
        if (ob.animation_data or ob.data.shape_keys or
            ob.name.startswith(('STACK_Foot •','STACK_Flight.Heel','STACK_Flight.Clevis'))):
            continue
        x=ob.matrix_local.copy()
        def z(c):return (x@V(c)).z
        if min(z(c) for c in ob.bound_box)>5.68:continue
        if max(z(c) for c in ob.bound_box)<4.91:continue
        if ob.data.users>1:ob.data=ob.data.copy()
        move=x.inverted().to_3x3()@V((0,0,BASE-low))
        for vertex in ob.data.vertices:
            t=(x@vertex.co).z
            if 4.89<t<6.78:
                vertex.co+=move*min(1,(6.78-t)/1.225)
        ob.data.update()
    low=plate.location.z+min(w.co.z for w in geo.vertices)
    assert abs(low-BASE)<.0001
    j=len(geo.materials)
    geo.materials.append(mats[7])
    for p in geo.polygons:
        if p.normal.z<-.98:p.material_index=j
    if not close:return
    # Orthogonal seams follow the square bays in 69-H-365. Do not
    # assign a new material to the entire stage or to its fairings.
    skin=Skin()
    for j in range(2):
        for i in range(-3,4):
            offset=i*1.33
            extent=sqrt(4.927**2-offset**2)
            def edge(d,h):
                def point(x,y):
                    return ((x,y,low-h) if j==0 else (-y,x,low-h))
                return [point(x,offset+d) for x in (-extent,extent)]
            skin.strip([edge(*p) for p in [(-.029,-.003),(-.024,.009),
                                             (-.008,.011),(.008,.011),
                                             (.024,.009),(.029,-.003)]],
                       [7,7,8,7,7],flip=True,closed=False)
    skin.finish(parent,'M31 panel seams',mats)


def fairing(fair,mats,close):
    """Aft end of an *outboard half* fairing.

    See the plan and section in CR-61390 fig 4.1-2, the instrument layout
    in D5-15796-1 figs 2-1 and 4-4 and the exposed struts in 69-H-365.
    Keep the original exterior skin, fin and break-out details. Replace
    the full circular disk and its low inboard return with an extension
    of the common heat shield at STA 112. The open lower lip is STA 48.5.
    The inner stiffening, colours and seam positions are reconstructions.
    """
    hub=next(o for o in fair.children if role(o,'Engine seal'))
    m=hub.location.x
    assert abs(m-4.6215)<.005
    for ob in hub.children_recursive:ob.hide_render=True
    bottom=(48.5+115.4)*INCH
    k=(5.52-bottom)/(5.52-4.1)
    def move(z):return bottom+k*(z-4.1)
    for ob in fair.children:
        if ob.type!='MESH' or ob.hide_render:continue
        if (ob.name.startswith(('STACK_Heatshield ','FIN_Disc anchor pairs',
                'FIN_Folded thermal skirt')) or any(role(ob,i) for i in
                ('Side plate','Aft return','Cowl apron'))):
            ob.hide_render=True
            continue
        if not (role(ob,'Engine cowl') or ob.name.startswith((
                'STACK_Shroud ','STACK_Flight.Shield seams','FIN_Hoop splices',
                'FIN_Skirt flush','FIN_Rolled seals'))):continue
        x=ob.matrix_local.copy()
        if min((x@V(c)).z for c in ob.bound_box)>5.52:continue
        if ob.data.users>1:ob.data=ob.data.copy()
        up=x.inverted().to_3x3()@V((0,0,1))
        for v in ob.data.vertices:
            z=(x@v.co).z
            if 4.02<z<5.52:v.co+=up*(move(z)-z)
        ob.data.update()
    v=Skin()
    angles=np.linspace(-pi/2,pi/2,81)
    def arc(r,z,t=angles):
        return [(m+r*cos(a),r*sin(a),z) for a in t]
    # A scallop projection onto the common horizontal shield. Start
    # inside the round plate with no coplanar overlay on the steel face.
    width=2.117-.867*(BASE-5.50)/3.82
    def chord(t,z,dr=0.):
        return [(m-.17+(r*cos(a)+.17)*t,r*sin(a),z)
                for r in [width+dr] for a in angles]
    v.strip([chord(0.,BASE+.006),chord(.04,BASE+.003),
             chord(1.,BASE+.003,.007)],7,flip=True,closed=False)
    v.strip([chord(1.,BASE+.003,.003),chord(1.,BASE+.036,.003)],8,closed=False)
    # A pressed inner liner visible to the inboard camera. The apex of
    # the lip has a shallow radius and a rolled, bright lower edge.
    sections=[(2.44,move(4.100)),(2.441,move(4.123)),(2.441,move(4.18)),
              (2.124,5.52),(width,BASE+.008)]
    profiles=[(2.444,bottom+.034),(2.44,bottom),(2.377,bottom-.002),
              (2.373,bottom+.021),(2.379,bottom+.064),(2.382,move(4.18)),
              (2.062,5.52),(width-.062,BASE+.012)]
    v.strip([arc(r,z) for r,z in profiles],[2,2,6,6,1,3,3],flip=True,closed=False)
    # The two ends of the cone return to the thrust structure in flat
    # cheeks. Do not bridge the gap toward the engine at the centre.
    for s in (-1,1):
        for off in (-.035,0.):
            v.strip([[(4.1,s*(r+off),z),(m+.004,s*(r+off),z)]
                     for r,z in sections],(2 if off==0. else 1),flip=(s>0)==(off==0.),closed=False)
        for x in (4.1,m):
            v.strip([[(x,s*r,z),(x,s*(r-.062),z)] for r,z in sections],6,closed=False)
        v.strip([[(a,s*(2.441+d),bottom+h) for a in (4.099,m+.01)]
                 for d,h in [(0.,.034),(0.,0.),(-.064,0.),(-.064,.036)]],
                [1,2,6],closed=False)
    if close:
        for j in range(1,12):
            a=-pi/2+j*pi/12
            def rib(t,d):
                return [(m+(r-.054-d)*cos(a+t),(r-.054-d)*sin(a+t),z)
                        for r,z in sections[2:]]
            v.strip([rib(*p) for p in ((-.011,0),(-.009,.034),(.009,.034),(.011,0))],
                    [1,6,1],closed=False)
        for z,r in ((move(4.204),2.375),(move(5.076),2.168),(5.522,2.064)):
            v.strip([arc(r+q,z+p) for q,p in ((.011,-.019),(-.029,-.018),
                       (-.033,.011),(.004,.019))],[1,6,1],flip=True,closed=False)
    v.finish(fair,'S-IC lobe and fairing liner',mats)


def mounting(parent,index,mats):
    # F-1 interface plan, CR-61390 p141. With the single turbopump on
    # the inboard side the two thrust vector control attachments are on
    # the *outboard* half, at right angles to one another. Engine 5 is
    # fixed on the vehicle centreline. Omit both old dummy cylinders.
    for ob in parent.children:
        if role(ob,'Studs') and ob.data.vertices[0].co.z<.35:
            ob.hide_render=True
        if any(role(ob,n) for n in ('Head lockwire','Gimbal packing','Captive wire',
                                     'Gimbal','Ram','Gimbal blanket','Boot bead',
                                     'Shield inserts','Jacket lap')):
            ob.hide_render=True
        if ob.name.startswith(('BELLS_F1.Expansion seal','BELLS_F1.Outer seal bolts',
                               'BELLS_F1.Radial seal straps')):
            ob.hide_render=True
    # Thermal blanket on the forward support and its circumferential
    # clamp bands. Small non-axisymmetric folds, locked to the material.
    v=Skin()
    t=np.linspace(0,tau,80,endpoint=False)
    def ring(z,r,amp=.008):
        radius=r+amp*(np.sin(15*t+z*4.3)+.5*np.sin(37*t+z*1.31))
        return list(zip(radius*np.cos(t),radius*np.sin(t),np.full(len(t),z)))
    profile=[(4.105,.652),(4.17,.702),(4.227,.705),(4.261,.726),
             (4.31,.716),(4.345,.701),(4.653,.678),(4.728,.703),
             (4.769,.701),(4.849,.559),(4.95,.535),(5.25,.478),
             (5.29,.505),(5.338,.509),(5.36,.485),(5.48,.477),
             (5.548,.514),(5.59,.578),(5.613,.609),(5.706,.619),
             (5.742,.665),(BASE-.0004,.67)]
    v.strip([ring(*p) for p in profile],
            [2,0,1,2,1,0,1,2,0,0,0,1,2,1,0,1,2,1,0,1,0])
    jacket=v.finish(parent,'Thrust mount jacket',mats)
    jacket['flexible']=True
    if index==4:return
    for sign in (-1,1):
        # 35.4 inches at the lower actuator clevis. A tapered boot
        # joins the ram to the support built into the conical fairing.
        x=V((1,sign,0)).normalized()
        y=V((-sign,1,0)).normalized()
        low=.535*x+V((0,0,3.693))
        joint=(35.4*INCH*sqrt(2.))*x+V((0,0,4.38))
        high=1.591*x+V((0,0,BASE-.096))
        v=Skin()
        for a,b,p in [
            (low,joint,[(-.045,.088,0),(0.,.133,2),(.049,.133,2),(.064,.116,0),
                        (.097,.118,0),(.138,.087,1),(.43,.082,0),(.71,.089,1),
                        (.735,.125,2),(.831,.132,1),(.96,.128,0),(1.077,.097,2)]),
            (joint,high,[(-.057,.154,0),(-.028,.16,2),(.068,.161,2),(.083,.141,1),
                         (.48,.139,0),(.49,.155,1),(.517,.155,2),(.53,.138,1),
                         (.755,.139,0),(.804,.172,0),(.896,.181,1),(1.,.216,2)])]:
            if a==joint:first_moving=len(v.points)
            along=(b-a).normalized()
            across=y.cross(along).normalized()
            curve=[(across*cos(t)+y*sin(t)) for t in np.linspace(0,tau,28,endpoint=False)]
            v.strip([[(a+(b-a)*f+rad*d)[:] for d in curve] for f,rad,_ in p],
                    [idx for _,_,idx in p[1:]])
        # Fixed thrust-structure attachment. Bridge the inclined end
        # to a flush flange. Do not send the rod through the lobe.
        end_moving=len(v.points)
        v.strip([[(high+V((r*cos(t),r*sin(t),z)))[:]
                  for t in np.linspace(0,tau,28,endpoint=False)]
                 for z,r in ((-.04,.159),(.052,.181),(.061,.219),(.095,.219))],
                [0,2,1])
        piston=v.finish(parent,'F1 servoactuator',mats)
        piston['joint'],piston['fixed']=tuple(joint),tuple(high)
        piston['first_moving']=first_moving
        piston['end_moving']=end_moving


def engines(key,scene):
    roots=sorted([o for o in scene.objects if o.type=='EMPTY' and F1.search(o.name)
                  and o.parent and role(o.parent,'SIC.Datum')],key=lambda o:o.name)
    if not roots:return
    assert len(roots)==5
    close=key.startswith(('LB.','LC.S1','LC.S3'))
    mats=metal()
    hearth(roots[0].parent,mats,close)
    cowls=[o for o in roots[0].parent.children if re.search(r'[._]Fairing\.[A-D]$',o.name)]
    assert len(cowls)==4
    for ob in cowls:fairing(ob,mats,close)
    for i,o in enumerate(roots):
        hidden=0
        for ob in o.children:
            if (any(role(ob,stem) for stem in ('Duct','Joint','Turbine','Manifold blanket',
                    'Duct collar','Folded cuff','Manifold entry'))
                or name(ob).startswith(('BELLS_Exhaust duct cuffs','BELLS_F1.Manifold binding ',
                                         'BELLS_F1.Retainers '))):
                hidden+=int(role(ob,'Duct'))
                ob.hide_render=True
        assert hidden==2,(o.name,hidden)
        if i<4:
            outward=o.location.normalized()
            rotation=o.matrix_local.to_quaternion()
            assert (rotation@V((1,0,0))).dot(outward)>.97,(o.name,tuple(o.rotation_euler))
        mounting(o,i,mats)
        cover(o,mats)
        if key.startswith('LB.'):liner(o,mats)
        one=insulated(o,mats,close)
        one['single_pump']=True
    print('F1',key,len(roots),'single turbine installations',round(EXIT,5),round(EXT,5),flush=True)


def black_lacquer(sic):
    # Repaint the cable tunnel as a continuous chase. A local position
    # texture has the same origin as the tank plates, even on the clips.
    mat=form('S-IC black roll reference',(.016,.016,.017),.12,.44,.00023,47.)
    g=Field(mat)
    co=g.node('TexCoord')
    co.object=sic
    split=g.node('SeparateXYZ')
    g.set(split.inputs[0],co.outputs['Object'])
    z=split.outputs['Z']
    bs=g.n['Principled BSDF']
    edge=g.math('ADD',g.math('LESS_THAN',z,18.77),g.math('GREATER_THAN',z,39.13))
    g.set(bs.inputs[0],g.rgb((.691,.692,.646,1.),g.src(bs.inputs[0]),edge))
    return mat


def station(ob):
    # Project onto the actual faceted paint surface without scaling the
    # radial clearance. A scale of the complete patch would make it float
    # or intersect the tank, especially on the wide station-III legend.
    if ob.type=='FONT' or len(ob.data.vertices)<=8 and role(ob,'Station pad'):
        if ob.type=='FONT':
            ob.scale.x*=.69
            ob.scale.y*=.72
        else:
            ob.scale.y*=.60
            ob.scale.z*=.785
        return
    if ob.data.users>1:ob.data=ob.data.copy()
    basis=ob.matrix_local.copy()
    inv=basis.inverted()
    R=5.03
    pitch=pi/192.
    def flat(t):
        return R*cos(pitch)/cos(t%(2*pitch)-pitch)
    letter=role(ob,'Station')
    for v in ob.data.vertices:
        x,y,z=basis@v.co
        phi=math.atan2(y,x)
        center=round(phi*2/pi)*pi/2
        phi2=center+(phi-center)*(.69 if letter else .60)
        r=math.hypot(x,y)+flat(phi2)-flat(phi)
        z=12.61+(z-12.61)*(.72 if letter else .785)
        v.co=inv@V((r*cos(phi2),r*sin(phi2),z))
    ob.data.update()


def first_stage(key,scene):
    # Flight manual SA-504 §IV and AS-506 technical summary PDF p.42.
    # They are INSIDE the four cowlings. The gases break through the
    # forward part of each fairing on ignition. The S-II pair of solids
    # on a different stage and the separation plume clocks are untouched.
    sic=next((o for o in scene.objects if role(o,'SIC.Datum')),None)
    if not sic:return
    plates=0
    covers=0
    lacquer=black_lacquer(sic)
    for ob in sic.children:
        if re.search(r'[_\.]Fairing\.[A-D]$',ob.name):
            for item in ob.children:
                pod=role(item,'Retro')
                port=role(item,'Lip') or role(item,'Port')
                trim=name(item).startswith(('STACK_Retro •','FIN_Retro saddle ',
                        'STACK_Flight.Retro boot','STACK_Flight.Retro retaining ring',
                        'STACK_Flight.Erosion ring','STACK_Flight.Socket clamp'))
                if pod or trim:
                    item.hide_render=True
                    covers+=int(pod)
                if port:
                    # The LE asset already carries scorch and seat animation.
                    # Its trimmed lip and bore first appear at separation.
                    item.hide_render=key!='LE.S3'
                    if key=='LE.S2':
                        item.hide_render=True
                        item.keyframe_insert('hide_render',frame=35)
                        item.hide_render=False
                        item.keyframe_insert('hide_render',frame=36)
        if role(ob,'Station') or role(ob,'Station pad') or role(ob,'Station masking'):
            station(ob)
            plates+=int(role(ob,'Station pad'))
        if role(ob,'Conduit'):
            clock(ob,math.radians(11.)-math.atan2(ob.location.y,ob.location.x)%pi)
            for strip in ob.children:
                if strip.type=='MESH' and (role(strip,'Fairing') or role(strip,'Splice')
                                         or role(strip,'Conduit clips')):
                    for slot in strip.material_slots:
                        slot.link='OBJECT'
                        slot.material=lacquer
    assert covers==8 and plates==4,(key,covers,plates)
    print('S-IC',key,'under fairing',covers,'plates',plates,flush=True)


def clock(ob,angle):
    """Rotate the whole local installation about the vehicle axis."""
    assert not ob.animation_data,ob.name
    ob.matrix_basis=Matrix.Rotation(angle,4,'Z')@ob.matrix_basis


def sectors(ob,black):
    # AS-506. +X is position I and +Y position II. Looking aft (from
    # the spacecraft), angle increases counterclockwise. Launch photos
    # S69-40640 and 69-PC-393 have black on the right through both tiers.
    # The tower camera S69-39961 sees the all-black upper II-facing half.
    data=ob.data
    if data.users>1:data=ob.data=data.copy()
    mats=data.materials
    if len(mats)==1:mats.append(black)
    part=role(ob,'Taper flutes')
    folds=len(mats)==4
    for p in data.polygons:
        x,y,z=p.center
        a=math.atan2(y,x)%tau
        mark=a%pi<pi*.5 if z<69.86 else a<pi
        m=p.material_index
        if part:
            if m>5:continue
            p.material_index=(4 if m in (0,4) else 5) if mark else (0 if m in (0,4) else 2)
        else:
            p.material_index=int(mark)+(2 if folds and m>=2 else 0)
    data.update()


def edge(ob,z0,z1):
    data=ob.data
    if data.users>1:data=ob.data=data.copy()
    count=0
    for v in data.vertices:
        if abs(v.co.z-z0)<.002:
            v.co.z=z1
            count+=1
    assert count>0,(ob.name,count)
    data.update()


def feed_cover(conduit,paint):
    # Four external LH2 lines. Match the shape of LE's detailed
    # fairings, narrowing toward the nose. The 0.8 m maximum width is
    # an estimate from the width fraction in 69-HC-340/342.
    if any(role(o,'Feed tunnel cover') for o in conduit.children):return
    old=next(o for o in conduit.children if role(o,'Fairing'))
    old.hide_render=True
    for ob in conduit.children:
        if role(ob,'Splice'):ob.hide_render=True
    skin=Skin()
    def ring(z,w,d):
        return [(d*math.cos(a),w*math.sin(a),z) for a in np.linspace(-pi*.61,pi*.61,21)]
    rings=[(47.645,.118,.036),(47.89,.159,.102),(48.73,.224,.154),
           (49.22,.353,.194),(50.31,.405,.203),(51.31,.391,.190),
           (51.35,.398,.201),(51.395,.397,.200),(51.41,.389,.189),
           (52.21,.327,.178),(53.22,.202,.151),(53.74,.132,.106),
           (53.91,.071,.032),(53.94,.022,-.004)]
    skin.strip([ring(*p) for p in rings],[0]*5+[1,0,1]+[0]*5,closed=False)
    skin.finish(conduit,'S-II LH2 enclosure',[paint,old.data.materials[0]])


def second_stage(key,scene):
    ii=next((o for o in scene.objects if role(o,'SII.Datum')),None)
    if ii is None:return
    ring=next(o for o in ii.children if role(o,'Crossbelt'))
    tank=next(o for o in ii.children if role(o,'Tank'))
    paint=next(o.data.materials[0] for o in ii.children if role(o,'Taper'))
    black=ring.data.materials[0]
    # 69-HC-340 / KSC-269C-3294. The white checks project *above*
    # the second separation. Extend the belt forward, not down onto
    # the checks. Preserve the native ice mesh and all shed animation.
    edge(ring,49.12,50.07)
    # LE has additional shallow corrugations at the bottom of the tank.
    # Lift this entire course monotonically to avoid a folded surface.
    me=tank.data
    if me.users>1:me=tank.data=me.copy()
    for v in me.vertices:
        v.co.z+=.95*max(0.,(54.1-v.co.z)/(54.1-49.12))
    me.update()
    count=0
    for ob in ii.children:
        if any(role(ob,stem) for stem in ('Taper','Taper crown','Crown channels','Taper flutes')):
            sectors(ob,black)
        elif role(ob,'Strake'):
            z=ob.location.z+ob.data.vertices[0].co.z
            if 49.<z<50.:
                for s in ob.material_slots:
                    s.link='OBJECT'
                    s.material=black
        elif role(ob,'Conduit'):
            clock(ob,pi/4)
            feed_cover(ob,paint)
            count+=1
        elif any(role(ob,s) for s in ('Feed extension','Feed join','Feed cover',
                                      'S-II chase flashings')):
            clock(ob,pi/4)
    assert count==4,(key,count)
    print('S-II',key,count,'LH2 lines',flush=True)


def third_stage(key,scene):
    iv=next((o for o in scene.objects if role(o,'SIVB.Datum')),None)
    if iv is None:return
    a=b=0
    for ob in iv.children:
        if role(ob,'Auxiliary unit'):
            clock(ob,-pi/4)
            a+=1
        if role(ob,'Conduit'):
            # NTRS 19700011707, PDF p.64: looking aft, APS at I & III.
            # Estimate the two tunnel angles from the plan view.
            clock(ob,math.radians(101. if ob.location.x>0 else 48.)-
                  math.atan2(ob.location.y,ob.location.x))
            b+=1
    assert a==b==2,(key,a,b)
    if key.startswith('D.'):
        import sivb_detail
        sivb_detail.upgrade_stage_and_j2(key,scene)
    print('S-IVB',key,a,'APS at I and III',flush=True)
