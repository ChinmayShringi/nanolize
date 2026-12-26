"""The two landing radar positions, fixed pedestal and thermal curtain.

NASA TN D-6849, Table I, plus the G-mission pad loads at octal 2522..2525.
The backing, pivot locations and beam cover detail are visual estimates.
See fit_radar.py. Units in m. Mesh +x is LM port, +y aft, +z up.
"""
import math
from math import radians,tau,sin,cos
import bpy
from mathutils import Vector as V,Euler
from holddown import Steel
from saturn import form,mesh

X=V((1,0,0))
Y=V((0,1,0))
Z=V((0,0,1))
AXIS=V((1.467,1.493,1.110))
FACE=V((0,0,-.08255))
SHIELD=V((.752,.886,.760))
PREFIX={'I':'HULL_E.','D':'FOIL_LM.','F':'KEEL_','J':'LM_Core.','G':'SKIRT_LM.'}
A=(5+52.883/60.,5+49.23/60.)
B=(23+57.02/60.,2.94/60.)


def replace(scene,role):
    prefix=PREFIX[role]
    case=scene.objects[prefix+'Landing radar']
    plate=scene.objects[prefix+'Landing radar plate']
    assert (case.location-V((.74,.97,1.32))).length<.0001
    shapes=[case,plate]
    if role=='D':shapes.append(scene.objects['FOIL_Ply.Radar tray'])
    if role=='G':shapes.append(plate.parent)
    for r in shapes:
        for ob in (r,*r.children_recursive):
            if ob.animation_data and ob.animation_data.action:
                assert 'hide_render' not in {fc.data_path for fc in ob.animation_data.action.fcurves}
            ob.hide_render=True
    return case.parent


def node(parent,name,loc,angles=(0,0,0)):
    o=bpy.data.objects.new('LM-5 LR '+name,None)
    bpy.context.scene.collection.objects.link(o)
    o.parent=parent
    o.location=loc
    o.rotation_euler=Euler(tuple(map(radians,angles)))
    return o


class Parts(Steel):
    def __init__(self,parent,mats):
        super().__init__(parent,mats,0,False)

    def rod(self,a,b,r,m=1):
        a,b=V(a),V(b)
        t=(b-a).normalized()
        u=t.orthogonal().normalized()*r
        v=t.cross(u)
        row=[u*cos(j*tau/14.)+v*sin(j*tau/14.) for j in range(14)]
        self.v.strip([[p+d for d in row] for p in (a,b)],m)

    def draw(self,name):
        for batch in (self.v,self.flat):
            if not batch.faces:continue
            ob=mesh(self.parent,'LR '+name,batch.points,batch.faces,
                    self.mats,batch.indices,batch==self.v)
            ob['Landing radar']=name


def slotted(p):
    # Overall envelope 20 x 24.6 x 6.5 inches. The visible dark central
    # trough, white slot bars and ribs follow the oblique inspection views.
    p.slab(0.,0.,.009,.508,.62484,.1471,2,.012)
    p.slab(0.,0.,-.064,.501,.611,.010,1,.003)
    p.slab(0.,0.,-.070,.472,.588,.007,3)
    p.slab(0.,0.,-.074,.453,.575,.007,5)
    for s in (-1,1):
        p.slab(s*.232,0,-.076,.011,.59,.011,1)
        p.slab(0,s*.284,-.076,.457,.012,.012,1)
        p.slab(s*.151,0,-.078,.006,.548,.008,3)
        for j in range(9):
            p.bolt(s*.240,-.264+.066*j,-.0696,.0042,2,-1)
        for j in range(5):
            p.bolt(-.184+.092*j,s*.298,-.0696,.0042,2,-1)
        # Axle bosses taper into the two fixed forks.
        p.ring(0,0,0,[(.046,s*.239),(.046,s*.266),(.032,s*.269),
                      (.032,s*.299),(.0001,s*.299)][::s],1,axis=0)
    for i in range(23):
        y=(i-11)*.0239
        p.slab(0,y,-.0799,.299,.0168,.0053,1,.0008)
        for s in (-1,1):
            p.slab(s*.188,y,-.0793,.065,.012,.005,0,.0006)
        for j in range(11):
            x=(j-5)*.0249+(i%2-.5)*.004
            p.slab(x,y,-.0821,.011,.0021,.0009,3,.0001)
    p.draw('antenna')


def pedestal(p):
    # Tie both sides of the hinge back to the quadrant, clear of the
    # 24-degree travel of the face. The slotted side looks away from the LM.
    p.slab(-.13,-.139,.366,.717,.415,.054,2,.013)
    for s in (-1,1):
        x=s*.286
        p.ring(x,0,0,[(.033,-.014),(.058,-.014),(.062,-.009),(.062,.008),
                      (.058,.014),(.033,.014),(.033,-.014)],0,axis=0)
        p.bolt(x+s*.016,0.,0.,.016,0,s)
        for k in (-1,1):
            a=V((x+s*.0075,0.,.045))
            knee=V((a.x,.090*k,.198))
            b=V((x-.115,-.139+.168*k,.359))
            p.rod(a,knee,.0146)
            p.rod(knee,b,.0146)
            p.slab(*knee,.038,.044,.033,1,.005)
            p.rod(a,a.lerp(knee,.35),.0168,0)
            p.slab(*b,.085,.055,.043,1,.004)
            p.bolt(b.x,b.y,b.z-.022,.007,2,-1)
    p.slab(-.21,-.20,.307,.293,.16,.083,0,.009)
    p.draw('pedestal')


def cover(parent,mats):
    # The rectangular screen in front of the nozzle has a fixed plane.
    # Do not rotate it with the radar. ALSJ AS11-40-5927 shows its supports.
    cloth=node(parent,'suspended shield',SHIELD,(96.2,.54,117.25))
    panel=Parts(cloth,mats)
    panel.slab(0,0,0,.604,.39,.005,4,.001)
    for s in (-1,1):
        panel.slab(s*.299,0,0,.008,.39,.009,0)
        panel.slab(0,s*.192,0,.593,.006,.009,0)
        for i in range(7):
            panel.bolt((i-3)*.091,s*.184,.00255,.0036,2,1)
    panel.draw('fire curtain')
    rods=Parts(parent,mats)
    for s in (-1,1):
        top=SHIELD+cloth.rotation_euler.to_matrix()@V((s*.278,.189,0.))
        anchor=V((top.x+.014,top.y+.017,1.49))
        rods.rod(top,anchor,.009)
        rods.rod(top,anchor+V((.29,.136,-.014)),.0042,0)
        rods.slab(*anchor,.065,.063,.042,0)
    rods.draw('shield supports')


def apply(scene,role,hover=False):
    parent=replace(scene,role)
    mats=[form('LR '+name,rgb,metal,rough,grain,pitch,.17) for name,rgb,metal,rough,grain,pitch in (
        ('flange',(.265,.256,.228),.8,.35,.00013,149.),
        ('milled guide',(.585,.58,.543),.85,.28,.00006,187.),
        ('housing',(.374,.365,.335),.71,.439,.0014,35.),
        ('slot',(.022,.025,.027),.6,.55,.00012,172.),
        ('standoff shield',(.669,.624,.526),.2,.61,.00069,34.),
        ('dielectric',(.506,.488,.465),.15,.54,.00015,105.))]
    root=node(parent,'pedestal',AXIS,(0,0,-A[0]))
    pedestal(Parts(root,mats))
    dish=node(parent,'array',AXIS,(B[hover],0,-A[hover]))
    slotted(Parts(dish,mats))
    cover(parent,mats)
    loc=dish.location+dish.rotation_euler.to_matrix()@FACE
    print('LANDING RADAR',role,'hover',hover,'phase face',tuple(loc),flush=True)
