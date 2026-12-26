"""TSM counter-arm on the outboard side of the ML-1 pivot.

The E-8 film shows a long tapered member following each inboard plate
down on the opposite side of the axle. Reconstruct length and taper
from the film. Recess the pedestal, retain both sets of outboard braces,
route services up the sides and allow for the sweep of the counter-arm.
No engineering drawing for the interior of this pedestal was found.
"""
from math import cos,sin,pi
from mathutils import Vector as V
import bpy,bmesh
import numpy as np
from saturn import form,role
from holddown import Steel
from casting import panel

# Local z of axle 3.25 m. Keep the casing tangent to the inner halves
# of the original pair of cheeks. All lengths in the mast frame.
L=2.255
SLOTTED=('Mast iron','TSM_plinth','Mast_rear_lines','Mast bolts',
         'Joint_angles','Braids','Screen_hardware','Post_seats','Latchplates')


def arm(tail,m,close):
    k=Steel(tail,m,0.,close)
    def section(x,d=0.):
        t=(x-.09)/(L-.09)
        z=-.037-.047*t
        r=.033-.018*t
        w=.298-.156*t+d
        h=.209-.099*t+d
        return [(x,y,z+v) for y,v in [(w,-h+r),(w,h-r),(w-r,h),(-w+r,h),
                (-w,h-r),(-w,-h+r),(-w+r,-h),(w-r,-h)]]
    hull=k.flat
    hull.strip([section(x,d) for x,d in ((.092,-.013),(.108,0.),(L-.022,0.),(L,-.018))],3)
    hull.faces.extend([tuple(range(7,-1,-1)),tuple(range(24,32))])
    hull.indices.extend((3,3))
    for x in (.238,.715,1.493,L-.12):
        hull.strip([section(x+dx,d) for dx,d in [(-.021,.001),(-.017,.006),
                   (-.013,.009),(.012,.009),(.018,.006),(.022,.001)]],[4,0,0,0,4])
        for s in (-1,1):
            _,w,z=section(x,.01)[0]
            for z1 in (z+.013,-z-.098):k.bolt(x,s*w,z1,.012,1,s)
    for s in (-1,1):
        panel(tail,'TSM arm trunnion',[(-.095,.092),(.292,.168),(.62,.115),
                  (.68,-.093),(.618,-.222),(.022,-.142)],s*.293,.041,m[0],.008)
        if close:
            for j in range(11):
                x=.387+j*.164
                k.bolt(x,s*section(x)[0][1],-.069,.010,1,s)
    k.finish('TSM counter-arm')


def frame(base,m,close):
    k=Steel(base,m,0.,close)
    k.slab(.391,0,.491,1.193,1.124,.563,3,.026)
    k.slab(.388,0,.785,1.13,1.04,.043,2,.009)
    # Upper plinth is open to the rear. Body panels on each cheek continue
    # to use the old paint, hinges, louvres and corner reinforcements.
    for s in (-1,1):
        panel(base,'TSM plinth',[(-.272,.206),(1.048,.206),(.924,1.714),
                 (-.325,1.714)],s*.477,.193,m[3],.027,close)
        for x in (.14,.625):
            k.bolt(x,s*.403,.876,.035,1,-s)
        # Straight restraint strap on the sides of the opening.
        k.slab(.112,s*.451,1.666,.693,.172,.05,0,.009)
    k.finish('TSM foundation')


def pipes(origin,m,close):
    k=Steel(origin,m,0.,close)
    for s in (-1,1):
        for index,(x,y,r) in enumerate(((.212,.405,.048),(.392,.471,.046),(.484,.388,.024))):
            path=[]
            for j in range(14):
                u=j/13
                path.append((x+.061*sin(u*pi),s*y,1.667+1.113*u))
            for j in range(1,15):
                a=j*pi/28
                path.append((x+.152*(cos(a)-1.),s*y,2.78+.152*sin(a)))
            for j in range(1,6):
                u=j/5
                path.append(((x-.152)*(1-u),s*(y+.029*u),2.932+.133*u))
            ring=[]
            for j,p in enumerate(path):
                v=(V(path[min(j+1,len(path)-1)])-V(path[max(j-1,0)])).normalized()
                t=v.cross(V((0,1,0))).normalized()
                u=v.cross(t)
                ring.append([V(p)+r*(cos(h*pi/8)*t+sin(h*pi/8)*u) for h in range(16)])
            k.v.strip(ring,[2]*13+[0]*3+[2]*(len(ring)-17))
            for j in (2,6,11):
                k.ring(*path[j],[(r*.95,-.027),(r*1.23,-.023),(r*1.23,.023),(r*.95,.027)],[4,1,4],12)
    k.finish('TSM return lines')


def admit(ob,mount):
    """Discard complete transverse bars, never individual visible faces.

    The project batches separate members by alloy and adds bevel modifiers.
    Find connected components in the original mesh before beveling them.
    """
    old=ob.data
    xform=mount.matrix_world.inverted()@ob.matrix_world
    if ob.type!='MESH' or old.shape_keys or not len(old.vertices):return
    b=bmesh.new()
    b.from_mesh(old)
    used=set()
    omit=[]
    for v in b.verts:
        if v in used:continue
        todo=[v]
        used.add(v)
        group=[]
        while todo:
            here=todo.pop()
            group.append(here)
            for e in here.link_edges:
                w=e.other_vert(here)
                if w not in used:
                    todo.append(w)
                    used.add(w)
        a=np.array([xform@p.co for p in group])
        x,y,z=a.min(0)
        i,j,k=a.max(0)
        # Slot runs from heel of arm to the unobstructed aft face.
        if i<-.126 or x>2.41 or y>.343 or j<-.343 or k<.82 or z>3.578:continue
        if z<.85 and k>2.:continue
        omit.extend(group)
    if omit:
        if len(omit)==len(b.verts):
            ob.hide_render=True
        else:
            if old.users>1:ob.data=old.copy()
            bmesh.ops.delete(b,geom=omit,context='VERTS')
            b.to_mesh(ob.data)
            ob.data.update()
    b.free()


def apply(scene,key):
    if not key.startswith(('LA.','LB.','LC.')):return
    tails={int(o.name[-1]):o for o in scene.objects if o.name.endswith(('M.Tail1','M.Tail2','M.Tail3'))}
    if not tails:return
    assert len(tails)==3
    scene.frame_set(scene.frame_current)
    m=[form('TSM cast',(.15,.146,.137),.59,.453,.00071,127.,.381),
       form('TSM plated',(.367,.359,.337),.83,.289),
       form('TSM cable',(.028,.029,.033),.14,.48),
       form('TSM shell',(.212,.201,.179),.43,.484,.00085,91.,.43),
       form('TSM stain',(.246,.219,.177),.68,.462)]
    for i,tail in tails.items():
        root=tail.parent
        while root and not root.name.endswith(('Mast1-2','Mast3-2','Mast3-4')):root=root.parent
        assert root
        exclude=set(tail.children_recursive)
        for ob in root.children_recursive:
            if ob in exclude or ob.hide_render:continue
            if any(role(ob,n) for n in ('Mast footing','Umbilical','Instrument loom','Insulated service',
                                        'Air gasket','Wire retainer')) or ob.name.startswith(('DECK_Plugboard_',
                                        'DECK_Vent_cover_','DECK_Return_')):
                ob.hide_render=True
            elif any(k in ob.name for k in SLOTTED):
                admit(ob,root)
        close=key in ('LC.S1','LB.S6')
        arm(tail,m,close)
        frame(root,m,close)
        pipes(tail.parent,m,close)
    print('TSM',key,len(tails),'aft',L,flush=True)
