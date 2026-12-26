"""Visible LM-5 stowage and fabric corrections, in the module frame.

All directions refer to a landed Eagle. Ladder west, MESA northwest,
SEQ southeast. Keep the strut and four assembled thruster quadrants fixed.
See AS11-40-5914, -5922, -5927, AS11-44-6574, -6581, -6583.
"""
import bpy
from math import pi, sin, cos

PREFIX = {'D':'FOIL_LM.', 'F':'WRAP_', 'G':'SKIRT_LM.', 'J':'LM_Core.'}


def aft_faces(scene, prefix):
    # Complete octagon panels, with their tailored flaps. The matching
    # blanket recess behind each panel travels with it. Retain all deck
    # geometry and strut ties in the original azimuth.
    left,right=[scene.objects[prefix+'Bay '+str(i)] for i in (3,5)]
    assert left.parent==right.parent
    assert abs(left.matrix_local.to_3x3().col[0].dot(right.matrix_local.to_3x3().col[0]))<1.e-5
    fixed=('KEEL_',prefix+'Deck',prefix+'Floor girder','DESCENT_Nickel floor',
           'DESCENT_Nickel return','DESCENT_Crossed rod','DESCENT_Deflector',
           'DESCENT_Foot brace','DESCENT_Plum','DESCENT_Strut end','DESCENT_Outer',
           'DESCENT_Guard ear','DESCENT_Anchor','DESCENT_Lifted floor',
           'SKIRT_LM.Lapped sheet')
    pairs=[(p,q,tuple(p.children)) for p,q in ((left,right),(right,left))]
    changes=[]
    for parent,other,children in pairs:
        for ob in children:
            if ob.name.startswith(fixed):continue
            previous=ob.matrix_local.copy()
            ob.parent=other
            changes.append((ob,previous))
    bpy.context.view_layer.update()
    assert any('Hood' in o.name and o.parent==right for o,_ in changes)
    assert any('losure' in o.name and o.parent==left for o,_ in changes)
    for ob,m in changes:
        assert max(abs(a-b) for row,row1 in zip(m,ob.matrix_local)
                   for a,b in zip(row,row1))<1.e-4,ob.name
    print('QUADRANTS',len(changes),'parts, SEQ on SE, hood on NE',flush=True)


def foil(scene,prefix):
    # Retain the satin black upper valance and the opposite black name
    # panel. Use the existing scene-specific coated film shaders (with
    # packed crinkle maps), including in the close view from Columbia.
    p=scene.objects[prefix+'MESA panel']
    assert p.parent.name==prefix+'Bay 7'
    if prefix=='FOIL_LM.':
        main=scene.objects['FOIL_Ply.Buckled carbon.003']
        donor=scene.objects['FOIL_Ply.Kapton fan.003']
    elif prefix=='LM_Core.':
        main=scene.objects['DESCENT_Bay 7 wrap']
        donor=scene.objects['DESCENT_Bay 6 wrap']
    else:
        main=scene.objects[prefix+'Insulation.022']
        donor=scene.objects[prefix+'Insulation.019']
    material=donor.active_material
    assert main.parent==p.parent and main.active_material!=material
    p.material_slots[0].material=material
    m=main.data
    m.materials.append(material)
    for f in m.polygons:
        if (main.matrix_local@f.center).z<2.729:
            f.material_index=len(m.materials)-1
    # A pressed film layer over the flag support. Existing F geometry
    # already supplies a draped patch and a separate 50-star cloth decal.
    if len(p.data.vertices)>500:
        for v in p.data.vertices:
            x,y,z=v.co
            edge=min(1.,max(0.,max(abs(x)-.354,abs(z-1.972)-.199)/.052))
            v.co.y+=edge*(.0035*sin(47*x+4*z)+.0042*cos(20*x-5*z)
                                -.0054*abs(sin(39*x+3*z+sin(17*z))))
    p.data.update()
    m.update()
    print('MESA',material.name,flush=True)


def nozzle(scene, name='SKIRT_LM.DPS outside'):
    # The powered engine can retain its hot interior. On the exterior
    # break up the original narrow glint. Do not alter the gimbal, exit
    # diameter, corrugated ribs or the reflective thrust shield foil.
    from fields import Field
    shell=scene.objects.get(name)
    if not shell or not shell.material_slots:return
    m=shell.active_material.copy()
    shell.material_slots[0].material=m
    g=Field(m)
    surf=next(n for n in g.n if n.type=='BSDF_PRINCIPLED')
    for label,op,limit in (('Roughness','MAXIMUM',.56), ('Metallic','MINIMUM',.18)):
        s=surf.inputs[label]
        g.set(s,g.math(op,g.src(s),limit))


def apply(key,scene,hover=False):
    import radar,deflector
    prefix=PREFIX[key[0]]
    aft_faces(scene,prefix)
    foil(scene,prefix)
    radar.apply(scene,key[0],hover or key.startswith('J.'))
    deflector.apply(scene,key)
    if key=='G.S1':nozzle(scene,'SKIRT_LM.DPS outside')
    elif key.startswith('J.'):nozzle(scene,'DESCENT_Skirt')
