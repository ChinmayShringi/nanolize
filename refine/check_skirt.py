"""Evaluate exit lip and contact sensor against the rendered terrain."""
import bpy,sys,json
from pathlib import Path
import numpy as np
from mathutils import Vector

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import shot

path=Path(sys.argv[sys.argv.index('--')+1])
bpy.ops.wm.open_mainfile(filepath=str(path.resolve()/'J.S6/locked.blend'),use_scripts=False)
scene=bpy.context.scene
shot.revise('J.Bell',scene)
scene.frame_set(98)
dg=bpy.context.evaluated_depsgraph_get()
def get(s):
    return next(o for o in scene.objects if o.name.endswith(('.'+s,'_'+s)))

def bed_height(o):
    a=o.evaluated_get(dg)
    m=a.matrix_world
    inv=m.inverted()
    down=inv.to_3x3()@Vector((0,0,-1))
    def height(p):
        yes,q,n,i=a.ray_cast(inv@Vector((p.x,p.y,2.)),down)
        return (m@q).z if yes else -np.inf
    return height

lip=get('Rolled exit')
tree=[bed_height(o) for o in scene.objects if o.type=='MESH' and o.name.startswith(('SITE_Core.Tranquility','SITE_Core.Left soil'))]
def z(p):return max(h(p) for h in tree)
m=lip.matrix_world
minz=min(v.co.z for v in lip.data.vertices)
rim=np.array([m@v.co for v in lip.data.vertices if v.co.z<minz+.0001])
centre=Vector(tuple(rim.mean(axis=0)))
gap=np.array([p.z-z(p) for p in map(Vector,rim)])
r=dict(exit_centre_m=list(centre),below_axis_m=centre.z-z(centre),
       diameter_m=float(2.*np.linalg.norm(rim-rim.mean(0),axis=1).max()),
       clearance_m=np.percentile(gap,[0,50,100]).tolist())
for side in ('Left','Aft','Right'):
    pivot=get(side+' Probe pivot')
    tip=Vector((0,0,0))
    d=0
    for ob in pivot.children_recursive:
        if ob.type!='MESH' or ob.hide_render:continue
        p=pivot.matrix_world.translation
        for v in ob.data.vertices:
            pt=ob.matrix_world@v.co
            if (pt-p).length>d:
                tip=pt
                d=(pt-p).length
    r[side]=dict(tip=list(tip),radius_from_joint=d,gap_m=float(tip.z-z(tip)))
print('LIP',r,flush=True)
if '--write' in sys.argv:
    dest=Path(sys.argv[sys.argv.index('--write')+1])
    dest.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
