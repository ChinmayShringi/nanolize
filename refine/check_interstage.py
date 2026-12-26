"""Sample the actual rigid-body transforms of the S-IC and S-II aft skirt.
Call under Blender with original build path and output JSON file after --.
Mesh volumes (flame, atmosphere), camera seats, ice and sunlight are excluded.
"""
import bpy
from pathlib import Path
import sys
import numpy as np
import json

sys.path.insert(0,str(Path(__file__).resolve().parent))
from shot import revise
from check_boost import body,collisions

def meshes(obj,dg,window):
    # Filter dynamic luminous media before triangulating. The hardware
    # stays rigid over the few frames in which the boundaries pass.
    group=[ob for ob in obj.children_recursive
           if not ob.name.startswith(('FAN_','HYDRO_','CORE_','BURST_','LOOK_','LIFE_'))
           and ob.name not in ('BOOST_SIC.Ice','STACK_SII.Ice')]
    xf=np.asarray(obj.matrix_world.inverted())
    return body(group,dg,xf,window)

def move(group,xf):
    return [(name,p@xf[:3,:3].T+xf[:3,3],f) for name,p,f in group]

def run(path,shot):
    bpy.ops.wm.open_mainfile(filepath=str(path/shot/'graded.blend'),use_scripts=False)
    sc=bpy.context.scene
    revise(shot,sc)
    if shot=='LE.S2':
        keys=['SIC','Ring','SII']
        frames=[36.+i*.5 for i in range(40)]
        window=(41.35,44.50)
    else:
        keys=['Ring','SII']
        frames=[19.+i*.5 for i in range(100)]+[70,110,159]
        window=(41.35,48.7)
    objs=[sc.objects['BASE.'+n+'.Datum'] for n in keys]
    sc.frame_set(int(frames[0]))
    dg=bpy.context.evaluated_depsgraph_get()
    groups=[meshes(o,dg,window) for o in objs]
    print('GROUPS',shot,[len(g) for g in groups],flush=True)
    rows=[]
    for f in frames:
        sc.frame_set(int(f),subframe=f-int(f))
        inv=objs[-1].matrix_world.inverted()
        rel=[np.asarray(inv@o.matrix_world) for o in objs]
        a=move(groups[0],rel[0])
        b=sum((move(g,m) for g,m in zip(groups[1:],rel[1:])),[])
        zmax=max(float(p[:,2].max()) for _,p,_ in a)
        zmin=min(float(p[:,2].min()) for _,p,_ in b)
        contacts=[] if zmax<zmin else list(collisions(a,b))
        print('SEP',shot,f,'%.4f %.4f %.4f'%(-rel[0][2,3],zmax,zmin),
              len(contacts),str(contacts[:2]),flush=True)
        rows.append(dict(frame=f,offset=-rel[0][2,3],aft_max=zmax,fwd_min=zmin,pairs=contacts))
    return rows

if __name__=='__main__':
    inp,out=map(Path,sys.argv[sys.argv.index('--')+1:])
    result={k:run(inp.resolve(),k) for k in ('LE.S2','LE.S4')}
    out.write_text(json.dumps(result,ensure_ascii=False,indent=1)+'\n')
