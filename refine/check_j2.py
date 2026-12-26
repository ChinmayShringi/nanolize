"""Installed J-2 clearances. Run under Blender with build directory and JSON after --."""
import bpy
from pathlib import Path
import sys, json
import numpy as np
from math import pi, radians, floor
from mathutils import Quaternion as Q

sys.path.insert(0,str(Path(__file__).resolve().parent))
from shot import revise
from j2 import axis,Z,UNLOADED,POWERED,HINGE,EXIT,MOUNT,CLIP,FACE,SLOT,THETA,clock,loads
from check_boost import body,collisions


def run(root,key,frames):
    bpy.ops.wm.open_mainfile(filepath=str(root/key/'graded.blend'),use_scripts=False)
    sc=bpy.context.scene
    revise(key,sc)
    datum=sc.objects['BASE.SII.Datum']
    bell=[sc.objects['BELLS_J2.'+str(i+1)] for i in range(5)]
    cover=[o for o in datum.children if o.name.startswith(('506 S-II • sector','506 S-II • segmented','506 S-II • forward'))]
    assert len(cover)==6
    seats=[sc.objects['506 S-II • flexible curtain '+str(i+1)] for i in range(5)]
    rows=[]
    for f in frames:
        sc.frame_set(floor(f),subframe=f-floor(f))
        dg=bpy.context.evaluated_depsgraph_get()
        inv=datum.matrix_world.inverted()
        xf=np.array(inv)
        hardware=[body(o.children_recursive,dg,xf,(42.,45.49)) for o in bell]
        plate=body(cover,dg,xf,(42.,45.49))
        contacts=[]
        ferrule_error=lip_error=hinge_error=0.
        w=float(np.interp(f,*zip(*loads(key))))
        angles=[]
        for i,group in enumerate(hardware):
            assert group and plate
            for other in hardware[i+1:]+[plate]:
                contacts.extend(collisions(group,other))
            u=axis(pi*.25+i*pi*.5)
            a=(UNLOADED+(POWERED-UNLOADED)*w) if i!=4 else 0.
            angles.append(a)
            pivot=(MOUNT if i!=4 else 0.)*u+HINGE*Z
            q=Q(u.cross(Z),radians(a))
            world=inv@bell[i].matrix_world
            hinge_error=max(hinge_error,(world@(Z*(HINGE-EXIT))-pivot).length)
            lip_error=max(lip_error,(world.translation-pivot-q@(Z*(EXIT-HINGE))).length)
            fabric=seats[i].evaluated_get(dg)
            v=u.cross(Z)
            for j in range(81 if i!=4 else 160):
                t=-THETA+2.*THETA*j/80 if i!=4 else 2.*pi*j/160
                d=Q(Z,t)@(-u)
                joint=(inv@bell[i].parent.matrix_world)@(d*.809+Z*(CLIP-HINGE))
                r=(inv@fabric.matrix_world)@fabric.data.vertices[j].co
                ferrule_error=max(ferrule_error,(joint-r).length)
        row=dict(frame=f,range_time=clock(key,f),outboard_deg=angles[0],pairs=contacts,
                 pivot_m=hinge_error,lip_m=lip_error,curtain_m=ferrule_error)
        rows.append(row)
        print('SEAT',key,f,'%.5f %.7f %.7f %.7f'%(angles[0],hinge_error,lip_error,ferrule_error),
              len(contacts),str(contacts[:2]),flush=True)
    return rows


if __name__=='__main__':
    root,out=map(Path,sys.argv[sys.argv.index('--')+1:])
    table={'LE.S2':[36,77,81.5,85],'LE.S3':[1,9,15.5,20,26.5,31,37,47,54,70],'LE.S4':[1,89,152]}
    result={k:run(root.resolve(),k,frames) for k,frames in table.items()}
    out.write_text(json.dumps(result,indent=1,ensure_ascii=False)+'\n')
    for rows in result.values():
        assert all(not v['pairs'] and max(v['pivot_m'],v['lip_m'],v['curtain_m'])<.00025 for v in rows)
