"""Blender: check the installed engine strokes, clearances and inlet registration."""
from pathlib import Path
import sys
import math
import json
import bpy
import numpy as np
from mathutils import Vector as V
sys.path.insert(0,str(Path(__file__).resolve().parent))
from shot import revise
from cant import PIVOT,COMMAND,RAMP,MAX
from saturn import F1,role
from check_boost import body,collisions


def pose(scene,f,engines,media,cowl):
    scene.frame_set(int(f),subframe=f-int(f))
    dg=bpy.context.evaluated_depsgraph_get()
    datum=engines[0].parent
    xf=datum.matrix_world.inverted()
    yaxis=V((0,0,1))
    states=[]
    elapsed=20+(f-1)/24
    q=MAX*max(0.,min(1.,(elapsed-COMMAND)/RAMP))
    for i,eng in enumerate(engines):
        e=eng.evaluated_get(dg)
        p=eng.matrix_local
        core=media[i].evaluated_get(dg)
        align=p.inverted()@xf@core.matrix_world
        lip_error=(align.translation-V((0,0,-2.44))).length
        r=p.translation.xy.length
        if i==4:
            assert r<1.e-4
            continue
        pivot_error=abs((p@PIVOT).xy.length-2.**.5*3.26789)
        direction=p.to_3x3()@yaxis
        theta=math.atan2(direction.xy.length,direction.z)
        assert abs(theta-q)<1.e-5
        strokes=[]
        fixed=[]
        for o in eng.children:
            if 'stroke' not in o:continue
            strokes.append(o['stroke'])
            point=o.evaluated_get(dg).data
            j=o['end_moving']
            tip=sum((v.co for v in list(point.vertices)[j-28:j]),V())/28
            position=p@tip
            start=eng.location.copy()
            diagonal=(p@PIVOT).xy.normalized()
            head=o['fixed']
            zero=V((diagonal.x,diagonal.y,0.))
            target=zero*(3.26789*2.**.5+head[0])+yaxis.cross(zero)*head[1]+yaxis*head[2]
            fixed.append((target-position).length)
        assert len(strokes)==2
        states.append(dict(engine=i+1,angle_deg=math.degrees(theta),radius=r,
                 error_gimbal=pivot_error,error_fixed=max(fixed),error_lip=lip_error,
                 full_stroke_m=strokes[0]))
    # Include the static shield and its lobe in the swept-volume check.
    moving=[ob for e in engines for ob in e.children_recursive]
    region=(-.10,5.779)
    xs=np.asarray(xf)
    first=body(moving,dg,xs,region)
    second=body(cowl,dg,xs,region)
    hits=list(collisions(first,second))
    print('GIMBAL',f,states[0],len(hits),hits[:3],flush=True)
    return dict(frame=f,poses=states,hits=hits)


def run(path,out):
    bpy.ops.wm.open_mainfile(filepath=str(path.resolve()),use_scripts=False)
    scene=bpy.context.scene
    revise('LD.S1',scene)
    engines=sorted([o for o in scene.objects if o.type=='EMPTY' and F1.search(o.name)
                  and o.parent and role(o.parent,'SIC.Datum')],key=lambda o:o.name)
    datum=engines[0].parent
    media=[scene.objects['CORE_S1.Lip'+str(i)] for i in range(1,6)]
    rigid=[ob for c in datum.children if c not in engines for ob in [c,*c.children_recursive]
           if not ob.name.startswith(('LIFE_','CORE_','RIM_','PEEL_'))]
    data=[pose(scene,f,engines,media,rigid) for f in (1,15.4,18.75,24,27.4,32,39.4,71)]
    out.write_text(json.dumps(data,indent=1)+'\n')

if __name__=='__main__':run(*map(Path,sys.argv[sys.argv.index('--')+1:]))
