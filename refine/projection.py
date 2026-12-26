"""Sample the original J1 ship and dust emitters in site coordinates."""
from pathlib import Path
import sys,json
import bpy
import numpy as np
from mathutils import Vector as V, Euler

def sample(path):
    bpy.ops.wm.open_mainfile(filepath=str(path.resolve()),use_scripts=False)
    sc=bpy.context.scene
    body=sc.objects['LM_Core.Eagle']
    emitter=sc.objects['FLOW_Core.Sheet']
    tree=emitter.data.materials[0].node_tree
    density=tree.animation_data.action.fcurves.find('nodes["FLOW_Core.Density"].outputs[0].default_value')
    def point(ob,key,j):
        curves=ob.animation_data.action.fcurves
        return [curves.find(key,index=a).evaluate(j) for a in range(3)]
    out=[]
    for j in range(1,215):
        p=V(point(body,'location',j))
        inv=Euler(point(body,'rotation_euler',j)).to_quaternion().inverted()
        xyz=V(point(emitter,'location',j))
        if j in (1,106,208):
            sc.frame_set(j)
            assert (p-body.matrix_local.translation).length<1e-6
            assert (xyz-emitter.location).length<1e-6
        v=[*-p,*inv,*xyz,density.evaluate(j)]
        out.append([round(t,8) for t in v])
    assert (V(out[0][:3])+V((2.,3.,5.7))).length<1e-5
    assert (V(out[0][7:10])-V((1.7,2.9,-.038))).length<1e-4
    print(len(out),'FRAMES',out[0],out[-1],flush=True)
    return out

if __name__=='__main__':
    src,dst=sys.argv[sys.argv.index('--')+1:]
    vals=sample(Path(src))
    Path(dst).write_text('[\n'+',\n'.join(json.dumps(a) for a in vals)+'\n]\n')
