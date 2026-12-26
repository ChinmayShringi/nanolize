"""Transfer only S-II, LET/BPC and S-IVB ullage cases between launch negatives.

Both collections use the same station reference (metres). The orbit negative
contains a much more detailed spacecraft, dock probe, loaded adapter, engine
and a globe. The earlier stage negative has the structure required for boost.
Blender arguments after -- are the archive build dir and a fresh build dir.
"""
import hashlib
import json
from pathlib import Path
import sys

import bpy
from mathutils import Matrix


def assemble(base,output):
    output=output/'D.S1'
    output.mkdir(parents=True,exist_ok=True)
    bpy.ops.wm.open_mainfile(filepath=str(base/'D.S1/locked.blend'),use_scripts=False)
    scene=bpy.context.scene
    scene.frame_set(9)
    stage=scene.objects['STAGE_Stack']
    iv=scene.objects['STAGE_SIVB.Datum']
    with bpy.data.libraries.load(str(base/'LE.S3/graded.blend'),link=False) as (src,dst):
        dst.objects=list(src.objects)
    imported={o.name:o for o in dst.objects if o}
    group=bpy.data.collections.new('AS-506 · late boost')
    ii=imported['BASE.SII']
    let=imported['BASE.LES']
    motors=[o for n,o in imported.items() if n.startswith('STACK_S-IVB ullage mount')]
    assert len(motors)==2
    for parent,root in [(stage,ii),(stage,let),*((iv,o) for o in motors)]:
        root.parent=parent
        root.matrix_parent_inverse=Matrix.Identity(4)
        root.animation_data_clear()
        members=[root,*root.children_recursive]
        attached=set(members)
        for ob in members:
            if ob.type in {'LIGHT','CAMERA'} or ob.name.startswith(('STACK_Spall','STACK_SII.Ice','HYDRO_')):
                continue
            group.objects.link(ob)
            if ob.animation_data:ob.animation_data_clear()
            assert ob.parent in (stage,iv) or ob.parent in attached
        print('HIERARCHY',root.name,len(members),flush=True)
    scene.collection.children.link(group)
    scene['upper']='LE.S3'
    bpy.data.orphans_purge(do_recursive=True)
    bpy.context.view_layer.update()
    print('BOOST STATIONS')
    for name in ['BASE.SII','BASE.LES','STACK_CSM.BPC','SERVICE_CSM.Root','STAGE_SIVB.Datum',
                 'PROBE_CSM.Probe','JET_J2.1','STACK_S-IVB ullage mount','MIRROR_CSM.CM','MIRROR_CSM.Docking collar']:
        if name not in scene.objects:continue
        o=scene.objects[name]
        m=stage.matrix_world.inverted()@o.matrix_world
        print(name,m.translation[:],m.to_euler()[:],o.hide_render)
    assert (scene.objects['STACK_CSM.BPC'].matrix_world.translation-
            scene.objects['SERVICE_CSM.Root'].matrix_world.translation).length<.0001
    assert abs(stage.location.z+91.384)<.0001
    if any(i for i in bpy.data.images if i.source=='FILE' and not i.packed_file and i.users and i.filepath):
        raise RuntimeError('Unpacked image')
    path=output/'locked.blend'
    bpy.ops.wm.save_as_mainfile(filepath=str(path),compress=True,check_existing=False)
    with path.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
    (output/'scene.json').write_text(json.dumps(dict(key='D.S1',name=path.name,sha256=h))+'\n')
    print('LINKED STAGES',h,flush=True)


if __name__=='__main__':
    assemble(*(Path(p).resolve() for p in sys.argv[sys.argv.index('--')+1:]))
