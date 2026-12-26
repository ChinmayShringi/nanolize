"""Use the two mating halves, cables, snubbers and capture latches from D.S5.

Run Blender with -- <original build> <new build> F.S1 F.S2 F.S3 F.S4.
Keep the entire CSM and LM, finish, lens, tracking and lunar meshes from F.
"""
import bpy
from pathlib import Path
import sys,hashlib,json
from mathutils import Matrix


def pack(folder,out,key):
    base=folder/key
    src='graded.blend' if (base/'graded.blend').exists() else 'locked.blend'
    bpy.ops.wm.open_mainfile(filepath=str(base/src),use_scripts=False)
    scene=bpy.context.scene
    scene.frame_set(1)
    for o in scene.objects:
        if o.name.startswith('SEAL_'):
            o.hide_render=True
    with bpy.data.libraries.load(str(folder/'D.S5/locked.blend'),link=False) as (original,dest):
        dest.objects=[o for o in original.objects if o.startswith(('PROBE_','DROGUE_'))]
    assembly=set(dest.objects)
    roots={'MIRROR_CSM.CM':'BASE_CM','EAGLE_LM.Ascent':'BASE_Ascent'}
    group=bpy.data.collections.new('CM 107 / LM 5 · coupled')
    scene.collection.children.link(group)
    for ob in assembly:
        if ob.parent not in assembly:
            assert ob.parent.name in roots,ob.name
            ob.parent=scene.objects[roots[ob.parent.name]]
            ob.matrix_parent_inverse=Matrix.Identity(4)
        group.objects.link(ob)
    assert len(assembly)==1374
    assert len(scene.objects['PROBE_CSM.Probe'].children_recursive)>50
    scene['coupling']='D.S5'
    bpy.data.orphans_purge(do_recursive=True)
    bpy.context.view_layer.update()
    unbound=[i.name for i in bpy.data.images if i.source=='FILE' and not i.packed_file and i.users and i.filepath]
    if unbound:raise ValueError(unbound)
    dst=out/key
    dst.mkdir(parents=True,exist_ok=True)
    path=dst/src
    bpy.ops.wm.save_as_mainfile(filepath=str(path),compress=True,check_existing=False)
    with path.open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
    (dst/'scene.json').write_text(json.dumps(dict(key=key,name=src,sha256=digest))+'\n')
    print('COUPLED',key,len(assembly),src,digest,flush=True)


if __name__=='__main__':
    args=sys.argv[sys.argv.index('--')+1:]
    for key in args[2:]:
        pack(Path(args[0]).resolve(),Path(args[1]).resolve(),key)
