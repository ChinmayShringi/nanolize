"""Fit the detailed, deployed LM from the orbital sequence over the LROC site.

Run in Blender 4.5 with -- base_build_dir alternate_build_dir.
Existing packed negatives remain untouched. Only the aircraft hierarchy
is appended, so the lunar sky still has exactly one physical Sun.
"""
import bpy
from collections import Counter
import hashlib
from pathlib import Path
import sys
import json
from mathutils import Matrix


def assemble(base,output):
    (output/'I.S6').mkdir(parents=True,exist_ok=True)
    bpy.ops.wm.open_mainfile(filepath=str(base/'I.S6/locked.blend'),use_scripts=False)
    scene=bpy.context.scene
    scene.frame_set(1)
    site=scene.objects['BASE_SITE']
    keep={*site.children_recursive,site,site.parent,scene.camera}
    visible={o for o in keep if o.type=='MESH' and not o.hide_render}
    assert any(o.name=='MARE_G.Tranquility' for o in visible)
    assert scene.objects['LOOK_Sun'] in keep
    assert scene.objects['LIFE_D.Sheet'] in keep
    for ob in list(scene.objects):
        if ob not in keep:
            bpy.data.objects.remove(ob,do_unlink=True)
    bpy.data.orphans_purge(do_recursive=True)
    with bpy.data.libraries.load(str(base/'F.S3/locked.blend'),link=False) as (src,dst):
        dst.objects=list(src.objects)
    eagle=next(o for o in dst.objects if o and o.name=='BASE_Eagle')
    group=bpy.data.collections.new('Eagle in descent configuration')
    scene.collection.children.link(group)
    children=[eagle,*eagle.children_recursive]
    print('EAGLE hierarchy',len(children),Counter(x.name.split('_')[0] for x in children))
    for ob in children:
        assert ob.type not in ('CAMERA','LIGHT'),ob.name
        group.objects.link(ob)
    eagle.animation_data_clear()
    eagle.matrix_world=Matrix.Identity(4)
    bpy.context.view_layer.update()
    assert 1100<len(children)<3000
    assert all(v.name in scene.objects for v in visible)
    # Check units and handedness before the two scenes are combined.
    pos={side:scene.objects['FEET_'+side+' pad joint'].matrix_world.translation
         for side in ('Front','Aft','Left','Right')}
    print('PAD CHECK',pos,flush=True)
    assert abs(pos['Front'].y+4.242)<.005 and abs(pos['Right'].x+4.242)<.005
    assert not any(o.type=='LIGHT' and o.name!='LOOK_Sun' and not o.hide_render for o in scene.objects)
    scene['exterior']='F.S3'
    bpy.data.orphans_purge(do_recursive=True)
    packed=output/'I.S6/locked.blend'
    bpy.ops.wm.save_as_mainfile(filepath=str(packed),compress=True,check_existing=False)
    with packed.open('rb') as f:
        h=hashlib.file_digest(f,'sha256').hexdigest()
    (packed.parent/'scene.json').write_text(json.dumps(dict(key='I.S6',name=packed.name,sha256=h))+'\n')
    print('EXTERIOR',h,flush=True)


if __name__=='__main__':
    assemble(*(Path(p).resolve() for p in sys.argv[sys.argv.index('--')+1:]))
