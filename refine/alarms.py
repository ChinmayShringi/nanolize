"""Legible DSKY readback. Move the existing digit switches, never paint digits."""
import bpy

from retime import timeline, sample_action
from switches import CUTS, warp


def apply(key,scene):
    length=CUTS[key][-1][-1]
    camera=scene.camera
    last=scene.frame_end
    assert last==CUTS[key][-1][0]
    # The camera move has its own clock. Keep it floating past the
    # readout at a continuous speed through a long radio reply.
    samples=timeline([(1,length,lambda t:1.+(last-1)*(t-1)/(length-1.))])
    sample_action(camera,samples)
    sample_action(camera.data,samples)
    skip={ob.animation_data.action for ob in (camera,camera.data)
          if ob.animation_data and ob.animation_data.action}
    changed=0
    for action in bpy.data.actions:
        if action in skip or action.users==0:continue
        for fc in action.fcurves:
            if not fc.keyframe_points:continue
            points=fc.keyframe_points
            if points[-1].co.x<38:continue
            for p in reversed(points):
                a,b,c=p.handle_left.x,p.co.x,p.handle_right.x
                p.co.x=warp(key,b)
                p.handle_left.x=warp(key,a)
                p.handle_right.x=warp(key,c)
            fc.update()
            changed+=1
    if key=='I.S1':
        camera.data.lens=44.5
        camera.data.shift_x=.157
        camera.data.shift_y=.035
    else:
        # Keep PROG 64 and COMP ACTY inside the top edge across the whole macro.
        camera.data.lens=48.5
        camera.data.shift_y=.052
    scene.frame_end=length
    # Authentic Apollo Block II DSKY COMP ACTY: opaque dark legend masked
    # over a glowing green EL rectangle, matching PROG / VERB / NOUN.
    panel=bpy.data.objects['DSKY_D.Guidance']
    comp=bpy.data.objects.get('DSKY_D.Legend.012')
    ff=bpy.data.objects.get('DSKY_D.Filter frame')
    ink=bpy.data.materials.get('DSKY_D.Type')
    if comp and ff and ink and 'DSKY_D.CompActyBox' not in bpy.data.objects:
        wafer=ff.copy()
        wafer.name='DSKY_D.CompActyBox'
        wafer.data=ff.data.copy()
        scene.collection.objects.link(wafer)
        wafer.parent=panel
        wafer.location=(.0229,-.007303,.0775)
        # Filter frame is 23.0 x 6.5 mm; stretch Z to 18.0 mm for 2-line COMP ACTY.
        wafer.scale=(1.,ff.scale.y,18.0/6.5)
        wafer.visible_shadow=False
        comp.data.materials.clear()
        comp.data.materials.append(ink)
    # Check against the locked Blender cells. 1 and 2 use disjoint
    # strokes, always preserve the leading zero and the blank sign.
    def strokes(f):
        return tuple(sorted(ob.name for ob in panel.children if ob.get('cell','').startswith('R1')
                            and not ob.animation_data.action.fcurves.find('hide_render').evaluate(f)))
    if key=='I.S1':
        assert strokes(38)!=strokes(39)==strokes(65)!=strokes(66)
    else:
        assert strokes(73)!=strokes(74)==strokes(242)!=strokes(281)==strokes(301)
    scene.frame_set(1)
    print('DISPLAY',key,length,changed,flush=True)
