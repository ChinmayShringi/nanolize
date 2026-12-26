"""Resample physical channels before Cycles, including shutter guards at cuts."""
import numpy as np


def curves(obj):
    if obj is None or not obj.animation_data or not obj.animation_data.action:return ()
    return obj.animation_data.action.fcurves


def timeline(spans):
    """At an editorial cut never blend an outgoing pose with its successor.

    Blender's shutter can request fractional frames on both sides of the
    scene time. Each continuous span carries independent shutter handles.
    """
    samples=[]
    for a,b,fn in spans:
        samples.append((a-.46,fn(a-.46)))
        samples.extend((f,fn(f)) for f in range(a,b+1))
        samples.append((b+.46,fn(b+.46)))
    assert all(a[0]<b[0] for a,b in zip(samples,samples[1:]))
    return samples


def set_curve(fc,values):
    points=fc.keyframe_points
    points.clear()
    points.add(len(values))
    points.foreach_set('co',np.asarray(values,'f').ravel())
    for k in points:k.interpolation='LINEAR'
    fc.update()


def sample_action(obj,samples,predicate=None,trans=None):
    n=0
    for fc in curves(obj):
        if predicate is not None and not predicate(fc):continue
        vals=[(t,fc.evaluate(x)) for t,x in samples]
        if trans:vals=[(t,trans(fc,t,v)) for t,v in vals]
        set_curve(fc,vals)
        n+=1
    return n


def scalar(ob,name,values):
    for t,v in values:
        setattr(ob,name,v)
        ob.keyframe_insert(name,frame=t)
    for fc in curves(ob):
        if fc.data_path==name:
            for k in fc.keyframe_points:k.interpolation='LINEAR'


def get_to_frame(clock,t):
    for (g,f),(gn,fn) in zip(clock,clock[1:]):
        if t<=gn:break
    return f+(fn-f)*(t-g)/(gn-g)


# Interior light and regolith density times in scenes/I/base.py, in seconds after 102:00:00.
# The original timebase was keyed over the shortened edit.
GET=((2578,258),(2581,282),(2587,335),(2591,370),(2593,388),(2602,423),
     (2606,459),(2610,473),(2616,493),(2620,510),(2626,528),(2630,542),
     (2639,556),(2644,564),(2647,571),(2656,582),(2664,599),(2671,616),
     (2675,638),(2680,652),(2685,669),(2694,702),(2702,723),(2717,755),
     (2721,777),(2725,802),(2726.73-25/24,819),(2726.23,832),(2726.73,844),
     (2727.73,868))


def approach(key):
    """First, last, GET at first rendered frame. The panel pull in I.S5
    uses its own lamp and tape keys. Cut to the quantity lamp as the
    pressure frame crosses the edge of the instrument close-up.
    """
    import attitude
    if key=='I.S3':
        return 264,[(1,229,2581-73/24)]
    if key=='I.S5':
        return 458,[(1,62,2606.),(63,136,2654.15),(137,176,2670.40-21/24)]
    if key=='I.S6':
        return 633,[(1,1014,attitude.START)]
    if key=='I.DAC':
        return 633,[(1,240,attitude.DAC)]
    if key=='I.West':
        return 633,[(1,156,2610.5)]
    raise KeyError(key)


def descent(key,scene):
    import bpy
    offset,spans=approach(key)
    samples=timeline([(a,b,lambda t,a=a,start=start:get_to_frame(GET,start+(t-a)/24.)-offset)
                      for a,b,start in spans])
    site=bpy.data.objects['BASE_SITE']
    import attitude
    if not scene.get('exterior'):
        attitude.stays(scene)
    flight=[(1,1225,attitude.START)] if key=='I.S6' else spans
    attitude.mount(scene,flight)
    camera=scene.camera
    if key=='I.S3':
        # Keep the focus change just as the two sight scales line up.
        # Centre slightly more of the sight and delay the pan until the
        # crew's 33-degree call. The 35-degree ray itself is unmodified.
        camera_samples=timeline([(1,73,lambda t:1.+(t-1)*17/73),
                                 (74,229,lambda t:18.+(t-74)*53/144)])
        sample_action(camera,camera_samples)
        sample_action(camera.data,camera_samples)
        camera.data.lens=52.
    if key=='I.S5':
        # Two ellipses. A change of focal length at each edit keeps the
        # shifted horizon from reading as an abrupt pitch command.
        for path,values in [('lens',(36.5,42.,57.)),('shift_x',(0.,-.018,.127)),
                            ('shift_y',(0.,.006,.104))]:
            keys=[(f,value) for (a,b,_),value in zip(spans,values) for f in (a-.46,b+.46)]
            scalar(camera.data,path,keys)
    if key=='I.S6':
        sheet=bpy.data.objects['LIFE_D.Sheet']
        # Also stretch the reflected cabin interior light, independent
        # of the flight pose and the sun's direction in the site's axes.
        for name in ('S6_Pane','S6_Reveal','S6_Shoulder'):
            ob=scene.objects.get(name)
            if ob:sample_action(ob.data,samples)
        sample_action(scene.node_tree,samples,lambda fc:'Mix' in fc.data_path)
        sample_action(scene.objects.get('LOOK_Sun'),samples)
        # Lift, density and incidence follow flight. Keep the particle
        # transport clock advancing at the physical launch velocity.
        sample_action(sheet.active_material.node_tree,samples,lambda f:'.Travel' not in f.data_path)
        # Put the physical clock's zero at J1. Do not allow a compressed
        # take or a different render worker to change the transport phase.
        travel=next(fc for fc in curves(sheet.active_material.node_tree) if '.Travel' in fc.data_path)
        speed=(travel.evaluate(201)-travel.evaluate(1))/200
        origin=travel.evaluate(211)
        assert abs(speed*24-58.)<.01 and abs(origin)<.002
        set_curve(travel,[(t,origin+speed*(t-1015)) for t in (-2,1017)])
        print('TRAVEL',speed*24,travel.evaluate(1015),flush=True)
    elif key in ('I.West','I.DAC'):
        bpy.data.objects['LIFE_D.Sheet'].hide_render=True
        if key=='I.DAC':
            attitude.dac(scene)
            attitude.expose(scene)
    scene.frame_end=spans[-1][1]
    for a,b,get in spans:
        scene.frame_set(a)
        start=-site.location.copy()
        scene.frame_set(b)
        stop=-site.location.copy()
        print('FLIGHT',key,a,b,'GET',round(get,4),'height',round(start.z,3),round(stop.z,3),
              'mean_v',tuple(round(v,3) for v in ((stop-start)*24./(b-a))),flush=True)
