"""Three virtual exterior angles using the exact same GET and site transforms.

No outside camera could have photographed Eagle over West. These shots
explain the scale changes and the pilot's choices across the time skips.
"""
from mathutils import Vector as V, Quaternion
import retime
import lunar
import hardware

RANGES={'I.West':(1,156),'I.Track':(168,357),'I.Cross':(550,732)}


def motion(key,f,site,axes):
    a,b=RANGES[key]
    u=(f-a)/(b-a)
    # The inertial flight path in east, north, up. The lander remains
    # stationary at the origin in the actual Blender scene.
    p=-V([fc.evaluate(f) for fc in site])
    q=Quaternion([fc.evaluate(f) for fc in axes]).normalized()
    if key=='I.West':
        # Look past the ship at the near lip. West lies south of the flight
        # line. A slight westward lead preserves downrange movement.
        eye=p+V((18.-11.*u,31.-7.*u,32.+7.*u))
        target=p+V((-4.5+3.*u,-7.,-4.))
        lens=31.5
    elif key=='I.Track':
        # Shadow cast west. Track from the sunlit side of the aft section.
        eye=p+V((32.+4.*u,-20.+9.*u,31.+1.*u))
        target=p+V((-23.+3.*u,1.1,-2.+1.1*u))
        lens=32.+2.5*u
    else:
        # A second, nearly stationary viewpoint on the last approach.
        # Keep the horizon fixed. The apparent elevation falls naturally.
        eye=V((25.2,32.7,16.2))
        target=p+V((-.8,-.6,2.1))
        lens=50.
    return q@(eye-p),q@(target-eye).to_track_quat('-Z','Y'),lens,(target-eye).length


def apply(key,scene):
    profile='I.West' if key=='I.West' else 'I.S6'
    retime.descent(profile,scene)
    lunar.lroc_relief(profile)
    if profile=='I.S6':
        import approach
        approach.stream(scene)
    assert scene.get("exterior")=="F.S3"
    hardware.apply("F.S3",scene,hover=True)
    cam=scene.camera
    lens=cam.data
    for o in (cam,lens):
        o.animation_data_clear()
    lens.dof.focus_object=None
    lens.dof.use_dof=True
    lens.dof.aperture_fstop=9.
    lens.shift_x=lens.shift_y=0.
    lens.clip_start=.06
    lens.clip_end=135000.
    cam.rotation_mode='QUATERNION'
    # The exterior angles have no glass between the camera and the Sun.
    for n in scene.node_tree.nodes:
        if n.label.startswith('Cabin reflection'):
            for dest in list(n.outputs[0].links):
                scene.node_tree.links.new(n.inputs[1].links[0].from_socket,dest.to_socket)
    site=retime.curves(scene.objects['BASE_SITE'])
    axes=retime.curves(scene.objects['BASE_ATTITUDE'])
    assert [c.array_index for c in site]==[0,1,2] and [c.array_index for c in axes]==[0,1,2,3]
    a,b=RANGES[key]
    previous=None
    for f in range(a-2,b+3):
        loc,rot,mm,focal=motion(key,f,site,axes)
        if previous and previous.dot(rot)<0:rot.negate()
        previous=rot
        cam.location=loc
        cam.rotation_quaternion=rot
        lens.lens=mm
        lens.dof.focus_distance=focal
        cam.keyframe_insert('location',frame=f)
        cam.keyframe_insert('rotation_quaternion',frame=f)
        lens.keyframe_insert('lens',frame=f)
        lens.dof.keyframe_insert('focus_distance',frame=f)
    for fc in (*retime.curves(cam),*retime.curves(lens)):
        for pt in fc.keyframe_points:pt.interpolation='LINEAR'
    scene.frame_set(a)
    print('FLYBY',key,tuple(-scene.objects['BASE_SITE'].location),tuple(cam.location),flush=True)
