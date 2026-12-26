"""Embed LROC relief in the Eagle descent sets. All transforms are in metres."""
from pathlib import Path

import bpy
import numpy as np
from mathutils import Vector


def smooth(lo, hi, v):
    u = np.clip((v - lo) / (hi - lo), 0., 1.)
    return u*u*(3.-2.*u)


def xyz(mesh):
    v = np.empty((len(mesh.vertices), 3), dtype=np.float32)
    mesh.vertices.foreach_get("co", v.ravel())
    return v


def sample(x, y, x_axis, y_axis, data):
    """Bilinear interpolation on a nonuniform, ascending mesh."""
    i = np.clip(np.searchsorted(x_axis, x), 1, len(x_axis)-1)
    j = np.clip(np.searchsorted(y_axis, y), 1, len(y_axis)-1)
    u = np.clip((x-x_axis[i-1]) / (x_axis[i]-x_axis[i-1]), 0., 1.)
    v = np.clip((y-y_axis[j-1]) / (y_axis[j]-y_axis[j-1]), 0., 1.)
    return ((1-v)*((1-u)*data[j-1,i-1]+u*data[j-1,i])
            + v*((1-u)*data[j,i-1]+u*data[j,i]))


def _clean_lm_dtm(east, north, height):
    """Remove the +1.38 m modern LM descent stage stereo bump near (E=3, N=-2) m
    from tranquility.npz using a smooth plane fitted to the 9.5-16.5 m annulus."""
    E, N = np.meshgrid(east, north)
    r = np.hypot(E - 3.0, N + 2.0)
    ring = (r >= 9.5) & (r <= 16.5)
    A = np.c_[np.ones(ring.sum()), E[ring] - 3.0, N[ring] + 2.0]
    coef, *_ = np.linalg.lstsq(A, height[ring].astype(float), rcond=None)
    plane = (coef[0] + coef[1]*(E - 3.0) + coef[2]*(N + 2.0)).astype(height.dtype)
    w = 1.0 - smooth(7.5, 10.5, r)
    return height * (1.0 - w) + plane * w


def lroc_relief(key):
    import highland
    site = bpy.data.objects['BASE_SITE']
    ground = bpy.data.objects['MARE_G.Tranquility']
    co = highland.retessellate(ground)
    nx = np.flatnonzero(co[:, 1] != co[0, 1])[0]
    grid = co.reshape(-1, nx, 3)
    x, y, z = grid[0,:,0].copy(), grid[:,0,1].copy(), grid[:,:,2]
    assert np.all(np.diff(x)>0) and np.all(np.diff(y)>0)
    tile = Path(__file__).parent/'data'/'tranquility.npz'
    with np.load(tile) as a:
        east, north = a['east'], a['north'][::-1]
        height = _clean_lm_dtm(east, north, a['height_mm'][::-1].astype('f')*.001)
        roughness = a['roughness'][::-1].astype('f')/127.
    # Keep the inner touchdown contact patch (< 3.2 m) verbatim and transition
    # cleanly to LM-excised LROC relief across 3.2-6.2 m (where old and LROC
    # slopes already agree to ~5 cm RMS), eliminating the legacy circular moat
    # and synthetic crater ring starting at r ~ 6 m. Ramp the small scalar DC
    # offset (~-0.06 m) smoothly across 3.2-24 m so LROC heights are exact past 24 m.
    xs, ys = x[None,:], y[:,None]
    rad = np.hypot(xs, ys)
    edge = (smooth(0., 130., np.minimum(xs-east[0],east[-1]-xs)) *
            smooth(0., 110., np.minimum(ys-north[0],north[-1]-ys)))
    weight = smooth(3.2, 6.2, rad) * edge
    mask = weight>0
    j, i = np.nonzero(mask)
    xx, yy = x[i], y[j]
    measured = sample(xx,yy,east,north,height)
    index = sample(xx,yy,east,north,roughness)
    rr = np.hypot(xx, yy)
    ann = (rr >= 3.2) & (rr <= 5.5)
    ring_offset = float(np.median(measured[ann] - z[mask][ann])) if ann.any() else 0.0
    measured_adj = measured - ring_offset * (1.0 - smooth(3.2, 24.0, rr))
    # Preserve centimetre-scale surface texture, never add the synthetic
    # 30 m bowl a second time. Slope changes are bounded at the old rim.
    blur = sum(sample(xx+dx,yy+dy,x,y,z) for dx,dy in
               ((1.6,0),(-1.6,0),(0,1.6),(0,-1.6))) * .25
    old = .105*np.tanh((z[mask]-blur)/.105)
    # Suppress false highlights where dressed texture crossed the
    # real shadowed face. Use the three-illumination estimate locally.
    mask_ng = smooth(3.2,6.2,rr)*smooth(0.,65.,
               np.minimum(np.minimum(xx+207.,828.-xx),np.minimum(yy+324.,240.-yy)))
    detail = old*(1.-.92*mask_ng)+highland.extra(xx,yy)
    shift = np.zeros_like(z)
    shift[mask] = weight[mask]*(measured_adj+detail-z[mask])
    z += shift
    ground.data.vertices.foreach_set('co',co.ravel())
    tone = ground.data.attributes.get('MARE_G.Fresh fines')
    if tone:
        values = np.empty(len(co), dtype='f')
        tone.data.foreach_get('value',values)
        t = values.reshape(z.shape)
        t[mask] += weight[mask]*(.13*index-.24*t[mask])
        tone.data.foreach_set('value',values)
    ground.data.update()
    moved = 0
    # Translate each rock by the same interpolated vertical field as the
    # ground. All local sets use the same unrotated site coordinates.
    done = set()
    for ob in [*ground.children,*site.children]:
        if ob.type!='MESH' or ob==ground or ob.data in done or ob.hide_render:
            continue
        if not ob.name.startswith(('MARE_G.', 'WEST_', 'PASS_', 'S3_', 'S5_', 'S6_')):
            continue
        # These are detached facets, shoulder slabs and seams belonging
        # to the old, enlarged sighting targets. Their parent rock cage
        # no longer has that shape. Do not leave the facets in mid-air.
        if ob.name.startswith(('WEST_Crown','WEST_Cleft','WEST_Offset shoulder',
                               'WEST_Riven','WEST_Smaller','WEST_Breakage',
                               'PASS_Little West.floor seams',
                               'MARE_G.e1','MARE_G.e2','MARE_G.e3','MARE_G.e4')):
            ob.hide_render=True
            continue
        if ob.location.length>.0001 or ob.data.shape_keys:
            raise ValueError(f'Unexpected site mesh transform {ob.name}')
        done.add(ob.data)
        corners = xyz(ob.data)
        corners[:,2] += sample(corners[:,0],corners[:,1],x,y,shift)
        if ob.name.startswith(('MARE_G.Rays and fragments','WEST_Broken',
                               'PASS_Little West.','WEST_Inner lip')):
            highland.bed(ob.data,corners,x,y,z)
        ob.data.vertices.foreach_set('co',corners.ravel())
        ob.data.update()
        moved += len(corners)
    err = np.abs(z[mask]-measured_adj)[weight[mask]>.9999]
    print('LROC',key,'land vertices',len(i),'rock vertices',moved,
          'ring_offset',round(ring_offset,4),'core rms',float(np.sqrt(np.mean(err**2))), 'max',float(err.max()),flush=True)
    assert np.isfinite(z).all() and err.max()<.76 and moved>500000
    highland.blocks(ground,x,y,z)
    _clean_legacy_imprints(ground)
    if key=='I.S3':
        from math import cos, sin, radians
        scene = bpy.context.scene
        scene.frame_set(74)
        inv = site.matrix_world.inverted()
        origin = inv @ scene.camera.matrix_world.translation
        angle = radians(35.)
        ray = inv.to_3x3() @ Vector((0,-cos(angle),-sin(angle)))
        candidates = []
        for obj in {ground,*ground.children,*site.children}:
            if obj.type=='MESH' and (obj.data in done or obj==ground):
                ok, hit, _, _ = obj.ray_cast(origin,ray)
                if ok:
                    candidates.append(((hit-origin).length,obj.name,tuple(hit)))
        print('LPD35',sorted(candidates)[:4],flush=True)


def _neutralize_sheet(img):
    """Neutralize a legacy pre-LROC macro-crater slope/albedo map to exact
    neutral 128/255 (zero slope, zero albedo offset, zero hollow rim rings).
    Sub-metre micro-gardening remains intact in 'I • Shallow spalls and old
    impacts' (2-28 cm), 'S6_Compressed fines', and moon_01/moon_macro_01."""
    w, h = img.size
    buf = np.empty((h, w, 4), dtype=np.float32)
    buf[:, :, :3] = 128. / 255.
    buf[:, :, 3] = 1.
    img.pixels.foreach_set(buf.ravel())
    img.update()


def _clean_legacy_imprints(ground):
    """Remove legacy pre-LROC random >1 m procedural crater maps and macro
    synthetic bump/blotch where 3-view LROC mesh geometry now carries real relief.
    Preserves all sub-metre micro-regolith grain ('I • Shallow spalls and old
    impacts', 'S6_Compressed fines', moon_01/moon_macro_01) with zero hollow rings."""
    mat = ground.active_material
    if not mat or not mat.node_tree or mat.get('lunar_v2_cleaned'):
        return
    cleaned = 0
    for name in (
        'MARE_G.Old ejecta',
        'MARE_G.Secondary impacts',
        'MARE_G.West of the clearing',
    ):
        img = bpy.data.images.get(name)
        if img is not None:
            _neutralize_sheet(img)
            cleaned += 1
    for node in mat.node_tree.nodes:
        if node.name == 'Bump' and node.type == 'BUMP':
            node.inputs['Strength'].default_value = .15
        elif node.label == 'Little West  |  fines' and node.inputs[0].is_linked:
            src = node.inputs[0].links[0].from_node
            if src.type == 'MATH' and src.operation == 'MULTIPLY_ADD':
                src.inputs[1].default_value = .7
                src.inputs[2].default_value = -.5053 * .7
    mat['lunar_v2_cleaned'] = True
    print('IMPRINTS neutralized', cleaned, 'legacy macro-crater sheets', flush=True)


def final_probe(scene):
    """Bend the -Y boom up inboard, as in AS11-40-5865 and 5850.

    The visible upper length and inclination are optical estimates. Preserve
    the original ferrules, tip, wrap and length. The unseen portion under
    the loose soil is unconstrained.
    """
    from math import pi, cos, sin
    scene.frame_set(10)
    pivot=scene.objects['LM_Core.Left Probe pivot']
    joint=scene.objects['LM_Core.Left pad joint']
    assert pivot.parent==joint
    # Original rest pose is nearly horizontal along joint +Y. Transform
    # all sewn-on fairings along with the tube. Add longitudinal stations
    # to long edges to avoid chords through the bend.
    inv=joint.matrix_world.inverted()
    import bmesh
    a=Vector((0.,.335,.014-.100))
    def fold(d,x,z):
        # A buried return followed by the kink just inside the shoe.
        # Transport the local cross section along each circular arc.
        a1,r1,l2=.495,.050,.222
        # The folded run is buried. Measured in the dressed ground,
        # the hinge centreline is only about 11 mm below the soil.
        # Turn down by eight degrees before returning under the pad.
        dip=.142
        lag,drop=.245*(1.-cos(dip)),.245*sin(dip)
        if d<.245:
            return a+Vector((x,d*cos(dip)+z*sin(dip),-d*sin(dip)+z*cos(dip)))
        start=a1+pi*r1
        if d<start:
            q=max(0.,(d-a1)/r1)
            return a+Vector((r1+(x-r1)*cos(q),
                             min(d,a1)-lag+(r1-x)*sin(q),z-drop))
        r2,angle=.072,pi/2+.358
        q=min(angle,max(0.,(d-start-l2)/r2))
        tail=max(0.,d-start-l2-r2*angle)
        return a+Vector((2*r1-x,a1-lag-min(l2,d-start)-(r2-z)*sin(q)-tail*cos(q),
                         r2-drop-(r2-z)*cos(q)+tail*sin(q)))
    count=0
    for ob in pivot.children_recursive:
        if ob.type!='MESH':continue
        m=inv@ob.matrix_world
        back=m.inverted()
        if ob.data.users>1:
            ob.data=ob.data.copy()
        if ob.data.shape_keys:raise ValueError(ob.name)
        bm=bmesh.new()
        bm.from_mesh(ob.data)
        long=[e for e in bm.edges if e.calc_length()>.193]
        if long:
            bmesh.ops.subdivide_edges(bm,edges=long,cuts=87,use_grid_fill=True)
        for v in bm.verts:
            p=m@v.co
            v.co=back@fold(p.y-a.y,p.x,p.z-a.z)
        bm.normal_update()
        bm.to_mesh(ob.data)
        bm.free()
        ob.data.update()
        count+=1
    assert count>=6
    print('PROBE',count,'tip',tuple(joint.matrix_world@fold(1.7,0.,0.)),flush=True)


def dust(scene):
    """The close shot keeps a thinner layer than the down-sun window."""
    from fields import Field
    sheet=scene.objects['FLOW_Core.Sheet']
    sheet.visible_camera=True
    g=Field(sheet.active_material)
    socket=g.n['FLOW_Core.MixShader'].inputs[0]
    xyz=g.node('TexCoord').outputs['Object']
    split=g.node('SeparateXYZ')
    g.set(split.inputs[0],xyz)
    # Leave the foreground contact line legible through the moving
    # stream. Retain the original ballistic wake and grazing shadows.
    facing=g.remap(split.outputs['Y'],.9,6.45,.412,.064,'Grazing foreground')
    g.gain(socket,facing)


def touchdown(key,scene):
    if key in ('J.S1','J.S3','J.S6','J.Probe','J.Bell'):
        horizon(scene)
    if key=='J.S3':
        dust(scene)
    if key in ('J.S6','J.Probe','J.Bell'):
        final_probe(scene)
        if key!='J.S6':inspection(key,scene)
        else:scene.frame_end=312


def horizon(scene):
    """Bridge the close landing patches to filtered stereo relief."""
    ground=scene.objects['SITE_Core.Tranquility']
    co=xyz(ground.data)
    # The grit pass replaces parts of the interior grid with irregular
    # triangulations. Its outer boundary still carries the original axes.
    X,Y,z=co.T
    x=np.sort(X[Y==Y.min()])
    y=np.sort(Y[X==X.min()])
    assert np.all(np.diff(x)>0) and np.all(np.diff(y)>0)
    with np.load(Path(__file__).parent/'data'/'horizon.npz') as a:
        e,n=a['east'],a['north'][::-1]
        distant=a['height_cm'][::-1].astype('f')*.01
    with np.load(Path(__file__).parent/'data'/'tranquility.npz') as a:
        u,v=a['east'],a['north'][::-1]
        near=a['height_mm'][::-1].astype('f')*.001
    R=np.hypot(X,Y)
    blend=(smooth(34.,54.,R)*smooth(0.,210.,np.minimum(X-e[0],e[-1]-X))*
           smooth(0.,210.,np.minimum(Y-n[0],n[-1]-Y)))
    selected=blend>0
    xx,yy=X[selected],Y[selected]
    i,j=np.searchsorted(x,xx),np.searchsorted(y,yy)
    assert np.array_equal(x[i],xx) and np.array_equal(y[j],yy)
    dem=sample(xx,yy,e,n,distant)
    mix=smooth(460.,565.,R[selected])
    fine=sample(xx,yy,u,v,near)
    target=(1.-mix)*fine+mix*dem
    shift=np.zeros((len(y),len(x)),'f')
    shift[j,i]=blend[selected]*(target-z[selected])
    z[selected]+=shift[j,i]
    ground.data.vertices.foreach_set('co',co.ravel())
    ground.data.update()
    count=0
    for ob in ground.children:
        if ob.type!='MESH' or ob.hide_render or ob.data.shape_keys:continue
        if not ob.name.startswith('SITE_Core.'):continue
        if max(ob.dimensions)<.07 or ob.location.length>.001:continue
        pos=xyz(ob.data)
        if np.max(np.hypot(pos[:,0],pos[:,1]))<33.:continue
        pos[:,2]+=sample(pos[:,0],pos[:,1],x,y,shift)
        ob.data.vertices.foreach_set('co',pos.ravel())
        ob.data.update()
        count+=len(pos)
    assert not np.any(shift[np.hypot(x[None,:],y[:,None])<34.]) and count>500000
    print('WESTERN HORIZON',len(j),'terrain and',count,'rock vertices',flush=True)


def inspection(key,scene):
    """Virtual inspection angles on a common ground, before EVA."""
    camera=scene.camera
    d=camera.data
    camera.animation_data_clear()
    d.animation_data_clear()
    d.type='PERSP'
    camera.rotation_mode='QUATERNION'
    d.shift_x=d.shift_y=0.
    d.clip_start=.012
    d.dof.use_dof=True
    d.dof.aperture_fstop=9.
    d.dof.aperture_blades=8
    d.dof.focus_object=None
    probe=key=='J.Probe'
    d.lens=82. if probe else 63.
    scene.frame_end=160 if probe else 173
    tip=scene.objects['LM_Core.Left pad joint'].matrix_world.translation.copy()
    print('INSPECT',key,tuple(tip),flush=True)
    for f in range(-1,scene.frame_end+3):
        u=(f-1)/(scene.frame_end-1)
        if probe:
            p=Vector((-2.72+.122*u,-5.48+.101*u,1.28-.062*u))
            target=Vector((.95,-3.83+.073*u,.318-.011*u))
            focus=tip.lerp(Vector((.94,-3.41,.49)),float(smooth(.14,.82,u)))
        else:
            p=Vector((-.24+.39*u,-3.60+.23*u,.98-.094*u))
            target=Vector((.065+.30*u,-.72-.75*u,.33-.21*u))
            focus=Vector((.15,-.72,.435)).lerp(Vector((.5,-1.83,.03)),float(smooth(.26,.75,u)))
        camera.location=p
        orientation=(target-p).to_track_quat('-Z','Y')
        camera.rotation_quaternion=orientation
        camera.keyframe_insert('location',frame=f)
        camera.keyframe_insert('rotation_quaternion',frame=f)
        d.dof.focus_distance=(focus-p).dot((target-p).normalized())
        d.dof.keyframe_insert('focus_distance',frame=f)
    scene.frame_set(1)
