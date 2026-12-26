"""Columbia's forward rendezvous sight line using the actual 3-D aperture."""
import math
from math import cos, sin, radians as rad
import bpy
from mathutils import Vector as V, Matrix, Quaternion as Q
from cabin import X,Y,Z,read_vectors,write_vectors


def view(ray,up):
    z=-ray.normalized()
    x=up.cross(z).normalized()
    y=z.cross(x)
    return Matrix((x,y,z)).transposed().to_quaternion()


def apply(scene):
    camera=scene.camera
    pane=scene.objects['CONE_Aperture.011']
    for ob in pane.children:
        # Exterior coated pane in the original functions as a mirror.
        if 'Rendezvous glass' in ob.name:ob.hide_render=True
    vehicle=scene.objects['BASE_Eagle']
    cm=scene.objects['BASE_Columbia']
    camera.animation_data_clear()
    camera.data.animation_data_clear()
    camera.constraints.clear()
    camera.rotation_mode='QUATERNION'
    scene.view_settings.exposure+=.39
    d=camera.data
    d.lens=27.5
    d.sensor_width=36.
    d.shift_x=d.shift_y=0.
    d.clip_start=.012
    d.dof.use_dof=True
    d.dof.focus_object=None
    d.dof.focus_distance=17.9
    d.dof.aperture_fstop=1.6
    # Disable OIDN on F.Window: neural denoising carves blocky ~8 px stair-steps
    # along the extreme out-of-focus foreground window bokeh boundary against black
    # space even at 128 spp. Direct hard sunlight converges cleanly without OIDN.
    scene.cycles.use_denoising=False
    scene.cycles.adaptive_threshold=.005
    scene.frame_set(1)
    offset=cm.matrix_world.inverted()@pane.matrix_world
    p_lock=read_vectors(vehicle,'location')
    q_lock=read_vectors(vehicle,'rotation_quaternion')
    p_csm=read_vectors(cm,'location')
    q_csm=read_vectors(cm,'rotation_quaternion')
    # AFJ 100:18:01 ... :07. Carry the same sight line back 67 s at
    # the inspection drift rate assumed in F/base.py. The inspection
    # attitude and the offsets inside Columbia are reconstructed.
    scene.frame_end=144
    scene['GET_at_1']=100*3600+18*60+1
    cos18,sin18=cos(rad(18.)),sin(rad(18.))
    loc,att,cm_loc,cm_att,cam_loc,cam_att=[],[],[],[],[],[]
    mid_state=None
    for f in range(-3,149):
        t=(f-1)/143.
        source=1.+87.*t
        M=Matrix.LocRotScale(V(p_csm(source)),Q(q_csm(source)).normalized(),None)
        cm_loc.append((f,M.translation))
        cm_att.append((f,M.to_quaternion()))
        w=M@offset
        # Slowly inspect the deployed legs, allowing for the measured
        # direction of the view and the physical rim. No digital dolly.
        p,q=V(p_lock(source)),Q(q_lock(source)).normalized()
        center=p+q@(3.*Z)
        center+=V((cos18,0.,-sin18))*.017*(67.-(f-source)/24.)
        ray=(center-w.translation).normalized()
        normal=w.to_quaternion()@(-Y)
        edge=w.to_quaternion()@X
        c=M.to_quaternion()
        if f==45:
            print('WINDOW',round(normal.dot(ray),3),'incidence',tuple(c.inverted()@ray),
                  'opening',tuple(w.to_quaternion().inverted()@ray),flush=True)
        # Eagle is holding for inspection. Keep its azimuth in the
        # outside shot and turn only the sightline from the CM.
        axis=q@Z
        q=Q(q_lock(45)).normalized()@Q(Z,rad(67.))
        if att and att[-1][1].dot(q)<0:q.negate()
        loc.append((f,center-q@(3.*Z)))
        att.append((f,q))
        # CSM body attitude fixes the roll of the frame. Resolve the hull
        # edge at one side of the pressure glass by a small lateral offset.
        up=c@Y
        roll=rad(179.+1.1*t)
        eye=w.translation-.106*ray+(.004-.006*t)*edge-.029*(w.to_quaternion()@Z)
        target=center+axis*(.29-.48*t)+edge*(.38-.61*t)
        q_cam=view(target-eye,up)@Q(Z,roll)
        eye+=q_cam@V((.012+.012*t,.008+.009*t,0.))
        if cam_att and cam_att[-1][1].dot(q_cam)<0:q_cam.negate()
        cam_loc.append((f,eye))
        cam_att.append((f,q_cam))
        if f==81:
            mid_state=(center.copy(),q.copy(),eye.copy(),q_cam.copy())
    # Rotate both spacecraft + camera rigidly about Eagle's centre so that
    # BASE_Eagle local -Z (underside) faces 48 deg from the mission-time Sun,
    # cross-lit from upper-right (AS11-44-6574). Choose the free roll psi
    # about to_sun to maximize the minimum angle of all 9 camera FOV rays to
    # lunar nadir (> 73 deg > Moon's 69.6 deg disc), guaranteeing pure black
    # space behind Eagle on every frame with Columbia off Eagle's Sun ray.
    import mare,sunlight,formation_nav as nav
    epoch=361.+(81-1)/24.
    to_sun=V(mare.rotation(epoch)@sunlight.sun(mare.GET0+epoch)).normalized()
    nadir=V(nav.down(epoch)).normalized()
    pivot,q81,eye81,qcam81=mid_state
    u_under=(q81@V((0.,0.,-1.))).normalized()
    v_front=(eye81-pivot).normalized()
    v_f=(v_front-u_under*v_front.dot(u_under)).normalized()
    cam_r=(qcam81@X).normalized()
    cam_u=(qcam81@Y).normalized()
    cam_fwd=(qcam81@V((0.,0.,-1.))).normalized()
    v_r=(cam_r-u_under*cam_r.dot(u_under)-v_f*cam_r.dot(v_f)).normalized()
    th,phi=rad(48.),rad(125.)
    aim_sun=(cos(th)*u_under+sin(th)*(cos(phi)*v_f+sin(phi)*v_r)).normalized()
    r0=aim_sun.rotation_difference(to_sun)
    hx,hy=18./27.5,10.125/27.5
    fov_rays=[(cam_fwd+sx*hx*cam_r+sy*hy*cam_u).normalized()
              for sx in (-1.,0.,1.) for sy in (-1.,0.,1.)]
    best_psi,best_min_ang=0.,-1.
    for deg_i in range(0,360,2):
        q_try=Q(to_sun,rad(deg_i))@r0
        min_ang=min(math.degrees(math.acos(max(-1.,min(1.,(q_try@rr).dot(nadir)))))
                    for rr in fov_rays)
        if min_ang>best_min_ang:
            best_min_ang,best_psi=min_ang,rad(deg_i)
    rig_q=Q(to_sun,best_psi)@r0
    sun_csm=math.degrees(math.acos(max(-1.,min(1.,aim_sun.dot(v_front)))))
    print('WINDOW_RIG sun_angle_under_deg',round(math.degrees(math.acos(max(-1.,min(1.,(rig_q@u_under).dot(to_sun))))),2),
          'min_fov_nadir_deg',round(best_min_ang,1),
          'sun_csm_deg',round(sun_csm,1),flush=True)
    def xform(pos_rows,rot_rows):
        out_p,out_q=[],[]
        for (f,p),(_,r) in zip(pos_rows,rot_rows):
            nq=(rig_q@r).normalized()
            if out_q and out_q[-1][1].dot(nq)<0:nq.negate()
            out_p.append((f,pivot+rig_q@(p-pivot)))
            out_q.append((f,nq))
        return out_p,out_q
    loc,att=xform(loc,att)
    cm_loc,cm_att=xform(cm_loc,cm_att)
    cam_loc,cam_att=xform(cam_loc,cam_att)
    write_vectors(vehicle,'location',loc)
    write_vectors(vehicle,'rotation_quaternion',att)
    write_vectors(cm,'location',cm_loc)
    write_vectors(cm,'rotation_quaternion',cm_att)
    # Camera animation_data was cleared above, so insert keyframes directly.
    for (f,p),(_,q_c) in zip(cam_loc,cam_att):
        camera.location=p
        camera.rotation_quaternion=q_c
        camera.keyframe_insert('location',frame=f)
        camera.keyframe_insert('rotation_quaternion',frame=f)
    # Restyle LM-5 underside base heat-shield blanket (KEEL_Nickel blanket /
    # boot gathers / pressed laps) from dark mirror nickel (Metallic=0.95) to
    # bright satin aluminized thermal-blanket white-silver matching AS11-44-6574
    # so the sunlit base plate blazes bright white around the dark charcoal bell.
    from fields import Field
    base_mats=('KEEL_Nickel blanket','KEEL_F.Boot gathers','KEEL_F.Pressed laps',
               'KEEL_F.Single lap','KEEL_F.Double lap','KEEL_F.Cuffed edge','KEEL_F.Nickel binding')
    for mname in base_mats:
        m=bpy.data.materials.get(mname)
        if m is None or not m.use_nodes:continue
        g=Field(m)
        bs=next((n for n in g.n if n.type=='BSDF_PRINCIPLED'),None)
        if bs is None:continue
        bs.inputs['Metallic'].default_value=.24
        r_in=bs.inputs['Roughness']
        g.set(r_in,g.math('MAXIMUM',g.src(r_in),.42))
        c_in=bs.inputs['Base Color']
        if c_in.is_linked:
            mix=m.node_tree.nodes.new('ShaderNodeMix')
            mix.data_type='RGBA'
            mix.inputs['Factor'].default_value=.72
            mix.inputs['B'].default_value=(.90,.89,.87,1.)
            m.node_tree.links.new(c_in.links[0].from_socket,mix.inputs['A'])
            m.node_tree.links.new(mix.outputs['Result'],c_in)
        else:
            c_in.default_value=(.90,.89,.87,1.)
    # Smooth the defocused foreground window frame (eliminates serrated bokeh edge)
    # and tint ONLY the RTV silicone seal warm dusty rose-pink while keeping the
    # outer metal frame cool light grey-white (matching AS11-44-6574 soft bokeh).
    for ob in pane.children:
        if ob.type=='MESH' and not ob.hide_render:
            if any(k in ob.name for k in ('Glazing seat','Rendezvous frame','Pressed foil')):
                mod=ob.modifiers.new('SmoothEdge','SUBSURF')
                mod.levels=2
                mod.render_levels=2
                if ob.data.users>1:ob.data=ob.data.copy()
                for i,m in enumerate(ob.data.materials):
                    if m and any(k in m.name for k in ('Fluorosilicone','Heat sleeve','Rolled land')):
                        mc=m.copy()
                        ob.data.materials[i]=mc
                        if mc.use_nodes:
                            bs=next((n for n in mc.node_tree.nodes if n.type=='BSDF_PRINCIPLED'),None)
                            if bs:
                                is_seal='Fluorosilicone' in m.name
                                tint=(.74,.24,.22,1.) if is_seal else (.58,.60,.62,1.)
                                col=bs.inputs['Base Color']
                                if col.is_linked:
                                    mix=mc.node_tree.nodes.new('ShaderNodeMix')
                                    mix.data_type='RGBA'
                                    mix.inputs['Factor'].default_value=.85 if is_seal else .65
                                    mix.inputs['B'].default_value=tint
                                    mc.node_tree.links.new(col.links[0].from_socket,mix.inputs['A'])
                                    mc.node_tree.links.new(mix.outputs['Result'],col)
                                else:
                                    col.default_value=tint
                                bs.inputs['Roughness'].default_value=.52
                                bs.inputs['Metallic'].default_value=.06 if is_seal else .25
    scene.frame_set(1)
