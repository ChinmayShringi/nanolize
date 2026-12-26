"""Saturn V revisions for Apollo 11, respecting local nozzle and gas frames."""
from math import radians
import bpy
from mathutils import Vector
from fields import Field
from retime import curves, set_curve
import tower
import cant
import pressure


def track(g,socket,pairs):
    path=socket.path_from_id('default_value')
    fc=next((c for c in curves(g.tree) if c.data_path==path),None)
    if fc is None:
        for f,v in pairs:
            socket.default_value=v
            socket.keyframe_insert('default_value',frame=f)
        fc=next(c for c in curves(g.tree) if c.data_path==path)
    set_curve(fc,pairs)


def gain(mat,w,tint=None):
    field=Field(mat)
    for e in [n for n in field.n if n.type=='EMISSION']:
        field.gain(e.inputs[1],w)
        if tint is not None:
            field.tint(e.inputs[0],tint)


def ice(scene):
    # A flake just a few centimetres thick backlit by a luminous column.
    # Couple direct transmission to the back face and keep the existing
    # tumbling silhouettes, microfacet bumps and specular response.
    n=0
    for m in scene.objects['LIFE_Undertow0'].data.materials:
        if not m.use_nodes:
            continue
        f=Field(m)
        main=f.n.get('Principled BSDF')
        if main is None:continue
        main.inputs['IOR'].default_value=1.31
        main.inputs['Transmission Weight'].default_value=.35 if 'break' in m.name else .12
        tr=f.node('BsdfTranslucent','Subsurface ice return')
        tr.inputs[0].default_value=(.72,.85,.93,1.)
        if main.inputs['Normal'].is_linked:f.set(tr.inputs['Normal'],f.src(main.inputs['Normal']))
        blend=f.node('MixShader')
        blend.inputs[0].default_value=.32
        dest=f.n['Material Output'].inputs['Surface']
        f.set(blend.inputs[1],f.src(dest))
        f.set(blend.inputs[2],tr.outputs[0])
        through=f.node('BsdfTransparent','Thin fracture')
        through.inputs[0].default_value=(.67,.85,.90,1.)
        film=f.node('MixShader')
        film.inputs[0].default_value=.18 if 'break' in m.name else .096
        f.set(film.inputs[1],blend.outputs[0])
        f.set(film.inputs[2],through.outputs[0])
        f.set(dest,film.outputs[0])
        n+=1
    print('TRANSLUCENT ICE',n,flush=True)
    assert n>=4


def column(key,scene):
    # Resolve luminous strands and entrainment in the existing near-field
    # object. Combustion and deflected flow remain in their VDB domains.
    m=bpy.data.materials['FIRE_EMIT_Pad']
    g=Field(m)
    if key=='LC.Lift':
        # LC/shot_s4 built a moving mixing layer for a short take. Extend
        # the -94 m/s texture convection to the final shutter (f218).
        for mat in (m,bpy.data.materials['FIRE_EMIT_Mantle.column']):
            value=Field(mat).by_label('S4 downstream').outputs[0]
            for f in range(-9,229,4):
                value.default_value=-94.*(f-1)/24.
                value.keyframe_insert('default_value',frame=f)
    neck=g.n['Thrust'].inputs[0]
    x,y,z=g.n['Separate XYZ.001'].outputs
    axial=g.mul(z,-1.)
    time=g.n['Shear time'].outputs[0]
    r=g.n['Vector Math'].outputs['Value']
    def wave(s,stretch,drift):
        v=g.vec(g.mul(x,s),g.mul(y,s),g.mad(axial,stretch,g.mul(time,drift)))
        return g.noise(v)
    coarse=wave(.245,.072,.467)
    fine=wave(.913,.188,1.015)
    rolls=g.mad(coarse,.75,g.mul(.25,fine))
    # ALSJ S69-40640 and S69-39526. Keep about 1.3–1.5 vehicle
    # diameters of incandescent gas through the first few diameters.
    # A growing mixing layer makes its outline intermittently wider.
    # Approximate optical falloff only. These photographs clip the core.
    opening=g.remap(axial,14.,121.,0.,1.,'Far jet')
    mixed=g.remap(axial,7.,57.,0.,1.,'Shear layer growth')
    if key=='LC.S5':
        # Smoke at the tangent is visible against blue sky. Previously
        # this crossed a fixed cylinder, even when the incandescent
        # shear surface inside it had moved. Advect the projected
        # optical depth at the same speed as the outer gas (120 m/s).
        phase=g.n['Math.027']
        phase.inputs[1].default_value=.25
        g.gain(phase.inputs[2],30./18.56)
        swell=g.add(g.mul(mixed,.45),g.mul(opening,1.03))
        # A few coherent vortices along the outside of each of the
        # merging streams. Their thickness grows with downstream range.
        vortices=wave(.161,.094,.6078)
        waviness=g.mad(vortices,5.34,-2.67)
        crest=g.remap(axial,5.,43.,.045,.93)
        spread=g.mul(crest,g.mad(coarse,2.97,g.add(waviness,-1.485)))
        skirt=g.add(swell,spread)
        g.set(g.n['Math.021'].inputs[1],g.add(g.n['Map Range'].outputs[0],skirt))
        g.set(g.n['Math.009'].inputs[1],g.add(g.n['Math.004'].outputs[0],
                                            g.mad(spread,.74,g.add(swell,.175))))
        g.set(g.n['Map Range.001'].inputs[1],g.mad(mixed,-.51,-.47))
        g.set(g.n['Map Range.001'].inputs[2],g.mad(mixed,.62,.32))
        g.set(g.n['Map Range.005'].inputs[2],g.add(skirt,5.96))
        g.set(g.n['Map Range.006'].inputs[1],g.add(skirt,4.6))
        g.set(g.n['Map Range.006'].inputs[2],g.add(skirt,6.3))
        g.n['Mix (Legacy).001'].inputs[2].default_value=(.93,.86,.74,1.)
    # LC.Lift uses the separate shot_s4.FIRE mantle above the water.
    gain0=g.remap(rolls,.347,.681,.24,.66,'Coherent hot gas')
    edge=g.remap(r,2.4,7.6,1.,.62)
    decay=g.remap(axial,16.,118.,1.,.84,'Entrainment')
    g.gain(neck,g.mul(gain0,g.mul(edge,decay)))
    emission=next(n for n in g.n if n.type=='EMISSION')
    tint=g.rgb((1.,.66,.34,1.),(1.,.986,.949,1.),g.remap(rolls,.35,.62,0.,1.))
    g.set(emission.inputs[0],g.rgb(g.src(emission.inputs[0]),tint,.85,'MULTIPLY'))
    m.cycles.volume_step_rate=.24 if key=='LC.Lift' else .40
    for i,w in enumerate((.92,.94,.92,.94,.96),1):
        gain(bpy.data.materials['FIRE_EMIT_Lip'+str(i)],w,(1.,.934,.80))
    for m in bpy.data.materials:
        if m.name.startswith('FIRE_EMIT_Mantle'):
            # The long-path photographs KSC-69PC-442 and S69-40640
            # show the optical boundary above the saturated plume as
            # copper. Retain the soot opacity, recover its warm return.
            a=Field(m)
            coord=a.node('TexCoord')
            coord.object=scene.objects['SV.Stack']
            pos=a.node('SeparateXYZ')
            a.set(pos.inputs[0],coord.outputs['Object'])
            w=a.remap(pos.outputs['Z'],-4.7,-2.93,.70,.566)
            gain(m,w,(1.,.774,.427))
    if key=='LC.S5':
        # Move the paired domain and root together. The follow camera
        # stays at its surveyed mount while the framing trails the rocket.
        for name in ['SV.Stack','FIRE_S5_Column.VDB','FIRE_LAMP_Lips','FIRE_LAMP_Column']:
            ob=scene.objects[name]
            for f in range(-4,112):
                t=10.8+(f-36)/(69/2.8)
                ob.delta_location.y=tower.shift(t)
                ob.keyframe_insert('delta_location',index=1,frame=f)
        # Apply a mild pan with the drift. The moving gap to the steel
        # remains measurable in the frame.
        cam=scene.camera
        for f in range(-4,112):
            t=10.8+(f-36)/(69/2.8)
            cam.delta_rotation_euler.z=.70*tower.shift(t)/2760.
            cam.keyframe_insert('delta_rotation_euler',index=2,frame=f)
    else:
        cam=scene.camera
        data=cam.data
        # 36 mm gate, 1 km standoff. Hold the steelwork as the scale cue.
        for f in range(-5,224):
            t=.30+(f-1)/24
            u=max(0.,min(1.,(t-1.9)/7.55))
            a=u*u*(3.-2.*u)
            data.lens=89.-15.*a
            data.shift_x=-.001+.047*a
            data.shift_y=.044+.012*a
            data.keyframe_insert('lens',frame=f)
            data.keyframe_insert('shift_x',frame=f)
            data.keyframe_insert('shift_y',frame=f)


def condensation(scene):
    # Continuous opaque Mach condensation collar matching KSC-69PC-397HR.
    g=Field(bpy.data.materials['COLLAR_Mist.mach'])
    def put(label,*v):
        for s,q in zip(g.by_label(label).inputs[1:5],v):s.default_value=q
    track(g,g.n['Liquid fraction'].outputs[0],[(21.4,.88),(26.9,.98),(32.2,1.16),(35,1.26),(36,1.30),
          (39,1.20),(42,1.02),(45,.92),(48.5,1.03),(51,1.74),(53,1.47),(58.1,0.)])
    ring=g.by_label('Uneven drying around the shoulder').color_ramp
    ring.interpolation='LINEAR'
    for e in ring.elements:e.color[0]=max(.62,e.color[0])
    g.by_label('Moisture in shear layers').inputs['Scale'].default_value=1.25
    put('Cold filaments',.348,.652,-.30,.30)
    put('Cloud folds',.37,.89,.38,1.9)
    put('Breaking wave',9.6,13.2,1.,.05)
    put('Outer mixing layer',11.4,14.2,1.,.04)
    put('Entrained dry air',9.,27.,1.,.22)
    put('Wake in cool air',1.2,24.,1.15,.62)
    put('Droplet growth',.18,1.65,.12,.34)
    for name,(a,b) in {'Math.026':(-.45,.30),'Math.028':(.030,.42),'Math.031':(.060,.42)}.items():
        g.n[name].inputs[1].default_value,g.n[name].inputs[2].default_value=a,b
    p=g.node('SeparateXYZ')
    g.set(p.inputs[0],g.n['Texture Coordinate'].outputs['Object'])
    x,y,z=p.outputs
    run=g.n['Travel along slipstream (m)'].outputs[0]
    lumps=g.noise(g.vec(g.mul(x,.22),g.mul(y,.22),g.mul(g.add(z,run),.22)),2.)
    g.gain(g.n['Principled Volume'].inputs['Density'],g.mul(1.35,g.remap(lumps,.30,.70,.78,1.25)))
    scene.cycles.volume_bounces=12


def high_altitude(key,scene):
    """Broaden the mixing layer without overwriting thrust or its travel.

    Thin emitting gas, with line-of-sight integration in Cycles. The
    density supplement uses the original inverse-radius and far-field
    attenuation, not a screen-space flare. Colour is perceptual, not an
    inversion of the filmed exhaust spectrum.
    """
    ld=key=='LD.S5'
    first=key=='LE.S1'
    m=bpy.data.materials['FAN_EMIT_S5.Wake_vol' if ld else 'FAN_EMIT_Wake']
    g=Field(m)
    src=g.n['Thrust'].inputs[0]
    e=next(n for n in g.n if n.type=='EMISSION')
    x,y,z=g.n['Separate XYZ'].outputs
    d=g.mul(z,-1.)
    travel=g.n['Value'].outputs[0]
    if ld or first:
        if ld:
            r=g.n['Math.008'].outputs[0]
            width=g.n['Math.007'].outputs[0]
            # Includes geometric expansion and truncation of the envelope.
            base=g.n['Math.020'].outputs[0]
        else:
            r=g.by_label('r / expanding radius').outputs[0]
            width=g.n['Math.002'].outputs[0]
            base=g.n['Math.094'].outputs[0]
        s=g.math('DIVIDE',3.76,width)
        v=g.mad(travel,-.0098,g.mul(d,.0098))
        eddies=g.noise(g.vec(g.mul(x,s),g.mul(y,s),v))
        column=g.remap(r,.008,.68,1.,0.,'Mixing layer')
        jitter=g.remap(eddies,.198,.799,.067,.584,'Optical thickness')
        lead=g.remap(d,1.,46.,.07,1.)
        if first:
            # A delayed pressure reduction leaves the near field first.
            age=g.envelope('Centre cutoff (seconds)',[(-20,(-20-72)/24),(120,(120-72)/24)])
            lapse=g.mad(d,-1/2150.,age)
            lead=g.mul(lead,g.remap(lapse,.010,.295,1.,.22,'Loss of centre feed'))
        add=g.mul(base,g.mul(g.mul(jitter,2.25 if ld else 1.22),g.mul(column,lead)))
        g.set(src,g.mad(g.src(src),.86 if ld else .96,add))
        if first:
            free=g.by_label('Free edge')
            k=g.math('DIVIDE',11.,width)
            small=g.noise(g.vec(g.mul(x,k),g.mul(y,k),g.mad(travel,-.0186,g.mul(d,.045))),2.)
            bite=g.mul(g.remap(g.mad(eddies,.72,g.mul(small,.28)),.30,.70,-.02,.20),g.remap(d,12.,90.,0.,1.))
            g.set(free.inputs[0],g.add(g.src(free.inputs[0]),bite))
            free.inputs[1].default_value,free.inputs[2].default_value=.80,.985
            m.cycles.volume_step_rate=.13
    # The airborne colour photograph is a qualitative constraint on the
    # pigment and width. Preserve a cooler, thinner outer contact surface.
    if ld:
        near=(1.20,.67,.192,1.)
        far=(1.132,.356,.048,1.)
        weight=.947
    elif first:
        near=(1.45,.81,.22,1.)
        far=(2.35,.74,.075,1.)
        weight=1.
    else:
        near=(1.08,.832,.66,1.)
        far=(.916,.593,.347,1.)
        weight=.459
    tint=g.rgb(near,far,g.remap(d,11.,268.,0.,1.))
    g.set(e.inputs[0],g.rgb(g.src(e.inputs[0]),tint,weight,'MULTIPLY'))
    if ld or first:
        for mat in bpy.data.materials:
            if mat.name.startswith(('FAN_EMIT_S5.Source','CORE_EMIT_Source')):
                gain(mat,.933,(1.,.889,.615))
    if key=='LE.S2':
        gain(bpy.data.materials['BURST_EMIT_Bloom'],.54,(1.,.933,.819))


def hydrogen(key,scene):
    # SP-4029: S-II start command at +163.04, ignition at +164.0.
    # Keep retro and ullage motors separate. Full original brightness by
    # the +166.2 mainstage cue. S2 and S3 share one uninterrupted clock.
    pin=36 if key=='LE.S2' else -51
    f0=pin+24*(164.-162.30)
    def factor(f):
        # Start of ignition is distinct from the first appreciable
        # atmospheric plume. Shape the rise to the 10 and 90% points
        # of the early Saturn flights. These are optical weights only.
        t=(f-pin)/24.+162.3
        if t<164.25:return 0.
        if t<164.84:return .10*((t-164.25)/.59)**1.6
        u=max(0.,min(1.,(t-164.84)/1.36))
        return .1+.9*u*u*(3.-2.*u)
    knots=[(f0,0.)]+[(f,factor(f)) for f in range(int(f0)+1,int(f0+2.2*24)+3)]
    used=0
    for m in bpy.data.materials:
        if not m.use_nodes or not m.name.startswith('HYDRO_EMIT_'):continue
        field=Field(m)
        e=next(n for n in field.n if n.type=='EMISSION')
        field.gain(e.inputs[1],field.envelope('Post-ignition luminosity',knots))
        used+=1
    for l in bpy.data.lights:
        if not l.name.startswith('HYDRO_LAMP_') or not l.animation_data:continue
        for fc in l.animation_data.action.fcurves:
            if fc.data_path!='energy':continue
            pairs=[(frame,fc.evaluate(frame)*factor(frame)) for frame in range(-4,94)]
            fc.keyframe_points.clear()
            for f,v in pairs:
                k=fc.keyframe_points.insert(f,v,options={'FAST'})
                k.interpolation='LINEAR'
            fc.update()
    assert used>=6,used


def apply(key,scene):
    import saturn,holddown,mast
    mast.apply(scene,key)
    saturn.engines(key,scene)
    cant.apply(key,scene)
    holddown.apply(key,scene)
    saturn.first_stage(key,scene)
    saturn.second_stage(key,scene)
    saturn.third_stage(key,scene)
    if key in ('LB.S2','LB.S3','LB.S4'):
        import ignition
        ignition.apply(key,scene)
    if key=='LB.S5':ice(scene)
    elif key in ('LC.Lift','LC.S5'):column(key,scene)
    elif key=='LD.S3':condensation(scene)
    elif key in ('LD.S5','LE.S1','LE.S2'):high_altitude(key,scene)
    if key in ('LD.S5','LE.S1','LE.S2'):pressure.separated(key,scene)
    if key=='LE.S2':pressure.collision(scene)
    if key.startswith('LC.'):
        import vapor
        vapor.apply(key,scene)
    if key in ('LB.S4','LC.Lift','LC.S2'):
        import smoke_detail
        smoke_detail.apply(key,scene)
    if key.startswith('LE.'):
        import j2
        j2.install(key,scene)
        import staging
        if key=='LE.S1':staging.recirculation(scene)
        elif key in ('LE.S2','LE.S3'):
            hydrogen(key,scene)
            staging.burn(key,scene)
