"""Optical response of the five F-1s in the mobile launcher well.

Turbine exhaust is already alight before appreciable main thrust. Keep
the packed gas, igniter particles and circumferential fuel-feed textures.
Drive the five free jets with individual measured pressure histories
and the wedge return with their combined, delayed forcing. All spectral
weights and the radiance response are interpretations for the camera.
"""
import math
import bpy
import numpy as np
from buildup import time,level,combined,smooth,START,GLOW
from fields import Field
from retime import curves,set_curve

CAP=((-9.,2.29),(-2.831,2.29),(-2.706,2.),(-2.55,1.55),(-2.331,1.30),(-2.229,1.245),
     (-1.87,1.45),(-1.295,2.1),(-.87,2.3),(0.,2.3))


def track(g,socket,pairs):
    path=socket.path_from_id('default_value')
    fc=next((c for c in curves(g.tree) if c.data_path==path),None)
    if fc is None:
        for f,v in pairs:
            socket.default_value=v
            socket.keyframe_insert('default_value',frame=f)
        fc=next(c for c in curves(g.tree) if c.data_path==path)
    set_curve(fc,pairs)


def output(p):
    # Luminance of a thick hot column saturates before full thrust.
    return (1.-math.exp(-2.64*max(0.,p)))/(1.-math.exp(-2.64))


def scalar(curve,frames,fn):
    keys=[(f,fn(t,curve.evaluate(f))) for f,t in frames]
    set_curve(curve,keys)


def lamp(scene,name,frames,gain):
    ob=scene.objects.get(name)
    if not ob:return
    for curve in curves(ob.data):
        if curve.data_path=='energy':
            scalar(curve,frames,lambda t,v:gain(t)*v)


def _turb_noise(g, coord, scale=1., detail=3.5, roughness=.62, distortion=0.4):
    n=g.node('TexNoise','Advected combustion turbulence')
    n.noise_dimensions='3D'
    g.set(n.inputs['Vector'],coord)
    n.inputs['Scale'].default_value=scale
    n.inputs['Detail'].default_value=detail
    n.inputs['Roughness'].default_value=roughness
    n.inputs['Distortion'].default_value=distortion
    return n.outputs['Fac']


def open_bells(scene,frames):
    # Inbound reflections warm the tube walls before the gas reaches
    # the rim. Keep the sparks discrete while the chamber is still dark,
    # then ramp flickering 2,100 K combustion light progressively UP as all
    # five fuel-rich RP-1 jets reach full flow through the launcher well.
    for i in range(1,6):
        def weak(t, idx=i):
            age=t-START[idx]
            return .038+.072*smooth(age,.04,.73)+.345*smooth(age,.72,1.68)
        ob_ch=scene.objects.get('S2_Chamber '+str(i))
        if ob_ch is not None:
            ob_ch.data.color=(1.,.43,.092) if i!=5 else (1.,.52,.135)
            for curve in curves(ob_ch.data):
                if curve.data_path=='energy':
                    def ch_eval(t, v, idx=i):
                        age=t-START[idx]
                        base_g=.042+.085*smooth(age,.04,.70)+.52*smooth(age,.68,1.55)
                        # Sustain & ramp nozzle-exit inner bell glow through f=88 so all 5 bells catch firelight
                        plume_glow=(125.+145.*smooth(t,-4.35,-3.60))*smooth(t,GLOW[idx]-.05,GLOW[idx]+.35)
                        flicker=1.+.075*math.sin(t*73.1+idx*1.9)+.045*math.sin(t*141.7+idx*3.1)
                        return max(v*base_g, plume_glow)*flicker
                    scalar(curve,frames,ch_eval)
        lamp(scene,'SPARK_LAMP_Extension.'+str(i),frames,lambda t, idx=i:.168+.78*weak(t, idx))
        ob=scene.objects['BELLS_Carbon'+('.%03d'%(i-1) if i>1 else '')]
        for curve in curves(ob):
            if curve.data_path=='["S2_flux"]':
                scalar(curve,frames,lambda t,v, idx=i:v*weak(t, idx))

    # Per-nozzle 2,200 K exterior firelights below each F-1 lip: ramp progressively
    # UP from staggered ignition through f=88 so all 5 stainless bells, manifolds,
    # heatshield & exhaust-well walls blaze brighter as thrust builds (never dimming
    # at f85-88 when indirect volume bounce is disabled for speed!).
    f1_xy=((3.27,3.27),(-3.27,3.27),(-3.27,-3.27),(3.27,-3.27),(0.,0.))
    for i,(ex,ey) in enumerate(f1_xy,1):
        lname=f'S2_PlumeBounce.{i}'
        if lname not in scene.objects:
            ld=bpy.data.lights.new(lname,'POINT')
            ld.color=(1.,.48,.115)
            ld.shadow_soft_size=1.55
            ld.use_custom_distance=True
            ld.cutoff_distance=24.
            ld.cycles.max_bounces=1
            lo=bpy.data.objects.new(lname,ld)
            scene.collection.objects.link(lo)
            lo.location=(ex,ey,-2.25)
            for f,t in frames:
                on=smooth(t,GLOW[i]-.04,GLOW[i]+.42)
                grow=1.+.95*smooth(t,-4.25,-3.55)
                flk=1.+.075*math.sin(t*68.3+i*2.1)+.045*math.sin(t*131.7+i*1.3)
                ld.energy=920.*on*grow*flk
                ld.keyframe_insert('energy',frame=f)

    # Warm incandescent firelight on the pit lip & exhaust well walls (monotonically
    # increasing through f=88!), and gate BASE_LAMP_Ridge cleanly OFF until plumes
    # approach the deflector (~f76) so f67/f73 have zero bottom-center reddish haze!
    lips=scene.objects.get('BASE_LAMP_Lips')
    if lips is not None:
        lips.data.color=(1.,.45,.105)
    ridge=scene.objects.get('BASE_LAMP_Ridge')
    if ridge is not None:
        ridge.data.color=(1.,.56,.165)
    lamp(scene,'BASE_LAMP_Lips',frames,lambda t:(.14+.52*smooth(t,-4.55,-3.55))*(
        1.+.07*math.sin(t*64.7)+.04*math.sin(t*127.3+1.2)))
    lamp(scene,'BASE_LAMP_Ridge',frames,lambda t:(.095*smooth(t,-4.28,-3.55))*(
        1.+.07*math.sin(t*53.1+.7)))

    def_mat=bpy.data.materials.get('CHANNEL_S2.deflector')
    if def_mat is not None and def_mat.use_nodes:
        pv=next((n for n in def_mat.node_tree.nodes if n.type=='PRINCIPLED_VOLUME'),None)
        if pv is not None:
            pv.inputs['Color'].default_value=(.62,.58,.55,1.)
            pv.inputs['Anisotropy'].default_value=.48

    # Camera-only volume raymarching at 0.105 m (1.09 voxel, 2.2x sharper than old 0.232 m)
    # with volume_max_steps=160 resolves crisp sub-voxel flame ribbons & soot clefts
    # while keeping H20 4K render times well within budget!
    scene.cycles.volume_max_steps=min(scene.cycles.volume_max_steps,160)
    for ob in scene.objects:
        if ob.type=='VOLUME' and ob.name.startswith('JETS_S2.'):
            ob.data.render.step_size=.105
            ob.visible_diffuse=False
            ob.visible_glossy=False
            ob.visible_shadow=False

    mat=bpy.data.materials['JETS_EMIT_Turbine.close']
    mat.cycles.volume_step_rate=1.0
    g=Field(mat)

    # Neutralize cross-engine spatial Y bias (0.94..1.04) so left-side engines stay
    # equally luminous as right-side engines (zero sudden dark-to-lit pop on f80->f85).
    for n in g.n:
        if n.type=='MAP_RANGE' and n.label=='Across the well • SE to NE':
            n.inputs[3].default_value=.94
            n.inputs[4].default_value=1.04

    dens=next(n for n in g.n if n.type=='ATTRIBUTE' and n.attribute_name=='density').outputs['Fac']
    fl=next(n for n in g.n if n.type=='ATTRIBUTE' and n.attribute_name=='flame').outputs['Fac']
    t_feed=g.n['Feed time'].outputs[0]
    x,y,z=g.n['Separate XYZ'].outputs

    # Multi-scale ANISOTROPIC 3D downward-advected rocket-jet turbulence (z decreases downward).
    # Z is stretched (~0.34x macro, ~0.56x meso) relative to XY so combustion lobes and dark
    # RP-1 soot curtains stream vertically downward like a supersonic F-1 jet instead of
    # breaking into isotropic "burning-leaf" confetti speckles at f85-88!
    z_macro=g.mul(g.mad(t_feed,18.,z),.34)
    macro=_turb_noise(g,g.vec(g.mul(x,.58),g.mul(y,.58),z_macro),scale=1.,detail=3.0,roughness=.50,distortion=.48)

    warp=g.mad(macro,.95,-.475)
    z_meso=g.mul(g.mad(t_feed,28.,z),.58)
    meso=_turb_noise(g,g.vec(g.mad(x,1.18,warp),g.mad(y,1.18,g.mul(warp,-.85)),g.add(z_meso,g.mul(warp,.55))),
                     scale=1.,detail=3.0,roughness=.48,distortion=.38)

    z_fine=g.mul(g.mad(t_feed,40.,z),1.15)
    fine=_turb_noise(g,g.vec(g.mul(x,2.6),g.mul(y,2.6),z_fine),scale=1.,detail=2.0,roughness=.45,distortion=.18)

    billow=g.add(g.mad(macro,.56,g.mul(meso,.36)),g.mul(fine,.08))

    # Coherent macro-led ridged soot curtains (72% macro + 28% meso): carves bold, sweeping
    # jet-black RP-1 turbopump exhaust folds instead of uniform fine speckle!
    # Attenuated inside the blazing hot inner core so individual nozzles stay vividly lit.
    ridge_a=g.math('SUBTRACT',1.,g.math('ABSOLUTE',g.mad(macro,2.,-1.)))
    ridge_b=g.math('SUBTRACT',1.,g.math('ABSOLUTE',g.mad(meso,2.,-1.)))
    ridge=g.add(g.mul(ridge_a,.72),g.mul(ridge_b,.28))
    core_hot=g.mul(g.remap(dens,.028,.125,0.,1.),g.remap(fl,.42,.88,0.,1.))
    soot_raw=g.remap(ridge,.76,.95,0.,1.,'Ridged RP-1 soot curtains')
    soot_cleft=g.mul(soot_raw,g.math('SUBTRACT',1.,g.mul(core_hot,.45)))

    # Relative turbulent edge erosion: kills fuzzy Mantaflow numerical mist halo while
    # preserving early staggered engine plumes (density 0.015..0.04 at f67!)
    cut=g.add(g.mul(g.math('SUBTRACT',1.,billow),.009),g.mul(dens,g.mul(g.math('SUBTRACT',1.,billow),.34)))
    eroded=g.math('SUBTRACT',dens,cut)
    crisp=g.remap(eroded,.004,.032,0.,1.,'Crisp turbulent boundary')

    # Decoupled warm-tinted charcoal RP-1 soot absorption:
    # Open blazing cores drop to ~0.22x absorption so incandescent white-gold light bursts
    # vividly out of all 5 jets; warm mahogany-charcoal tint (0.055, 0.022, 0.006) makes
    # thin soot over hot cores glow molten amber-gold instead of grey mottling while thick
    # soot curtains remain pitch-black!
    near_lip=g.remap(z,-1.8,-.12,0.,1.,'Nozzle skirt shear sheath')
    ab=g.n['Volume Absorption']
    ab.inputs['Color'].default_value=(.055,.022,.006,1.)
    cleft_ab=g.mad(soot_cleft,1.35,g.remap(billow,.25,.75,1.25,.22))
    ab_gain=g.mul(crisp,g.mad(near_lip,.42,cleft_ab))
    g.gain(ab.inputs[1],g.mul(ab_gain,1.10))

    # High-dynamic-range F-1 combustion emission:
    # Soft-knee cap (112.0) + warm white-gold ramp top preserves rich molten gold-orange
    # gradients around blinding incandescent white-gold cores (zero clipped neutral white!).
    em=g.n['Emission']
    fissure_raw=g.add(g.mad(macro,.48,g.mul(meso,.44)),g.mul(fine,.08))
    fissure=g.remap(fissure_raw,.28,.74,0.,1.,'Flame lobe gate')
    fissure_sharp=g.math('POWER',fissure,1.55)
    open_flame=g.math('SUBTRACT',1.,g.mul(soot_cleft,.92))
    power=g.envelope('Fuel-rich film light',[(f,.48+.36*smooth(t,-4.65,-3.65)) for f,t in frames])
    raw_em=g.mul(g.src(em.inputs[1]),g.mul(crisp,g.mul(open_flame,g.mul(
        g.mad(fissure_sharp,3.10,g.mad(core_hot,3.60,.08)),power))))
    cap=112.
    capped_em=g.math('DIVIDE',g.mul(raw_em,cap),g.add(raw_em,cap))
    g.set(em.inputs[1],capped_em)

    # Physical 1,350 K -> 3,050 K RP-1/LOX incandescent white-gold spectrum:
    # Deep crimson-orange along soot borders -> fiery gold-orange tongues -> luminous
    # incandescent white-gold (1.0, 0.91, 0.58) inside hot F-1 combustion cores!
    temp=g.add(
        g.mad(fl,.50,g.mad(fissure,.36,-.08)),
        g.add(g.mad(core_hot,.48,g.mad(fine,.08,-.04)),g.mul(soot_cleft,-.34))
    )
    ramp=g.node('ValToRGB','RP-1 1350K-3050K spectrum')
    cr=ramp.color_ramp
    cr.interpolation='B_SPLINE'
    cr.elements[0].position=0.06
    cr.elements[0].color=(.42,.012,.0002,1.)
    cr.elements[1].position=0.96
    cr.elements[1].color=(1.,.91,.58,1.)
    e1=cr.elements.new(0.28); e1.color=(.95,.075,.001,1.)
    e2=cr.elements.new(0.56); e2.color=(1.,.27,.010,1.)
    e3=cr.elements.new(0.80); e3.color=(1.,.68,.15,1.)
    g.set(ramp.inputs['Fac'],temp)
    g.set(em.inputs[0],ramp.outputs['Color'])

    # The hot gas sees a cold water sheet below the pad, whose optical
    # return is small before the five central streams reach the deflector.
    for m in bpy.data.materials:
        if m.name.startswith('CHANNEL_EMIT') and m.use_nodes:
            cg=Field(m)
            for n in list(cg.n):
                if n.type=='EMISSION':cg.gain(n.inputs[1],.10)
                if n.type=='PRINCIPLED_VOLUME':cg.gain(n.inputs['Emission Strength'],.12)


def blend(g,weight,u,v):
    return g.mad(weight,g.math('SUBTRACT',v,u),u)


def inject(g,frames):
    # In the unrotated launch datum the four bells are at (+,+),
    # (-,+), (-,-) and (+,-). The fifth has its own central cell.
    # Blend the forcing across mixing layers, keeping the premixed
    # sheet separate from the pressure column.
    x,y,z=g.n['Separate XYZ'].outputs
    u=g.remap(x,-.73,.73,0.,1.)
    v=g.remap(y,-.73,.73,0.,1.)
    r=g.add(g.math('ABSOLUTE',x),g.math('ABSOLUTE',y))
    center=g.remap(r,2.52,4.07,1.,0.)
    def jet(i):
        return g.envelope('F-1 No. '+str(i),[(f,output(level(i,t-.006))) for f,t in frames])
    p=blend(g,v,blend(g,u,jet(3),jet(4)),blend(g,u,jet(2),jet(1)))
    state=blend(g,center,p,jet(5))
    # The fuel-rich sheet glows before appreciable core power. Full
    # thrust no longer switches on all five flows from one ramp.
    m=g.n.get('Main flow')
    if m:
        target=list(m.outputs[0].links)
        for link in target:
            s=link.to_socket
            if s.node.type=='MIX_RGB':g.set(s,g.mad(state,.923,.069))
            else:g.set(s,g.mad(state,.913,.083))
        early=g.envelope('Unloaded turbine',
                         [(f,.233+.712*smooth(t,-3.79,-2.986)) for f,t in frames])
        # S3's original print boosted the first exposures by ~50x.
        g.gain(g.n['Emission'].inputs[1],g.mad(early,.791,.047))
    else:
        vol=next(n for n in g.n if n.type=='PRINCIPLED_VOLUME')
        g.gain(vol.inputs['Emission Strength'],g.mad(state,.661,.339))


def core(key,scene,frames):
    for i in range(6):
        label=('Lip'+str(i)) if i else 'Pad'
        mat=bpy.data.materials['JETS_EMIT_'+label]
        c=next(c for c in curves(mat.node_tree) if '"Thrust"' in c.data_path)
        scale=(.25 if i else .094) if key=='LB.S3' else 1.
        def light(t,v):
            p=level(i,t-.002) if i else combined(t-.015)
            return scale*output(p)
        scalar(c,frames,light)
    g=Field(bpy.data.materials['JETS_EMIT_Turbine.jet'])
    inject(g,frames)
    # Delayed irradiance on the deflector, apron, two trench openings.
    for k,delay,base in [('Ridge',.042,.18),('South',.211,.164),('North',.36,.137),
                          ('Lips',.018,.274)]:
        lamp(scene,'BASE_LAMP_'+k,frames,lambda t:base+(1.-base)*output(combined(t-delay)))
    for m in bpy.data.materials:
        if m.name.startswith('CHANNEL_EMIT') and m.use_nodes:
            g=Field(m)
            w=g.envelope('Delayed ridge heating',
                         [(f,.26+.74*output(combined(t-.068))) for f,t in frames])
            for n in list(g.n):
                if n.type=='EMISSION':g.gain(n.inputs[1],w)
                if n.type=='PRINCIPLED_VOLUME':g.gain(n.inputs['Emission Strength'],w)
    if key=='LB.S4':
        # The north trench is longer. Preserve the independent arrival
        # clocks of both simulated VDB fronts, vary their returned light.
        for name,delay in [('SOUTH_EMIT_Mouth.south',.294),('NORTH_EMIT_Bank.north',.446)]:
            g=Field(bpy.data.materials[name])
            node=g.n['Principled Volume']
            keyframes=[(f,.739+.261*output(combined(t-delay))) for f,t in frames]
            g.gain(node.inputs['Emission Strength'],g.envelope('Trench irradiance',keyframes))
        # Neutralize salmon-pink shift on the north bank exhaust.
        ng=Field(bpy.data.materials['NORTH_EMIT_Bank.north'])
        ng.n['Mix (Legacy)'].inputs[2].default_value=(.862,.790,.690,1.)
        ng.n['Mix (Legacy).001'].inputs[1].default_value=(1.,.36,.10,1.)
        ng.n['Mix (Legacy).001'].inputs[2].default_value=(1.,.58,.24,1.)
        ng.n['Map Range.001'].inputs[3].default_value=1.9


def rollover(key,scene,frames):
    # Fine raymarch step size on BURST volumes so billowing cauliflower lobes stay crisp.
    step=.14 if key=='LB.S3' else .24
    for ob in scene.objects:
        if ob.type=='VOLUME' and ob.name.startswith('BURST_'):
            ob.data.render.step_size=step

    g=Field(bpy.data.materials['BURST_EMIT_Start.start'])
    # Rounded, multi-octave billowing turbulence driven by advected parcel A/B grids
    # (zero static swimming noise, zero fur-like spikes, seamless across LB.S3 -> LB.S4).
    for name in ('Noise Texture','Noise Texture.001'):
        g.n[name].inputs['Scale'].default_value=1.65
        g.n[name].inputs['Detail'].default_value=2.0
        g.n[name].inputs['Roughness'].default_value=.54
    for name,v in {'Map Range.001':(.04,.45,.35,3.2),'Map Range.007':(-.19,.165,1.28,.86)}.items():
        for s,q in zip(g.n[name].inputs[1:5],v):s.default_value=q
    g.n['Math.020'].inputs[1].default_value=-1.35
    track(g,g.n['Map Range.004'].inputs[4],[(f,float(np.interp(t,*zip(*CAP)))) for f,t in frames])

    x,y,z=g.n['Separate XYZ'].outputs
    north=g.remap(y,-5.,8.,.68,1.08)
    flame=g.n['Emission']
    # Compensate for the -1.15 EV exposure shift between LB.S3 (+0.93) and LB.S4 (-0.22)
    # on BOTH flame embers AND ambient smoke so glowing right-hand RP-1 embers carry
    # seamlessly across the S3 f105 -> S4 f01 cut before cooling out naturally!
    exp_match=1.95 if key=='LB.S4' else 1.0
    cool_cut=lambda t:1.-.22*smooth(t,-2.42,-2.22) if key=='LB.S3' else 1.
    gain=g.envelope('Ignition exposure',[(f,(.54+.38*smooth(t,-3.306,-2.85))*exp_match*cool_cut(t))
                                        for f,t in frames])
    g.gain(flame.inputs[1],g.mul(north,gain))
    g.tint(flame.inputs[0],(1.,.898,.65))

    upper_soot=g.remap(z,4.8,11.5,1.0,(.62 if key=='LB.S4' else .40),'Dark RP-1 upper soot canopy')
    g.gain(g.n['Emission.001'].inputs[1],g.mul(upper_soot,.82*exp_match))
    g.gain(g.n['Volume Absorption'].inputs[1],g.remap(y,-9.,8.,1.22,.96))

    rho=g.n['Attribute'].outputs['Fac']
    keep=g.remap(rho,.03,.42,1.25,1.05)

    # Warm fiery amber underglow tightly confined to the LOW underside right above the
    # blazing LUT deck opening (z = 0.5..6.8 m, ZERO above 6.8 m!), so the upper RP-1 soot
    # billows remain authentic dark charcoal/slate while the underside catches real pad fire.
    rise_glow=g.envelope('Pad underglow',[(f,smooth(t,-2.72,-1.65)) for f,t in frames])
    height_fall=g.remap(z,1.2,6.8,1.0,0.0,'Amber deck underside falloff')
    thin_rim=g.remap(rho,.012,.22,1.0,.28,'Thin smoke rim scatter')
    amber_strength=g.mul(g.mul(g.mul(rho,height_fall),g.mul(thin_rim,rise_glow)),
                         (2.35 if key=='LB.S4' else 1.15))
    sky_height=g.remap(z,7.5,17.0,0.,1.,'Cool slate sky fill altitude')
    sky_strength=g.mul(g.mul(rho,g.mul(thin_rim,sky_height)),
                       (.28 if key=='LB.S4' else .08))

    amber_em=g.node('Emission','Amber deck underglow')
    amber_em.inputs[0].default_value=(1.,.36,.075,1.)
    g.set(amber_em.inputs[1],amber_strength)

    sky_em=g.node('Emission','Sky ambient smoke fill')
    sky_em.inputs[0].default_value=(.30,.36,.44,1.)
    g.set(sky_em.inputs[1],sky_strength)

    back_add=g.node('AddShader','Backlight sum')
    g.set(back_add.inputs[0],amber_em.outputs[0])
    g.set(back_add.inputs[1],sky_em.outputs[0])

    # Wire into existing emission branch ahead of final Add Shader
    em_branch=g.n['Add Shader.001']
    final_add=g.n['Add Shader']
    wrap_add=g.node('AddShader','Rollover + deck underglow')
    g.set(wrap_add.inputs[0],em_branch.outputs[0])
    g.set(wrap_add.inputs[1],back_add.outputs[0])
    g.set(final_add.inputs[0],wrap_add.outputs[0])

    if key=='LB.S4':
        # Break free of the 44 m VDB grid boundary cage in LB.S4: smoothly expand the
        # BURST_S3_start.VDB parent outward (+42% XY -> Wy ~45 m @ f12 -> ~52 m @ f38 ->
        # ~55 m @ f52), lift buoyantly upward (+5-8 m anchored at deck z=2.8 m), and drift
        # gently downwind (-4.2 m along -Y), starting at exact 1:1 identity at f=1!
        burst_root=scene.objects.get('BURST_S3_start.VDB')
        if burst_root is not None:
            for f,_ in frames:
                u=max(0.,(f-1.)/64.)
                s_xy=1.+.42*u
                s_z=1.+.34*u
                lift=4.6*(u**1.15)
                burst_root.scale=(s_xy,s_xy,s_z)
                burst_root.location=(1.2*(u**1.1),-4.2*(u**1.1),2.8*(1.-s_z)+lift)
                burst_root.keyframe_insert('scale',frame=f)
                burst_root.keyframe_insert('location',frame=f)

        # Carry right-hand glowing RP-1 embers seamlessly across the S3 f105 -> S4 f01 cut
        # and cool them progressively through f24..f45.
        track(g,g.n['S3_Radiant power'].inputs[1],
              [(1,1.35),(8,.82),(18,.34),(32,.10),(50,.02),(70,0.)])

        # Smooth, progressive dilution + 3D turbulent patchy breakup across f16..f68
        # (never holding a frozen 98% outline to f52 and vanishing abruptly in 16 frames!).
        tail=g.envelope('End of burst',
                        [(-6,1.),(14,1.),(24,.88),(38,.66),(52,.38),(58,.22),(63,.10),(67,.03),(71,0.)])
        break_t=g.envelope('Turbulent dissipation',
                           [(-6,0.),(24,0.),(40,.28),(54,.62),(64,.88),(72,1.)])
        adv_z=g.envelope('Buoyant noise rise',[(f,-.09*max(0,f-1)) for f,_ in frames])
        wisp_n=_turb_noise(g,g.vec(g.mul(x,.14),g.mul(y,.14),g.add(g.mul(z,.14),adv_z)),
                           scale=1.,detail=3.5,roughness=.58,distortion=.55)
        wisp_keep=g.remap(g.math('SUBTRACT',wisp_n,g.mul(break_t,.74)),.06,.52,0.,1.,'Wispy cloud breakup')
        thin_mult=g.mul(tail,g.add(g.mul(wisp_keep,.78),.22))
        keep=g.mul(keep,thin_mult)
        g.gain(flame.inputs[1],tail)
        g.gain(amber_em.inputs[1],thin_mult)
        g.gain(sky_em.inputs[1],thin_mult)
        last=bpy.data.objects.get('BURST_S3_start.VDB_0209')
        if last is not None:
            for prop in ('hide_render','hide_viewport'):
                fc=next((c for c in curves(last) if c.data_path==prop),None)
                if fc is not None:
                    set_curve(fc,[(64.,1.),(64.5,0.),(76.,1.)])
                    for p in fc.keyframe_points:p.interpolation='CONSTANT'
                    fc.update()
    for name in ('Volume Absorption','Emission.001'):
        g.gain(g.n[name].inputs[1],keep)
    for name in ('S3_North roll','S3_SE return','S3_SW return'):
        lamp(scene,name,frames,lambda t:.52+.408*smooth(t,-3.31,-2.77))


def apply(key,scene):
    frames=[(f,time(key,f)) for f in range(-6,scene.frame_end+11)]
    if key=='LB.S2':
        open_bells(scene,frames)
    else:
        core(key,scene,frames)
        if 'BURST_EMIT_Start.start' in bpy.data.materials:
            rollover(key,scene,frames)
    print('START TRANSIENT',key,frames[6],frames[-11],flush=True)
