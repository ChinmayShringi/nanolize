"""Near-wall condensation, pad steam and the mixing boundary in LC.

The moist-air film is a participating medium local to the rising tank.
The three large free plumes remain the simulated gas grids. No opening
of a LOX valve, extra propellant jet or artificial light source is added.
"""
from math import cos, sin, tau

import bpy
import numpy as np
from fields import Field
from retime import curves, set_curve
from tower import shift

STEP={'LC.S2':.115,'LC.S3':.071,'LC.S5':.086,'LC.Lift':.049}
MOUTH=((-4,.90),(1,.90),(16,.80),(31,.66),(46,.52),(61,.41),(66,.39))


def track(g,socket,pairs):
    path=socket.path_from_id('default_value')
    fc=next((c for c in curves(g.tree) if c.data_path==path),None)
    if fc is None:
        for f,v in pairs:
            socket.default_value=v
            socket.keyframe_insert('default_value',frame=f)
        fc=next(c for c in curves(g.tree) if c.data_path==path)
    set_curve(fc,pairs)


def timeline(key):
    start,rate,n={
        'LC.S1':(1.7,48.,61),'LC.S2':(3.,30.,62),'LC.S3':(5.0625,35.,62),
        'LC.Lift':(.30,24.,218),'LC.S5':(10.80-35*2.8/69,69/2.8,105)
    }[key]
    return [(f,start+(f-1)/rate) for f in range(-4,n+6)]


def shell(scene):
    # Hollow annulus. Local z = 0 at nozzle exits, in metres. Most rays
    # terminate at vehicle hardware. Traversal never crosses the tank.
    n=96
    rim=((1.2,4.96),(1.2,6.4),(5.,7.),(14.,7.2),(24.,7.2),(30.,6.7),(36.,6.2),(39.6,5.7),(39.6,4.96))
    vertices=[]
    faces=[]
    for z,r in rim:
        for k in range(n):
            a=tau*k/n
            vertices.append((r*cos(a),r*sin(a),z))
    m=len(rim)
    for j in range(m):
        a,b=j*n,((j+1)%m)*n
        for i in range(n):
            end=(i+1)%n
            faces.append((a+i,a+end,b+end,b+i))
    mesh=bpy.data.meshes.new('Cold tank boundary')
    mesh.from_pydata(vertices,[],faces)
    mesh.update()
    o=bpy.data.objects.new('S-IC · entrained fog',mesh)
    scene.collection.objects.link(o)
    o.parent=scene.objects['SV.Stack']
    return o


def slip(scene,key,frames):
    # AS-506 KSC-69PC-419, -442 and S69-40640. The mist softens
    # the edges of the oxygen tank. It sweeps across the warm tank,
    # then opens up between the fins. Unknown local humidity and winds.
    if key=='LC.S1':return
    medium=bpy.data.materials.new('Moist air over cold wall')
    medium.use_nodes=True
    g=Field(medium)
    g.n.clear()
    mat=g.node('OutputMaterial')
    phase=g.node('VolumeScatter')
    phase.inputs['Anisotropy'].default_value=.29
    phase.inputs['Color'].default_value=(.96,.984,1.,1.)
    g.set(mat.inputs['Volume'],phase.outputs[0])
    medium.cycles.volume_step_rate=STEP[key]
    o=shell(scene)
    o.data.materials.append(medium)
    # A partial slip speed relative to the accelerating stack. Carry the
    # field continuously between cameras, including the real-time repeat.
    travel=g.envelope('Down the tank',[(f,4.43*t+.792*max(t-.3,0.)**2) for f,t in frames])
    t=g.envelope('Ground clock',frames)
    co=g.node('SeparateXYZ')
    g.set(co.inputs[0],g.node('TexCoord').outputs['Object'])
    x,y,z=co.outputs
    radius=g.math('SQRT',g.mad(x,x,g.mul(y,y)))
    # Multi-scale billowing condensation with zero-floor patchy breakup
    # and radially ragged edges so the shell never reads as a smooth tube.
    def octave(k,kz,carry,detail):
        return g.noise(g.vec(g.mul(x,k),g.mul(y,k),g.mad(travel,kz*carry,g.mul(z,kz))),detail)
    lobes=octave(.31,.20,1.,1.6)
    broad=octave(.90,.55,.50,2.4)
    narrow=octave(3.2,1.6,.18,2.4)
    w=(.38,.33,.19) if key=='LC.S3' else (.42,.36,.22)
    eddy=g.mad(lobes,w[0],g.mad(broad,w[1],g.mul(narrow,w[2])))
    if key=='LC.S3':
        eddy=g.mad(octave(7.4,3.9,.15,1.5),.10,eddy)
    erode=.07 if key=='LC.S3' else .125
    cover=g.remap(g.math('SUBTRACT',eddy,g.remap(z,4.,24.,erode,0.)),.44,.60,0.,1.,'Broken curtain')
    depth=g.mul(g.remap(z,17.,39.2,.86,.10),g.remap(z,1.5,15.,.45,1.))
    amp=g.mul(g.remap(z,17.,39.2,3.,.45),g.remap(z,1.5,15.,.70,1.))
    edge=g.add(g.mad(amp,g.mad(lobes,.6,g.mad(broad,.4,-.5)),depth),5.03)
    wall=g.remap(g.math('SUBTRACT',edge,radius),0.,.90 if key=='LC.S5' else .46,0.,1.,'Ragged edge')
    top=g.remap(g.mad(broad,1.2,z),38.8,40.,1.,0.)
    fade=g.mul(g.mul(top,g.remap(z,2.2,7.,0.,1.)),g.remap(t,9.3,14.7,1.,.19))
    g.set(phase.inputs['Color'],g.rgb((.80,.90,1.,1.),(.965,.985,1.,1.),g.remap(z,5.,24.,0.,1.)))
    gain_d=2.5 if key=='LC.S5' else 6.2
    g.set(phase.inputs['Density'],g.mul(g.mul(wall,cover),g.mul(fade,gain_d)))


def move(key,scene,frames):
    # The long, real-time take already has yaw displacement baked in.
    # S5's telephoto pan and matching motion are applied in ascent.column.
    if key in ('LC.S2','LC.S3'):
        for k in ['SV.Stack','FIRE_LAMP_Lips','FIRE_LAMP_Column','FIRE_S3_Column.VDB']:
            ob=scene.objects.get(k)
            if ob is None:continue
            for f,t in frames:
                ob.delta_location.y=shift(t)
                ob.keyframe_insert('delta_location',index=1,frame=f)
    # Reduce the extreme tail of the size distribution. Retain some
    # intact sheets, along with thin fragments rotating in silhouette.
    chips=scene.objects.get('LIFE_Rime.Shower')
    if chips:
        for o in chips.children:
            if not o.name.startswith(('LIFE_Peel','LIFE_Rime.Chip')):continue
            o.delta_scale=(.71,)*3 if 'Peel' in o.name else (.84,)*3


def shear(key):
    # In the old asset a visible ripple moved downstream more slowly
    # than the stack ascended. This is a pattern speed of the *outer*
    # intermittency layer, not an estimate of the supersonic jet speed.
    for m in bpy.data.materials:
        if not m.use_nodes or not m.name.startswith(('FIRE_EMIT_Pad','FIRE_EMIT_Mantle')):
            continue
        g=Field(m)
        for n in list(g.n):
            if n.type!='MATH' or n.operation!='MULTIPLY_ADD':continue
            axis,freq,offset=n.inputs
            if not (axis.is_linked and offset.is_linked):continue
            if not g.src(offset).node.name.startswith('Shear time'):continue
            if abs(freq.default_value-.823)>.001:continue
            freq.default_value=.25
            g.gain(offset,30./18.56)
            if m.name=='FIRE_EMIT_Pad':
                amp=g.n['Math.020'].inputs[1]
                g.set(amp,g.remap(g.src(axis),8.,59.,.32,.88,'Shear amplitude'))
    if key=='LC.S1':
        g=Field(bpy.data.materials['FIRE_EMIT_Mantle.column'])
        g.n['Map Range.009'].inputs[4].default_value=4.94
        g.n['Mix (Legacy).001'].inputs[2].default_value=(3.18,1.08,.223,1.)


def deck(scene,frames):
    # The original 61-frame camera started at +6.8375. Its linear
    # vertical exaggeration would reach 2.70 at the end of the new take,
    # lifting condensed droplets right out of the pressure turn. Anchor
    # the simulated layer back at the water headers throughout the ascent.
    for o in scene.objects:
        if not (o.type=='VOLUME' and o.name.startswith('SPRAY_S4_Deck')):continue
        f=int(o.name.rsplit('_',1)[1])
        # Bound the unresolved lofting at the top of the pad. Ramp it
        # only once a substantial section of the plume is above deck.
        u=max(0.,min(1.,(f-79)/100.))
        ratio=(1.+.34*u*u*(3.-2.*u))/(1.04+.46*(f-1)/60.)
        o.scale.z*=ratio
        o.location.z=2.8+(o.location.z-2.8)*ratio
        o.data.render.step_size=.74
    g=Field(bpy.data.materials['SPRAY_S4.steam'])
    pv=next(n for n in g.n if n.type=='PRINCIPLED_VOLUME')
    # The grid supplies the mass. kit.gas already multiplies by density.
    # The stock PV attribute, if set, applies a second power. This made
    # dilute spillage beyond the wet lip (but in the grid) disappear.
    # Use the same single density factor for scattering and the light
    # it returns. Keep the actual headers, curtain and feed timing.
    pv.inputs['Density Attribute'].default_value=''
    pos=g.node('SeparateXYZ')
    g.set(pos.inputs[0],g.node('NewGeometry').outputs['Position'])
    x,y,z=pos.outputs
    t=g.envelope('Local time',frames)
    radial=g.math('SQRT',g.mad(x,x,g.mul(y,y)))
    large=g.noise(g.vec(g.mad(t,1.04,g.mul(x,.227)),g.mul(y,.233),g.mad(t,-2.17,g.mul(z,.191))),3.3)
    # Soften the VDB bounding-box top and side faces with turbulent displacement
    # so the steam never clips flat against the domain ceiling.
    def lid(f):
        u=max(0.,min(1.,(f-79)/100.))
        return 2.8+38.2*(1.+.34*u*u*(3.-2.*u))
    s=g.n['Dissipation.004'].inputs
    track(g,s[1],[(f,lid(f)-17.) for f,_ in frames])
    track(g,s[2],[(f,lid(f)-2.) for f,_ in frames])
    g.set(s[0],g.mad(large,12.,g.add(z,-6.)))
    for name,a,b,axis,amp_n in (('Dissipation',-49.,-36.,x,8.),('Dissipation.001',34.,49.,x,8.),
                                ('Dissipation.002',-54.,-41.,y,8.),('Dissipation.003',38.,66.,y,20.)):
        s=g.n[name].inputs
        s[1].default_value,s[2].default_value=a,b
        g.set(s[0],g.mad(large,amp_n,g.add(axis,-.5*amp_n)))
    fine=g.noise(g.vec(g.mad(t,3.2,g.mul(x,.708)),g.mul(y,.688),g.mad(t,-4.25,g.mul(z,.443))),2.7)
    eddy=g.mad(large,.71,g.mul(fine,.29))
    fraction=g.remap(eddy,.337,.671,.213,1.29,'Condensation in folds')
    air=g.remap(z,4.2,28.,1.,.69,'Dilution')
    # While the headers come up to pressure, most water is a clear
    # stream or vapour. Let the condensate form on the cool side of
    # this shear layer. A rigid bright annulus otherwise emerges at
    # the edge of the deck as soon as the stubs on the rim are active.
    breakup=g.remap(t,2.21,6.39,.003,.174,'Droplet loading')
    threshold=g.mad(large,23.,g.add(z,-11.5))
    shade=g.remap(threshold,4.5,15.,.084,.89,'Advected fronts')
    # Cold mixture rolls up around the launcher skirt. Do not use the
    # above-deck falloff on droplets entrained in the escaping wall jet.
    # The underside is actually at -4.82 m (2.8 m - 25 ft).
    qx=g.math('MAXIMUM',g.add(g.math('ABSOLUTE',x),-14.55),0.)
    qy=g.math('MAXIMUM',g.add(g.math('ABSOLUTE',g.add(y,-9.8)),-18.4),0.)
    outside=g.add(g.math('SQRT',g.mad(qx,qx,g.mul(qy,qy))),-6.)
    wet=g.math('MAXIMUM',g.remap(z,-5.2,1.7,1.,0.),
               g.remap(g.mad(eddy,8.,outside),.3,9.8,0.,1.))
    # KSC_69-71212 (medium transfer, 32.68, 36.62 and 42.82 s)
    # still resolves the plate between the plumes. The sides of the
    # trench are obscured first. More water survives in the outer flow
    # than near y=0, in the hot curtain over the deflector ridge.
    wing=g.remap(g.mad(large,14.,g.math('ABSOLUTE',y)),13.,40.,.032,.91)
    loaded=g.remap(t,4.32,9.02,0.,1.)
    crest=g.mad(loaded,.19,g.mul(wing,g.remap(t,2.63,6.29,0.,.62)))
    outflow=g.mul(crest,wet)
    weight=g.mul(g.mul(fraction,air),g.math('MAXIMUM',g.mul(breakup,shade),outflow))
    # Direct scattering is still evaluated by Cycles. Modulate only the
    # unresolved returned light term with distance from the hot column
    # and shelter within the folds. Lower the cool-water optical depth.
    g.n['Entrained water at ground level'].inputs[3].default_value=1.43
    g.n['Droplet fraction'].inputs[3].default_value=.77
    g.n['Droplet fraction'].inputs[4].default_value=1.54
    mass=g.mul(g.src(pv.inputs['Density']),weight)
    g.set(pv.inputs['Density'],mass)
    hot=g.remap(radial,6.,48.,1.74,.15,'Illumination from core')
    off=g.mul(g.remap(z,-4.,23.,1.,.36),g.remap(t,5.1,9.3,1.,.67))
    g.set(pv.inputs['Emission Strength'],g.mul(mass,g.mul(hot,off)))
    pv.inputs['Emission Color'].default_value=(1.,.539,.193,1.)


def photographic(key,scene):
    if scene.use_nodes and scene.node_tree:
        if key=='LC.S5':
            n=scene.node_tree.nodes.get('LOOK.FILM_lens_halation')
            if n is not None:
                n.inputs['Strength'].default_value=.11
                n.inputs['Size'].default_value=.80
        elif key=='LC.Lift':
            n=scene.node_tree.nodes.get('LOOK.Veil')
            if n is not None:
                n.inputs['Strength'].default_value=.115
                n.inputs['Size'].default_value=.36
    if key=='LC.Lift':
        for m in bpy.data.materials:
            if m.name.startswith('SOUTH_EMIT_Crest'):
                n=Field(m).by_label('Mist and dense heads')
                n.inputs[1].default_value=(.673,.594,.529,1.)
                n.inputs[2].default_value=(.925,.790,.666,1.)
            elif m.name.startswith('NORTH_EMIT_S4'):
                for node in m.node_tree.nodes:
                    if node.type=='VECT_MATH' and node.operation=='MULTIPLY' and not node.inputs[1].is_linked:
                        v=node.inputs[1].default_value
                        if abs(v[0]-1.)<.03 and abs(v[1]-.724)<.03 and abs(v[2]-.582)<.03:
                            node.inputs[1].default_value=(1.,.86,.74)
        scene.objects['FIRE_LAMP_Impact'].data.exposure-=.20
        scene.objects['FIRE_LAMP_Ridge'].data.exposure+=.95
        scene.objects['FIRE_LAMP_Column'].data.exposure+=.80


def crest(scene):
    g=Field(bpy.data.materials['SOUTH_EMIT_Crest_S1.south'])
    v=g.n['Principled Volume'].inputs
    g.n['Map Range.001'].inputs[3].default_value=.55
    v['Emission Color'].default_value=(1.,.52,.20,1.)
    track(g,g.n['Mouth'].outputs[0],MOUTH)
    g.gain(v['Emission Strength'],g.remap(g.n['Separate XYZ'].outputs['Z'],4.,34.,1.,.12))
    for c in curves(scene.objects['FIRE_LAMP_South'].data):
        old=[(f,c.evaluate(f)) for f in range(-4,67)]
        if c.data_path=='energy':
            set_curve(c,[(f,e*.47*float(np.interp(f,*zip(*MOUTH)))/.90) for f,e in old])
        elif c.data_path=='color' and c.array_index:
            set_curve(c,[(f,(.50,.20)[c.array_index-1]) for f,_ in old])


def embers(scene):
    ob=scene.objects.get('FIRE_S1_Incandescent carbon')
    if ob is None:return
    me=ob.data
    n=len(me.vertices)
    k=n//32
    rng=np.random.default_rng(6911)
    def grab(name,w):
        a=np.empty(n*w,'f')
        me.attributes[name].data.foreach_get('vector' if w>1 else 'value',a)
        return a.reshape(n,w)
    def put(name,a):
        me.attributes[name].data.foreach_set('vector' if a.shape[1]>1 else 'value',
                                             np.ascontiguousarray(a,'f').ravel())
    keep=np.zeros(k)
    keep[rng.permutation(k)[:90]]=1.
    born=np.where(rng.random(k)<.72,rng.uniform(-.75,-.05,k),-.05+.50*rng.random(k)**1.6)
    put('birth',(np.repeat(born,32)+rng.normal(0,.023,n))[:,None])
    put('life',grab('life',1)*np.repeat(keep,32)[:,None])
    slip,fall=grab('slip',3),grab('terminal',3)
    slip[:,2]=np.maximum(.8,np.repeat(rng.uniform(1.5,5.,k),32)+rng.normal(0,.4,n))-fall[:,2]
    put('slip',slip)
    me.update()
    ramp=bpy.data.materials['FIRE_EMIT_S1_suspended carbon'].node_tree.nodes['Color Ramp']
    ramp.color_ramp.elements[-1].color=(6.,3.2,.9,1.)


def apply(key,scene):
    frames=timeline(key)
    if key=='LC.Lift':deck(scene,frames)
    move(key,scene,frames)
    slip(scene,key,frames)
    shear(key)
    photographic(key,scene)
    if key=="LC.S1" and "ML · wet entrainment" in bpy.data.materials:
        socket_light(scene)
        crest(scene)
        embers(scene)

def socket_mist(scene):
    # The upper haze is largely cold. Near the well it carries soot and
    # scatters the orange light from the hot outer sheet under the lips.
    # The latter term approximates unresolved multiple scattering in
    # this one short-exposure camera. It goes out with the gas density.
    m=bpy.data.materials['ML · wet entrainment']
    m.cycles.volume_step_rate=.90
    m.node_tree.animation_data_clear()
    g=Field(m)
    g.n.clear()
    output=g.node('OutputMaterial')
    gas=g.node('VolumePrincipled')
    g.set(output.inputs['Volume'],gas.outputs[0])
    gas.inputs['Density Attribute'].default_value=''
    gas.inputs['Anisotropy'].default_value=.40
    pos=g.node('SeparateXYZ')
    g.set(pos.inputs[0],g.node('NewGeometry').outputs['Position'])
    x,y,z=pos.outputs
    r=g.math('SQRT',g.mad(x,x,g.mul(y,y)))
    lift=g.envelope('Exit height',[(f,scene_height(t)) for f,t in timeline('LC.S1')])
    delta=g.add(z,g.mul(lift,-1.))
    raw=g.node('VolumeInfo').outputs['Density']
    clock=g.envelope('Haze clock',timeline('LC.S1'))
    dx,dy,dz=g.add(x,13.29),g.add(y,-14.35),g.add(z,-4.37)
    side=g.math('DIVIDE',g.mad(dx,-.7396,g.mul(dy,-.6730)),
                g.mad(dx,.6710,g.mad(dy,-.7374,g.mul(dz,.0774))))
    wisp=g.noise(g.vec(g.mul(x,.45),g.mul(y,.45),g.mad(clock,-6.,g.mul(z,.45))),2.2)
    warped=g.mad(g.add(wisp,-.5),.30,side)
    lean=g.mad(g.math('MAXIMUM',g.add(z,-3.),0.),.03,1.)
    left_side=g.math('DIVIDE',warped,lean)
    flank=g.math('MAXIMUM',
                 g.mul(g.remap(left_side,-.305,-.255,0.,1.),g.remap(left_side,-.150,-.100,1.,0.)),
                 g.mul(g.remap(warped,.100,.140,0.,1.),g.remap(side,.195,.226,1.,0.)))
    depth=g.remap(r,4.76,7.03,.785,g.mad(flank,.30,.12),'Peripheral entrainment')
    # Concentrated liquid patches can survive between the bells.
    # In the thin outer portions of the flow most droplets evaporate.
    condensation=g.remap(raw,.022,.745,.602,1.19,'Liquid fraction')
    upper=g.remap(delta,1.43,4.22,1.,1.4,'Cool shoulder')
    d=g.mul(g.mul(raw,depth),g.mul(upper,condensation))
    g.set(gas.inputs['Density'],d)
    hot=g.mul(g.remap(delta,.14,6.96,1.,.13),g.remap(r,5.7,8.8,1.,.37))
    soot=g.rgb((.516,.491,.423,1.),(.293,.237,.165,1.),hot)
    g.set(gas.inputs['Color'],g.rgb(soot,(.97,.955,.94,1.),flank))
    gas.inputs['Emission Color'].default_value=(1.,.466,.135,1.)
    g.set(gas.inputs['Emission Strength'],g.mul(d,g.mad(hot,.483,.055)))
    mat=bpy.data.materials['ML · reflected light']
    b=mat.node_tree.nodes.get('Principled BSDF')
    b.inputs['Base Color'].default_value=(.42,.47,.50,1.)
    b.inputs['Metallic'].default_value=.022
    b.inputs['Roughness'].default_value=.255
    b.inputs['Coat Weight'].default_value=.39
    b.inputs['Coat Roughness'].default_value=.125
    b.inputs['IOR'].default_value=1.312
    b.inputs['Transmission Weight'].default_value=.14
    ice=Field(mat)
    pos=ice.node('SeparateXYZ')
    geo=ice.node('NewGeometry')
    ice.set(pos.inputs[0],geo.outputs['Position'])
    orientation=ice.node('SeparateXYZ')
    ice.set(orientation.inputs[0],geo.outputs['Normal'])
    under=ice.remap(orientation.outputs[2],.15,-.98,.12,1.4)
    height=ice.remap(pos.outputs[2],3.15,10.4,.62,.06)
    ice.set(b.inputs['Emission Strength'],ice.mul(height,under))
    b.inputs['Emission Color'].default_value=(1.,.576,.237,1.)


def scene_height(t):
    from rise import height
    return height(t)


def socket_light(scene):
    socket_mist(scene)
    for light,weight in (('S1_East liner',.23),('FIRE_LAMP_Lips',.32),('FIRE_LAMP_Ridge',.47)):
        ob=scene.objects[light]
        ob.data.energy*=weight
        if ob.data.animation_data and ob.data.animation_data.action:
            for curve in ob.data.animation_data.action.fcurves:
                if curve.data_path=='energy':
                    for p in curve.keyframe_points:
                        p.co.y*=weight
                        p.handle_left.y*=weight
                        p.handle_right.y*=weight
    print('WELL',len([o for o in scene.objects if o.name.startswith('Veil_')]),flush=True)
