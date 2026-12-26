"""S-IC cutoff, scattered sunlight on the wake, and S-II start transient."""
from math import sin,cos,pi
import bpy
from fields import Field


def grey(mat,saturation):
    field=Field(mat)
    e=next(n for n in field.n if n.type=='EMISSION')
    hue=field.node('HueSaturation','Scattered colour')
    if isinstance(saturation,(int,float)):
        hue.inputs['Saturation'].default_value=saturation
    else:
        field.set(hue.inputs['Saturation'],field.envelope('Colour after CECO',saturation))
    field.set(hue.inputs['Color'],field.src(e.inputs[0]))
    field.set(e.inputs[0],hue.outputs[0])
    return field,e.inputs[1]


def recirculation(scene):
    # Hold the warm copper-amber plume hue from LD.S5 through CECO (f72),
    # then relax saturation smoothly as the centre engine shuts down.
    b=bpy.data.materials
    RELAX=((-8,1.),(66,1.),(72,.92),(80,.56),(92,.22),(106,.08),(147,0.))
    def hold(a,c):return [(f,c+(a-c)*w) for f,w in RELAX]
    bloom=b['CORE_EMIT_Bloom']
    bf=Field(bloom)
    be=next(n for n in bf.n if n.type=='EMISSION')
    bf.tint(be.inputs[0],(1.,1.75,1.05))
    g,power=grey(bloom,hold(.82,.54))
    g.gain(power,g.envelope('CECO relaxation',
                            [(-8,.88*.80),(70,.88*.80),(72,1.03*.80),(78,1.71*.80),
                             (86,1.84*.80),(106,1.34*.80),(147,.75*.80)]))
    g,power=grey(b['CORE_EMIT_Source5'],hold(.86,.58))
    # The inserted centre source had 4.5–6.5 times an outboard's gain.
    # Retain a visible short-lived pulse during chamber shutdown.
    g.gain(power,g.envelope('Central column',[(0,.265),(71,.265),(72.5,.31),(82,.26)]))
    for i in range(1,5):
        g,power=grey(b['CORE_EMIT_Source'+str(i)],hold(.90,.62))
        g.gain(power,.87)
    g,power=grey(b['FAN_EMIT_Wake'],hold(.90,.54))
    g.gain(power,g.envelope('Wake power',[(-8,.82),(72,.82),(106,.68),(147,.67)]))


def sic_cloud(scene,pin):
    """Apparent S-IC afterwake from the airborne S69-39958 sequence.

    An expanding, passively illuminated medium in the departing booster
    frame. Its chemistry and speed are not determined by this photograph.
    Use an effective widening and residence time, never apply a force.
    """
    mesh=bpy.data.meshes.new('Spent stage · plume boundary')
    pts=[]
    rings=36
    bounds=[(-.50,8.4),(0.,8.6),(32.,20.),(87.,38.),(164.,52.),(260.,50.),(360.,38.),(450.,27.)]
    for d,r in bounds:
        for i in range(rings):
            t=i*(2*pi/rings)
            pts.append((r*cos(t),r*sin(t),-d))
    # Viewed from above the top boundary has an outward +Z normal.
    faces=[list(range(rings)),list(reversed(range(len(pts)-rings,len(pts))))]
    for j in range(len(bounds)-1):
        for i in range(rings):
            a=j*rings+i
            b=j*rings+(i+1)%rings
            faces.append((a,a+rings,b+rings,b))
    mesh.from_pydata(pts,[],faces)
    mesh.update()
    cloud=bpy.data.objects.new('Separation · residual S-IC wake',mesh)
    scene.collection.objects.link(cloud)
    cloud.parent=scene.objects['BASE.SIC.Datum']
    m=bpy.data.materials.new('S-IC · scattered sunlight')
    m.use_nodes=True
    m.cycles.volume_step_rate=.16
    mesh.materials.append(m)
    m.node_tree.nodes.clear()
    g=Field(m)
    output=g.node('OutputMaterial')
    scatter=g.node('VolumeScatter','Sunlight in optically thin material')
    g.set(scatter.inputs['Color'],(.92,.902,.857,1.))
    g.set(scatter.inputs['Anisotropy'],.24)
    coord=g.node('TexCoord').outputs['Object']
    split=g.node('SeparateXYZ')
    g.set(split.inputs[0],coord)
    x,y,z=split.outputs
    d=g.mul(z,-1.)
    def env(name,pairs):
        return g.envelope(name,[(pin+24*t,v) for t,v in pairs])
    clock=env('Age relative to S-IC separation',[(-2.,-2.),(6.,6.)])
    feed=env('S-IC residual visibility',
             [(-1.46,0.),(-.95,.12),(-.70,.55),(-.45,.95),(0.,1.),(.6,1.),
              (1.2,.97),(2.7,.90),(3.9,.80),(5.2,.66),(7.,.42)])
    # Keep the longitudinal structure moving away from the nozzles.
    a=g.mad(clock,-117.,d)
    grow=g.mad(g.math("MINIMUM",152.,d),.207,7.2)
    wide=g.mul(grow,g.remap(d,150.,420.,1.,.42,'Spindle'))
    ix=g.math('DIVIDE',x,wide)
    iy=g.math('DIVIDE',y,wide)
    curl=g.noise(g.vec(g.mul(ix,1.785),g.mul(iy,1.785),g.mul(a,.013)))
    fine=g.noise(g.vec(g.mul(ix,6.55),g.mul(iy,6.55),g.mul(a,.035)),1.85)
    r=g.math('SQRT',g.mad(ix,ix,g.mul(iy,iy)))
    edge=g.remap(g.mad(curl,.37,r),g.remap(d,0.,40.,.78,.32),g.remap(d,0.,40.,1.10,1.21),1.,0.,'Diffuse rim')
    drift=g.mad(curl,.685,g.mul(fine,.315))
    breakup=g.remap(drift,.409,.686,.079,1.954,'Filaments')
    # A broad, softly tapering spindle attached right across the engine cluster.
    end=g.remap(d,140.,430.,1.,0.)
    begin=g.remap(d,0.,1.4,0.,1.)
    area=g.math('DIVIDE',7.2,grow)
    lens=g.mul(g.mul(g.mul(area,g.math("POWER",area,.74)),begin),end)
    rho=g.mul(.112,g.mul(g.mul(edge,lens),g.mul(feed,breakup)))
    g.set(scatter.inputs['Density'],rho)
    g.set(output.inputs['Volume'],scatter.outputs[0])
    for fc in m.node_tree.animation_data.action.fcurves:
        for k in fc.keyframe_points:k.interpolation='LINEAR'
    print('SIC WAKE',pin,'sunlit, passive',flush=True)


def burn(key,scene):
    b=bpy.data.materials
    pin=36 if key=='LE.S2' else -51
    if key=='LE.S2':
        g,power=grey(b['BURST_EMIT_Bloom'],.255)
        g.gain(power,.395)
        # Bind the diffuse envelope to the actual retro jets.
        for i in range(8):
            mat=b.get('BURST_EMIT_Retro'+str(i))
            if mat:grey(mat,.56)
    for i in range(4):
        mat=b.get('BURST_EMIT_Ullage'+str(i))
        if mat:grey(mat,.485)
    g,power=grey(b['HYDRO_EMIT_Spindle'],.52)
    g.gain(power,.21)
    low_mixture(key,scene,pin)
    sic_cloud(scene,pin)

def low_mixture(key,scene,pin):
    """Broaden the upper stage interface and dissipate the ullage jets.

    The old telephoto follows the S-II lip until the S-IC is nearly off
    screen. Use a wider acquisition to retain both stages during handoff.
    """
    from retime import curves,set_curve
    from stage_motion import shift,arc,T0,J2
    from math import hypot
    if key=='LE.S3':
        camera=scene.camera.data
        camera.lens=17000.
        camera.shift_x=-.049
        for line in curves(scene.objects['BASE.SIC']):
            if line.data_path=='location' and line.array_index==2:
                values=[(f,line.evaluate(f)-shift(T0+(f-pin)/24)) for f in range(-8,82)]
                set_curve(line,values)
    ob=scene.objects['HYDRO_Spindle']
    m=ob.data.materials[0]
    g=Field(m)
    for name,value in [('Math.006',-.00318),('Math.011',.166),('Math.012',124.)]:
        node=g.n[name]
        assert node.operation=='MULTIPLY' and not node.inputs[0].is_linked
        node.inputs[0].default_value=value
    end=g.n['Map Range']
    end.inputs[1].default_value=.285
    end.inputs[2].default_value=.755
    for v in ob.data.vertices:
        x,y,z=v.co
        scl=1.458*arc(-z)/max(.01,hypot(x,y))
        v.co.x=x*scl
        v.co.y=y*scl
    ob.data.update()
    def frames(pairs):return [(pin+24.*(t-T0),x) for t,x in pairs]
    for line in curves(m.node_tree):
        if '"Pressure rise"' in line.data_path:
            set_curve(line,frames([(t,.36+.64*x) for t,x in J2]))
        if '"Arrival"' in line.data_path:
            set_curve(line,frames([(164.29,0.),(164.55,640.)]))
    if key!='LE.S3':return
    # Table 2-2 defines the 166.1 s event by thrust falling *to 75%*.
    # Trailing light is an estimate. Use gas age to release the distant
    # front after the exit has gone dark, then retire the bounds.
    for i in range(4):
        ob=scene.objects['BURST_Ullage'+str(i)]
        g=Field(ob.data.materials[0])
        packet=g.by_label('Final packet')
        wake=g.src(packet.inputs[0]).node
        stop=g.src(packet.inputs[1]).node
        wake.inputs[1].default_value=3.372
        wake.inputs[2].default_value=3.772
        stop.inputs[1].default_value=3.718
        stop.inputs[2].default_value=3.900
        for line in curves(g.tree):
            if '"Thrust"' in line.data_path:
                set_curve(line,frames([(164.2,1.),(165.96,1.),(166.10,.94),(166.20,0.)]))
        for line in curves(ob):
            if line.data_path=='delta_scale':
                set_curve(line,frames([(166.25,1.),(166.305,.008)]))
