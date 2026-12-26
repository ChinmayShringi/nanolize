"""Optical constraints on the separated flow during S-IC flight.

Sources in check_pressure.py use vehicle station metres. The F-1 exit in
this project is station -115.4 inches. S69-39957 gives an apparent contour
only. Time, azimuthal variations and scattered intensity are estimates.
Variation of the hot layer is NOT the motion of the external shock itself.
"""
import math
import bpy
from fields import Field
from retime import curves

# Reading of Fig. 17-7 in MPR-SAT-FE-69-9. Use the spread in the
# optical picks, especially around CECO, not a hard jump on that frame.
STATION=[(99,1.2),(101,4.3),(105,3.7),(108,4.6),(109,3.0),(110,4.1),
         (111,6.3),(112,5.2),(113,4.2),(114,5.8),(116,15.0),(117,11.9),
         (118,14.),(119,13.5),(120,18.7),(121,16.),(122,15.5),(123,17.8),
         (124,13.6),(125,19.),(126,14.8),(127,17.5),(128,15.2),(129,17.6),
         (130,21.9),(131,27.8),(132,23.4),(133,25.4),(134,28.3),(135,21.6),
         (136,22.4),(137,19.5),(138,22.8),(139,20.),(140,17.),(141,18.4),
         (142,19.8),(143,17.7),(144,18.3),(145,23.6),(146,27.),(147,31.9),
         (148,30.3),(149,30.3),(150,32.9),(151,32.6),(152,33.6),(153,31.6),
         (154,32.9),(155,31.5),(156,32.6),(157,32.6),(158,32.8),(160,31.9)]
ZERO=115.4*.0254

def reach(t):
    def weight(t_i):
        return math.exp(-.5*((t_i-min(160.,t))/1.07)**2)
    avg=sum(weight(u)*y for u,y in STATION)/sum(weight(u) for u,y in STATION)
    return ZERO+avg


def separated(key,scene):
    # No new source during the ascent. Vary the extents of the optically
    # thin gas that was already returning along the sides of the vehicle.
    if key=='LD.S5':
        o=scene.objects['FAN_EMIT_S5.Bloom']
        clock=110.-69./24.
    elif key.startswith('LE.'):
        o=scene.objects['CORE_Bloom']
        clock=135.20-71/24. if key=='LE.S1' else 162.30-35/24.
    else:return
    for line in curves(o):
        if not (line.data_path=='scale' or (line.data_path=='location' and line.array_index==2)):continue
        for point in line.keyframe_points:
            f=point.co.x
            t=clock+(f-1)/24.
            if t<99 or t>162.13:continue
            h=reach(t)
            if t>161.63:
                # Preserve the loss of feed as chamber pressure decays.
                h+=(8.-h)*(t-161.63)/.5
            if line.data_path=='scale':
                point.co.y=10.+h*.181 if line.array_index<2 else h*.62
            else:
                point.co.y=h*.38
            point.interpolation='LINEAR'
        line.update()


def xyz(g,root):
    space=g.node('TexCoord')
    space.object=root
    sep=g.node('SeparateXYZ')
    g.set(sep.inputs[0],space.outputs['Object'])
    return tuple(sep.outputs)


def opening(g,z):
    aft=g.remap(z,-50.,43.,12.,.1)
    extra=g.remap(z,31.,53.,3.55,0.)
    radius=g.add(g.add(aft,extra),g.mad(z,-.463,49.8))
    # Projection of the long-lens camera is foreshortened. This is a
    # visual fit in stack-length coordinates, not an inferred Mach angle.
    return g.mul(radius,g.remap(z,1.,78.,.669,1.022))


def bound(g,root,k):
    # Existing twelve streams remain warmest at the exits. Avoid a
    # near-isotropic sheet expanding unhindered into the oncoming air.
    x,y,z=xyz(g,root)
    r=g.math('SQRT',g.mad(x,x,g.mul(y,y)))
    radius=opening(g,z)
    shed=g.math('SUBTRACT',r,radius)
    edge=g.remap(shed,-4.,15.,1.,.011,'Swept pressure surface')
    e=next(n for n in g.n if n.type=='EMISSION')
    g.gain(e.inputs[1],g.mul(edge,k))


def shell(parent,scene):
    # Closed integration bounds follow the pressure region. All physical
    # emission decays before the mesh ends. Coordinates in stack metres.
    bounds=[(-289.,270.),(-104.,183.),(-29.,113.),(19.,75.),(68.,39.),(116.,15.)]
    count=48
    points=[(r*math.cos(math.tau*i/count),r*math.sin(math.tau*i/count),z)
            for z,r in bounds for i in range(count)]
    faces=[list(reversed(range(count))),list(range(len(points)-count,len(points)))]
    for j in range(len(bounds)-1):
        for i in range(count):
            a=j*count+i
            b=j*count+(i+1)%count
            faces.append((a,b,b+count,a+count))
    mesh=bpy.data.meshes.new('Displaced gas boundary')
    mesh.from_pydata(points,[],faces)
    mesh.update()
    obj=bpy.data.objects.new('S-IC · stream surface at separation',mesh)
    scene.collection.objects.link(obj)
    obj.parent=parent
    obj.visible_shadow=False
    for f,state in [(0,True),(35,True),(36,False),(73,False),(74,True)]:
        obj.hide_render=state
        obj.keyframe_insert('hide_render',frame=f)
    return obj


def collision(scene):
    """A radiance proxy for solid particles deflected into the slipstream.

    Shape constrained at peak by the width of ALOTS S69-39957. Injection
    is causal and ends with the brief retro firing. The front and dispersal
    delays along the aft sector give the trailing sheet time to clear.
    """
    parent=scene.objects['BASE.Stack']
    for name in ['Bloom']+['Retro'+str(i) for i in range(8)]:
        m=bpy.data.materials['BURST_EMIT_'+name]
        bound(Field(m),parent,.69 if name=='Bloom' else .786)
    ob=shell(parent,scene)
    material=bpy.data.materials.new('Retro · mixed-stream sunlight')
    ob.data.materials.append(material)
    material.use_nodes=True
    material.cycles.volume_sampling='DISTANCE'
    material.cycles.volume_step_rate=3.1
    g=Field(material)
    g.n.clear()
    end=g.node('OutputMaterial')
    x,y,z=xyz(g,parent)
    r=g.math('SQRT',g.mad(x,x,g.mul(y,y)))
    elapsed=g.envelope('Separation time',[(f,(f-36)/24.) for f in [26,36,62,83]])
    for fc in curves(g.tree):
        for p in fc.keyframe_points:p.interpolation='LINEAR'
    distance=g.math('SQRT',g.mad(r,r,g.math('POWER',g.math('ABSOLUTE',g.add(z,-10.245)),2.)))
    time=g.mad(distance,-.00112,elapsed)
    on=g.remap(time,-.007,.089,0.,1.,'Propagating front')
    age=g.mad(g.math('MINIMUM',0.,z),.00164,time)
    off=g.remap(age,.581,.983,1.,0.,'Wake relaxation')
    pulse=g.mul(on,off)
    # The nozzle sheets have discrete azimuths. Break up the entrained
    # layers against these streams without rotating the whole envelope.
    proj=g.math('DIVIDE',g.mul(g.mul(x,y),2.),g.mad(r,r,5.))
    sector=g.mul(proj,proj)
    adv=g.mad(elapsed,274.,z)
    roll=g.noise(g.vec(g.mul(x,.033),g.mul(y,.034),g.mul(adv,.027)),3.15)
    grain=g.noise(g.vec(g.mul(x,.15),g.mul(y,.15),g.mul(adv,.089)),2.65)
    swirl=g.mad(roll,.782,g.mul(grain,.218))
    cold=g.remap(z,-99.,28.,1.,0.)
    depth=g.mad(cold,15.,5.85)
    wiggle=g.mul(g.mad(swirl,3.92,-1.96),g.remap(z,-89.,39.,14.,1.34))
    radius=g.add(opening(g,z),g.mul(g.add(sector,-.5),depth))
    radius=g.math('MAXIMUM',2.,g.add(radius,wiggle))
    q=g.math('DIVIDE',r,radius)
    # The projected limbs are longer chords of the same volume. Leave
    # the fin shadows readable. Fade toward the nose of the stack.
    rim=g.remap(q,.67,1.04,.341,1.645,'Boundary layer')
    fold=g.remap(swirl,.375,.665,.012,1.59,'Mixing folds')
    cross=g.mul(g.remap(q,.909,1.098,1.,0.),g.remap(q,.06,.317,.19,1.))
    mass=g.mul(g.mul(cross,rim),g.mul(fold,g.mad(sector,.724,.71)))
    axial=g.remap(z,31.,62.,.75,.534,'Forward edge')
    tail=g.remap(z,-217.,42.,0.,1.)
    gate=g.mul(tail,g.remap(z,83.,107.,1.,0.))
    density=g.mul(g.mul(mass,pulse),g.mul(gate,g.mul(axial,.00169)))
    # Effective path extinction in the dense part. Use an optically thin
    # source function elsewhere, with weak temperature dependence.
    atten=g.node('VolumeAbsorption','Cool solids')
    atten.inputs['Color'].default_value=(0.,0.,0.,1.)
    g.set(atten.inputs['Density'],g.mul(density,.53))
    power=g.node('Emission','Returned light')
    g.set(power.inputs['Color'],g.rgb((1.,.951,.894,1.),(.72,.795,.878,1.),cold))
    g.set(power.inputs[1],g.mul(density,.828))
    glow=g.node('AddShader')
    g.set(glow.inputs[0],power.outputs[0])
    g.set(glow.inputs[1],atten.outputs[0])
    g.set(end.inputs['Volume'],glow.outputs[0])
    print('SEPARATION PRESSURE',ob.name,flush=True)
