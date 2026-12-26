"""Surface below the CSM on revolution 13, reconstructed in the LM frame.

MR tables 7-I and 7-II: selenographic subpoints and height above Site 2.
Keep the near-side mesh in lunar coordinates. Move only the camera frame's
origin as Eagle orbits. Referenced DEM heights are meters above R=1737400.
"""
from math import sin,cos,pi,radians as rad,degrees as deg,atan2,asin,sqrt
from pathlib import Path
import numpy as np
import formation_nav as nav
from sunlight import angular,sun,local,R

R0=1737400.
SITE=-1927.972
ALT=62.7*1852.
SEP=nav.SEP_TIME
GET0=360720.


def rotation(t):
    # East at SEP follows the great circle through the two measured
    # directions; the small remaining rotation is the Moon's sidereal spin.
    a=local(31.86,.99)[2]
    b=local(116.21,1.11)[2]
    y=np.cross(a,b)
    y/=np.linalg.norm(y)
    surface=np.stack((np.cross(y,a),y,a))
    return R(-nav.N*SEP,1)@surface@R((t-SEP)*(2*pi/2360591.5))


def center(t):
    # Hermite interpolation between the two measured radii and
    # radial speeds. Keep a non-rotating frame for the spacecraft.
    u=t/SEP
    start=62.9*1852.
    rdot0=5333.8*.3048*sin(rad(.16))
    rdot1=5332.7*.3048*sin(rad(-.13))
    radius=(R0+SITE+start+(ALT-start)*u*u*(3.-2.*u)
            +SEP*(rdot0*u*(1-u)**2+rdot1*u*u*(u-1.)))
    return np.asarray(nav.down(t))*radius


def raycast(o,d,t):
    v=np.array(o)-center(t)
    ray=np.array(d)
    ray/=np.linalg.norm(ray)
    h=-v.dot(ray)
    det=h*h-(v.dot(v)-(R0+SITE)**2)
    if det<0:return None
    p=v+ray*(h-sqrt(det))
    a=rotation(t).T@p
    return np.array([deg(atan2(a[1],a[0])),deg(asin(a[2]/np.linalg.norm(a)))])


def sightlines(scene,samples):
    pts=[]
    camera=scene.camera
    for f,t in samples[4:-4:12]+samples[-5:-4]:
        scene.frame_set(f)
        x=camera.matrix_world
        for corner in camera.data.view_frame(scene=scene):
            ray=x.to_3x3()@corner
            p=raycast(x.translation,ray,t)
            assert p is not None
            pts.append(p)
    roi=np.stack((np.min(pts,axis=0),np.max(pts,axis=0)))
    print('SURVEYED WINDOW e,n',roi.round(6).tolist(),flush=True)
    return roi


def align(scene,key,samples):
    from mathutils import Vector as V,Matrix
    from cabin import write_vectors
    epoch=samples[len(samples)//2][1]
    sunlight=rotation(epoch)@sun(GET0+epoch)
    light=scene.objects['LOOK_Sun']
    light.rotation_euler=V(-sunlight).to_track_quat('-Z','Y').to_euler()
    root=scene.objects['BASE_Moon']
    write_vectors(root,'location',[(f,V(center(t))) for f,t in samples])
    print('SUN',key,epoch,sunlight,flush=True)
    if key=='F.Goodbye':
        roi=sightlines(scene,samples)
        path=Path(__file__).with_name('data')/'mare.npz'
        if not path.exists():raise FileNotFoundError(path)
        attach(scene,key,samples,path,roi,sunlight)
    elif key not in ('F.Inverted','F.Window'):
        path=Path(__file__).with_name('data')/(key+'.npz')
        attach(scene,key,samples,path,None,sunlight)


def tile_mesh(h,w,limits,scale=.5):
    import bpy
    west,east,south,north=limits
    degree=pi/180
    ny,nx=h.shape
    lon=(west+(np.arange(nx)+.5)/512.)*degree
    lat=(south+(np.arange(ny)+.5)/512.)*degree
    # Build the surface about a nearby tangent so sub-metre steps
    # survive conversion to Blender's single precision mesh coordinates.
    basis=local(.5*(west+east),.5*(south+north))
    origin=R0*basis[2]
    mesh=bpy.data.meshes.new('Seas / Mare Tranquillitatis, 512 samples per degree')
    co=np.empty((ny,nx,3),'f')
    c,s=np.cos(lon),np.sin(lon)
    for j in range(0,ny,192):
        block=slice(j,j+192)
        r=R0+h[block].astype('d')*float(scale)
        equator=r*np.cos(lat[block,None])
        for p,v in enumerate((equator*c,equator*s,r*np.sin(lat[block,None]))):
            co[block,:,p]=v-origin[p]
    assert np.isfinite(co).all()
    mesh.vertices.add(nx*ny)
    mesh.vertices.foreach_set('co',co.ravel())
    del co
    n=(ny-1)*(nx-1)
    idx=np.arange(nx*ny,dtype='i').reshape(ny,nx)[:-1,:-1].ravel()
    vi=(idx[:,None]+np.array([0,1,1+nx,nx],dtype='i')[None,:]).ravel()
    mesh.loops.add(n*4)
    mesh.loops.foreach_set('vertex_index',vi)
    mesh.polygons.add(n)
    mesh.polygons.foreach_set('loop_start',np.arange(0,4*n,4,dtype='i'))
    mesh.polygons.foreach_set('use_smooth',np.ones(n,dtype=bool))
    del vi,idx
    mesh.update(calc_edges=True)
    # Interpolate normalized I/F, with both source pixel centres half a
    # sample in from the corresponding label edges.
    def interp(a,b):
        v=np.clip((np.arange(a)+.5)*76./512.-.5,0.,b-1.)
        i=np.minimum(v.astype('i'),b-2)
        return i,(v-i).astype('f')
    ix,tx=interp(nx,w.shape[1])
    iy,ty=interp(ny,w.shape[0])
    cols=w[:,ix]*(1.-tx)+w[:,ix+1]*tx
    gray=cols[iy]*(1.-ty[:,None])+cols[iy+1]*ty[:,None]
    attr=mesh.attributes.new('Hapke 566','FLOAT','POINT')
    attr.data.foreach_set('value',(gray.astype('f')*.0001).ravel())
    return mesh,origin


def mare_material(key,sunlight):
    import bpy
    mat=bpy.data.materials.new('566 nm · sunlit soil')
    mat.use_nodes=True
    nt=mat.node_tree
    nodes=nt.nodes
    nodes.clear()
    surface=nodes.new('ShaderNodeOutputMaterial')
    rock=nodes.new('ShaderNodeBsdfDiffuse')
    rock.inputs['Roughness'].default_value=.025
    albedo=nodes.new('ShaderNodeAttribute')
    albedo.attribute_name='Hapke 566'
    iof=nodes.new('ShaderNodeVectorMath')
    iof.operation='MULTIPLY'
    # The WAC map is normalized at i=g=60 degrees, e=0. Recover a
    # relative diffuse color and print for the exposure of the CM foil.
    # Not a full multispectral Hapke inversion.
    iof.inputs[1].default_value=(3.63,3.56,3.44)
    nt.links.new(albedo.outputs['Fac'],iof.inputs[0])
    # Lunar-Lambert approximation. The diffuse BSDF already supplies
    # cos(i). Normalize the LS term at the WAC reference (mu0+.mu=1.5).
    # Blend weight, grazing clamp and print exposure are inferred.
    from fields import Field
    field=Field(mat)
    geo=nodes.new('ShaderNodeNewGeometry')
    # Procedural small craters in the 140-420 m band (filling the gap below
    # SLDEM2015's 59 m/px resolution without sub-pixel noise crawling).
    # Height is physically in metres (depth ~0.07-0.11 D); Bump uses Distance=1 m.
    obj_co=field.node('TexCoord').outputs['Object']
    def crater_layer(cell_m,prob,depth_m):
        vor=field.node('TexVoronoi')
        vor.feature='F1'
        vor.inputs['Scale'].default_value=1./cell_m
        field.set(vor.inputs['Vector'],obj_co)
        dist=vor.outputs['Distance']
        sep=field.node('SeparateColor')
        field.set(sep.inputs[0],vor.outputs['Color'])
        present=field.math('GREATER_THAN',sep.outputs['Red'],1.-prob)
        # Crater radius ~0.16..0.28 of cell pitch -> diameter 0.32..0.56 * cell_m
        rad=field.mad(sep.outputs['Green'],.12,.16)
        u=field.math('MINIMUM',field.math('DIVIDE',dist,rad),1.)
        bowl=field.math('SUBTRACT',field.mul(u,u),1.)
        rim_d=field.math('ABSOLUTE',field.math('SUBTRACT',dist,rad))
        rim=field.remap(rim_d,0.,field.mul(rad,.38),.18,0.)
        prof=field.mul(present,field.add(bowl,rim))
        return field.mul(prof,depth_m),field.mul(present,rim)
    c1,r1=crater_layer(880.,.38,38.)   # ~280-480 m craters
    c2,r2=crater_layer(420.,.48,25.)   # ~140-240 m craters
    c3,r3=crater_layer(210.,.48,15.)   # ~75-125 m craterlets
    c4,r4=crater_layer(115.,.44,8.5)   # ~40-65 m crisp 4K highland pits
    # Multi-scale rocky macro + fine regolith micro-relief to sharpen bright WAC highlands
    rock_tex=field.node('TexNoise')
    field.set(rock_tex.inputs['Vector'],obj_co)
    rock_tex.inputs['Scale'].default_value=1./180.
    rock_tex.inputs['Detail'].default_value=4.5
    rock_tex.inputs['Roughness'].default_value=.62
    height=field.add(field.add(field.add(c1,c2),field.add(c3,c4)),field.mul(rock_tex.outputs['Fac'],22.))
    bump=field.node('Bump')
    bump.inputs['Strength'].default_value=1.0 if key=='F.Goodbye' else .32
    bump.inputs['Distance'].default_value=1.0
    field.set(bump.inputs['Height'],height)
    normal=bump.outputs['Normal']
    def dot(a,b):
        d=nodes.new('ShaderNodeVectorMath')
        d.operation='DOT_PRODUCT'
        field.set(d.inputs[0],a)
        field.set(d.inputs[1],b)
        return field.math('MAXIMUM',d.outputs['Value'],0.)
    view=dot(normal,geo.outputs['Incoming'])
    incidence=dot(normal,tuple(sunlight))
    denom=field.math('MAXIMUM',field.math('ADD',view,incidence),.33)
    ls=field.math('DIVIDE',1.5,denom)
    disk=field.math('MULTIPLY_ADD',ls,.76,.24)
    # Crisp bright ejecta rim lift + subtle regolith micro-albedo contrast on bright highlands
    rim_sum=field.add(field.add(r1,r2),field.add(r3,r4))
    grain_albedo=field.mad(rock_tex.outputs['Fac'],.24,.88)
    albedo_var=field.mul(field.mad(rim_sum,.55,1.),grain_albedo)
    scale=nodes.new('ShaderNodeVectorMath')
    scale.operation='SCALE'
    nt.links.new(iof.outputs[0],scale.inputs[0])
    grade={'F.S1':.66,'F.Clear':1.04,'F.S2':1.05,'F.S3':.73,'F.S4':.62,
           'F.Goodbye':1.18,'F.Depart':.72}
    nt.links.new(field.mul(field.mul(disk,albedo_var),grade[key]),scale.inputs[3])
    nt.links.new(scale.outputs[0],rock.inputs['Color'])
    nt.links.new(normal,rock.inputs['Normal'])
    nt.links.new(rock.outputs[0],surface.inputs[0])
    return mat


def attach(scene,key,samples,path,roi,sunlight):
    import bpy
    from mathutils import Vector as V,Matrix
    from retime import curves
    if roi is None:
        mesh,origin=mapped_mesh(path)
    else:
        with np.load(path) as a:
            w,e,s,n=a['limits']
            assert np.all(roi[0]>np.array([w,s])+.15) and np.all(roi[1]<np.array([e,n])-.15)
            h_scale=float(a['scale']) if 'scale' in a else .5
            mesh,origin=tile_mesh(a['h'],a['w'],a['limits'],h_scale)
    mesh.materials.append(mare_material(key,sunlight))
    base=scene.objects['MOON_Relief']
    # The rest of the globe is still needed for the full hemisphere
    # of lunar reflection on Columbia and the terminal guidance antenna.
    base.visible_camera=False
    base.visible_shadow=False
    terrain=bpy.data.objects.new('Mare · SLDEM2015 / WAC 566',mesh)
    terrain.visible_glossy=False
    terrain.visible_diffuse=False
    terrain.visible_transmission=False
    terrain.rotation_mode='QUATERNION'
    scene.collection.objects.link(terrain)
    for f,t in samples:
        a=rotation(t)
        terrain.location=V(center(t)+a@origin)
        terrain.rotation_quaternion=Matrix(a.tolist()).to_quaternion()
        terrain.keyframe_insert('location',frame=f)
        terrain.keyframe_insert('rotation_quaternion',frame=f)
    for fc in curves(terrain):
        for p in fc.keyframe_points:p.interpolation='LINEAR'
    print('MARE',len(mesh.vertices),len(mesh.polygons),'faces',len(mesh.edges),'edges',flush=True)

def mapped_mesh(path):
    import bpy
    from sectors import grid,locations
    with np.load(path) as a:
        keys,vi,starts=grid(a['tiles'],True)
        n=len(keys)
        lon,lat=locations(keys)
        r=R0+a['h'].astype('d')*.5
        gray=a['w'].astype('f')*.0001
        assert len(r)==len(gray)==n
    mid=(.5*(lon.min()+lon.max()),.5*(lat.min()+lat.max()))
    origin=R0*local(*mid)[2]
    lon=np.radians(lon)
    lat=np.radians(lat)
    co=np.empty((n,3),'f')
    equator=r*np.cos(lat)
    co[:,0]=np.cos(lon)*equator-origin[0]
    co[:,1]=np.sin(lon)*equator-origin[1]
    co[:,2]=np.sin(lat)*r-origin[2]
    mesh=bpy.data.meshes.new(path.stem+' SLDEM / 256')
    mesh.vertices.add(n)
    mesh.vertices.foreach_set('co',co.ravel())
    mesh.loops.add(len(vi))
    mesh.loops.foreach_set('vertex_index',vi)
    mesh.polygons.add(len(starts))
    mesh.polygons.foreach_set('loop_start',starts)
    mesh.polygons.foreach_set('use_smooth',np.ones(len(starts),dtype=bool))
    mesh.update(calc_edges=True)
    attr=mesh.attributes.new('Hapke 566','FLOAT','POINT')
    attr.data.foreach_set('value',gray)
    return mesh,origin
