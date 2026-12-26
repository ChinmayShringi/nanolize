"""TLI in eclipse, sunlight first seen during the burn and S-IVB cutoff.

The packed Earth shaders have a fixed solar direction. Rotate the entire
vehicle, its camera and local lights, and the Earth under that same Sun.
Keep all motion in SI units in a vehicle-centred, non-spinning frame.
"""
from math import radians,cos,sin,tan,pi,exp,sqrt
import bpy
from mathutils import Matrix,Quaternion as Q,Vector as V
import numpy as np

from fields import Field
from retime import curves,set_curve
from navigation import state,disc,trace,SEA,POLAR
from boost_nav import ramp
from rendezvous import setup,linear_cam,ease

LIP=-23.94
Z=V((0,0,1))
SUN=V((cos(radians(17))*cos(radians(-72)),cos(radians(17))*sin(radians(-72)),sin(radians(17))))
SCHEDULE={'D.Parking':(144,19,726.),'D.Ignition':(156,46,9856.20),
          'D.Dawn':(214,49,10107.),'D.S1':(70,36,10203.03)}

# 20-band spectral tables (395..685 nm) for physically accurate orbital sunrise
# radiative transfer (Rayleigh lambda^-4.08 + tropospheric Mie + stratospheric
# Junge aerosol layer + Chappuis ozone absorption -> CIE 1931 -> Linear Rec.709).
_LAM=np.linspace(395.,685.,20)


def _g_lobe(x,mu,s1,s2):
    t=(x-mu)*np.where(x<mu,s1,s2)
    return np.exp(-.5*t*t)


def _spectral_tables():
    lam=_LAM
    xbar=(1.056*_g_lobe(lam,599.8,.0264,.0323)
          +.362*_g_lobe(lam,442.0,.0624,.0374)
          -.065*_g_lobe(lam,501.1,.0490,.0382))
    ybar=(.821*_g_lobe(lam,568.8,.0213,.0247)
          +.286*_g_lobe(lam,530.9,.0613,.0322))
    zbar=(1.217*_g_lobe(lam,437.0,.0845,.0278)
          +.681*_g_lobe(lam,459.0,.0385,.0725))
    b_sun=(lam**-5)/(np.exp(1.4388e7/(lam*5778.))-1.)
    b_sun/=b_sun.mean()
    m_xyz2rgb=np.array([[3.2406,-1.5372,-.4986],
                        [-.9689,1.8758,.0415],
                        [.0557,-.2040,1.0570]])
    w_rgb=m_xyz2rgb@np.stack([xbar,ybar,zbar],axis=0)
    white=w_rgb@b_sun
    w_rgb=(w_rgb/white[:,None])*b_sun[None,:]
    sig_r=.01162*(550./lam)**4.08
    sig_m1=.0115*(550./lam)**.85
    sig_m2=.0019*(550./lam)**1.25
    o3_shape=(.78*np.exp(-.5*((lam-575.)/24.)**2)
              +1.00*np.exp(-.5*((lam-603.)/22.)**2)
              +.30*np.exp(-.5*((lam-535.)/32.)**2)
              +.15*np.exp(-.5*((lam-648.)/26.)**2))
    sig_o3=.0025*o3_shape
    return w_rgb,sig_r,sig_m1,sig_m2,sig_o3


_W_RGB,_SIG_R,_SIG_M1,_SIG_M2,_SIG_O3=_spectral_tables()


def spectral_transmission(heights_m):
    """20-band spectral Chapman tangent transmission -> Linear Rec.709 RGB."""
    h=np.asarray(heights_m,dtype=np.float64)*.001  # km
    r_km=SEA*.001
    hc=np.clip(h,0.,1e4)
    c_r=sqrt(2.*pi*r_km*8.0)*np.exp(-hc/8.0)
    c_m1=sqrt(2.*pi*r_km*1.85)*np.exp(-hc/1.85)
    c_m2=sqrt(2.*pi*r_km*4.2)*np.exp(-.5*(np.maximum(0.,hc-16.5)/4.2)**2)*.30
    c_o3=sqrt(2.*pi*r_km*6.5)*np.exp(-.5*((hc-23.5)/6.5)**2)*.82
    tau=(c_r[:,None]*_SIG_R+1.12*c_m1[:,None]*_SIG_M1
         +1.12*c_m2[:,None]*_SIG_M2+c_o3[:,None]*_SIG_O3)
    # Horizon visibility begins right at the refracted limb (-0.35..+1.8 km) so
    # the first ruby solar cap nestles cleanly INSIDE the glowing crimson band
    # with zero dark detachment gap beneath the atmospheric boundary.
    vis=np.clip((h+.35)/2.15,0.,1.)
    vis=vis*vis*(3.-2.*vis)
    trans=np.exp(-tau)*vis[:,None]
    rgb=np.maximum(0.,trans@_W_RGB.T)
    return rgb


def spectral_disc(t,orbit=state):
    """Limb-darkened, spectrally transmitted solar irradiance averaged over the disc."""
    h,_=disc(t)
    ords=np.linspace(-1.,1.,len(h))
    chord=np.sqrt(np.maximum(0.,1.-ords*ords))
    # Solar limb darkening approximation across chord
    w=chord*(.45+.55*chord)
    rgb=np.average(spectral_transmission(h),axis=0,weights=w)
    return h,rgb


def keyq(ob,f,q):
    ob.rotation_mode='QUATERNION'
    if q.dot(ob.rotation_quaternion)<0:q.negate()
    ob.rotation_quaternion=q
    ob.keyframe_insert('rotation_quaternion',frame=f)


def smooth(ob):
    for fc in curves(ob):
        for p in fc.keyframe_points:p.interpolation='LINEAR'


def link(scene,name,mesh=None):
    o=bpy.data.objects.new(name,mesh)
    scene.collection.objects.link(o)
    return o


def geometry(scene,key,times,orbit=state):
    body=link(scene,'Plumbline to film frame')
    scene.objects['STAGE_Stack'].parent=body
    scene.camera.parent=body
    for ob in scene.objects:
        if ob.name.startswith(('LIFE_Free.Spall.','LIFE_Rime.','S1_')):
            ob.parent=body
            if key!='D.S1' and ob.type!='LIGHT':
                ob.animation_data_clear()
                ob.hide_render=True
    root=scene.objects['EARTH_Atlas.Earth']
    pivot=scene.objects['EARTH_Inertial map axes']
    root.animation_data_clear()
    pivot.animation_data_clear()
    pivot.rotation_quaternion=Q()
    start=scene.objects['EARTH_Atlas.Surface'].rotation_quaternion.copy().inverted()
    # The surface meshes are already expressed in map (0E,90E,N)
    # coordinates under 'start.inverted()'. Apply oblateness there.
    # The small Pacific patch uses the same object rotation.
    for ob in pivot.children:
        if ob.type=='MESH':
            ob.scale=(SEA/6371000.,SEA/6371000.,POLAR/6371000.)
    sun=scene.objects['LOOK_Sun']
    sun.rotation_mode='QUATERNION'
    sun.rotation_quaternion=(-SUN).to_track_quat('-Z','Y')
    lamp=sun.data
    lamp.animation_data_clear()
    lamp.angle=2*orbit(times[0][1])[4]
    rays=[]
    for f,t in times:
        r,b,g,s,sd=orbit(t)
        rot=V(s).rotation_difference(SUN)
        vehicle=rot@Matrix(b.T).to_quaternion()
        keyq(body,f,vehicle)
        root.location=rot@-V(r)
        root.keyframe_insert('location',frame=f)
        keyq(root,f,rot@Matrix(g).to_quaternion()@start)
        if key=='D.Dawn':
            h,c=spectral_disc(t,orbit)
            peak=float(max(1e-9,c.max()))
            # Match physical key energy & saturated spectral sunrise hue
            # (deep crimson -> molten orange -> blazing gold -> crisp sunlight)
            # without early cream bleaching on the white S-IVB flank.
            lamp.energy=4.45*peak
            lamp.color=tuple((c/peak).tolist())
            lamp.keyframe_insert('energy',frame=f)
            lamp.keyframe_insert('color',frame=f)
            v=V(r)
            up=rot@(v-v.dot(V(s))*V(s)).normalized()
            rays.append((f,up,sd,h,c))
    for ob in (root,body,lamp):smooth(ob)
    if key=='D.Ignition':lamp.energy=0.
    if key=='D.Dawn':photosphere(scene,rays)
    # Packed atmosphere used a sphere. The ray tangent here is just
    # over the equatorial Pacific. Use the radius at the Sun's tangent
    # latitude, avoiding a 6-7 km displacement of the spectral edge.
    r,b,g,s,_=orbit(times[len(times)//2][1])
    tangent=r-s*np.dot(s,r)
    sn=np.dot(tangent,g[:,2])/np.linalg.norm(tangent)
    radius=SEA/(1.+sn*sn*((SEA/POLAR)**2-1.))**.5
    air=Field(bpy.data.materials['EARTH_EMIT_Air'])
    k=air.by_label('Impact height · km')
    assert k.operation=='SUBTRACT' and not k.inputs[1].is_linked
    k.inputs[1].default_value=radius*.001
    return body


def photosphere(scene,rays):
    # Sun at optical infinity. Camera-only refracted photosphere disc with
    # true linear HDR spectral transmission (matched to LOOK_Sun and driving
    # the multi-layer compositor optical lens flare / diffraction starburst).
    distance=8.2e5
    mesh=bpy.data.meshes.new('Solar photosphere')
    n=176
    vertices=[(cos(i*2*pi/n),sin(i*2*pi/n),0.) for i in range(n)]
    mesh.from_pydata(vertices,[],[tuple(range(n))])
    mesh.update()
    star=link(scene,'Sun · 16 July',mesh)
    for k in ('diffuse','glossy','shadow','transmission','volume_scatter'):setattr(star,'visible_'+k,False)
    star.location=SUN*distance
    for f,up,sd,h,_ in rays:
        h_mid_km=float(h[32])*.001
        r_disc=distance*tan(sd)
        # Physical atmospheric refraction compresses the LOWER limb upward more
        # than the upper limb (never pulling the upper limb down into solid Earth!).
        # Pin the top edge to its refracted elevation so the ruby solar sliver
        # nests cleanly INSIDE the glowing crimson atmospheric edge at f49..f80.
        ref_t=1.-ease((h_mid_km+4.)/18.)
        squash=.42+.44*(1.-ref_t)
        lift=r_disc*((1.-squash)+.24*ref_t)
        star.location=SUN*distance+up*lift
        star.keyframe_insert('location',frame=f)
        star.scale=(r_disc,r_disc*squash,r_disc)
        star.keyframe_insert('scale',frame=f)
        keyq(star,f,Matrix((up.cross(SUN),up,SUN)).transposed().to_quaternion())
    smooth(star)
    m=bpy.data.materials.new('Transmitted sunlight')
    mesh.materials.append(m)
    m.use_nodes=True
    m.cycles.emission_sampling='NONE'
    g=Field(m)
    g.n.clear()
    co=g.node('TexCoord').outputs['Object']
    xy=g.node('SeparateXYZ')
    g.set(xy.inputs[0],co)
    x,y,z=xy.outputs
    mid=g.envelope('Height of central ray',[(f,float(h[32])) for f,_,_,h,_ in rays])
    span=g.envelope('Disc half-height',[(f,float((h[-1]-h[0])/2)) for f,_,_,h,_ in rays])
    elevation=g.mad(span,y,mid)
    # Build shared 1D float32 LUT from spectral_transmission() so the camera-visible
    # solar photosphere, compositor glare, and LOOK_Sun spacecraft key share the
    # EXACT same 20-band physical Rayleigh + Mie + Chappuis-ozone transmission table.
    nh_s=256
    h_min_m,h_max_m=-3000.,48000.
    h_grid=np.linspace(h_min_m,h_max_m,nh_s)
    t_rgb=spectral_transmission(h_grid)
    im_s=bpy.data.images.new('DAWN_SunTransLUT',width=nh_s,height=1,
                             alpha=False,float_buffer=True,is_data=True)
    rgba_s=np.ones((1,nh_s,4),np.float32)
    rgba_s[0,:,:3]=t_rgb.astype(np.float32)
    im_s.pixels.foreach_set(rgba_s.ravel())
    im_s.update()
    im_s.pack()

    u_s=g.node('MapRange','Solar height LUT U')
    u_s.interpolation_type='LINEAR'
    u_s.clamp=True
    g.set(u_s.inputs[0],elevation)
    u_s.inputs[1].default_value=h_min_m
    u_s.inputs[2].default_value=h_max_m
    u_s.inputs[3].default_value=.5/nh_s
    u_s.inputs[4].default_value=(nh_s-.5)/nh_s
    tex_s=g.node('TexImage','Shared spectral sun transmission')
    tex_s.image=im_s
    tex_s.extension='EXTEND'
    tex_s.interpolation='Linear'
    g.set(tex_s.inputs['Vector'],g.vec(u_s.outputs[0],.5,0.))
    em=g.node('Emission')
    g.set(em.inputs[0],tex_s.outputs['Color'])
    # True linear HDR solar luminance: calibrated with exact 20-band transmission
    # so f49..f80 emerges deep ruby-orange, f100 ("Gee, that's going to be bright")
    # already breaks through with fiery orange bloom, and f140..f214 crescendos
    # into a blinding golden-white sunrise erasing the lower horizon edge cleanly.
    rho=g.mad(x,x,g.mul(y,y))
    mu=g.math('SQRT',g.math('MAXIMUM',0.,g.mad(rho,-1.,1.)))
    limb=g.mad(mu,.55,.45)
    g.set(em.inputs[1],g.mul(limb,2150.))
    add=g.node('AddShader')
    g.set(add.inputs[0],em.outputs[0])
    g.set(add.inputs[1],g.node('BsdfTransparent').outputs[0])
    g.set(g.node('OutputMaterial').inputs[0],add.outputs[0])


def _hg(cos_t,g):
    return (1.-g*g)/(4.*pi*(1.+g*g-2.*g*cos_t)**1.5)


def _chapman_col(alt,r,mu,h_s,r_e):
    s_abs=np.abs(mu)
    x=2.*h_s*np.exp(-np.clip(alt,-5.,150.)/h_s)/(s_abs+np.sqrt(mu*mu+8.*h_s/(pi*r)))
    ht=r*np.sqrt(np.maximum(0.,1.-mu*mu))-r_e
    peak=np.sqrt(2.*pi*r*h_s)*np.exp(-np.clip(ht,-5.,150.)/h_s)
    return np.where(mu<0.,np.maximum(0.,2.*peak-x),x)


def _ozone_col(alt,r,mu,r_e):
    z0,sz=23.5,6.5
    ht=np.where(mu<0.,r*np.sqrt(np.maximum(0.,1.-mu*mu))-r_e,alt)
    sec=1./np.sqrt(mu*mu+np.maximum(0.,2.*(z0-alt)/r)+.0028)
    above=1./(1.+np.exp((alt-z0)/4.8))
    c_pos=sqrt(2.*pi)*sz*sec*above
    shell=np.exp(-.5*(np.maximum(0.,ht-z0)/sz)**2)
    c_neg=sqrt(2.*pi)*sz*(2.*np.sqrt(r/(2.*sz))*.48*shell)-.5*c_pos
    return np.where(mu<0.,np.maximum(c_pos,c_neg),c_pos)


def _dawn_lut_tile(sun_el_deg,h_obs_km,r_e,hs,phis):
    """20-band spectral spherical-shell radiative transfer over (h, azimuth_phi)."""
    nh,nphi=len(hs),len(phis)
    r_obs=r_e+h_obs_km
    dip_h=np.arccos(np.clip((r_e+hs)/r_obs,-1.,1.))
    se=radians(sun_el_deg)
    sv=np.array([cos(se),0.,sin(se)])
    h_grid,p_grid=np.meshgrid(dip_h,phis,indexing='ij')  # (nh, nphi)
    dx=np.cos(h_grid)*np.cos(p_grid)
    dy=np.cos(h_grid)*np.sin(p_grid)
    dz=-np.sin(h_grid)
    cos_t=np.clip(dx*sv[0]+dz*sv[2],-1.,1.)
    p_r=3./(16.*pi)*(1.+cos_t*cos_t)
    # Tighter physical forward-scattering aerosol aureole inside 3..6 deg
    p_m1=.68*_hg(cos_t,.90)+.32*_hg(cos_t,.56)
    p_m2=.76*_hg(cos_t,.88)+.24*_hg(cos_t,.52)

    r_top=r_e+72.
    b_vec=r_obs*dz
    disc_top=np.maximum(0.,b_vec*b_vec-(r_obs*r_obs-r_top*r_top))
    s_in=-b_vec-np.sqrt(disc_top)
    s_out_top=-b_vec+np.sqrt(disc_top)
    disc_e=b_vec*b_vec-(r_obs*r_obs-r_e*r_e)
    hit_e=disc_e>0.
    s_out=np.where(hit_e,-b_vec-np.sqrt(np.maximum(0.,disc_e)),s_out_top)

    nsteps=48
    ds=(s_out-s_in)/nsteps
    rad_spec=np.zeros((nh,nphi,len(_LAM)),np.float64)
    tau_view=np.zeros((nh,nphi,len(_LAM)),np.float64)
    for k in range(nsteps):
        s=s_in+(k+.5)*ds
        px,py,pz=s*dx,s*dy,r_obs+s*dz
        r=np.sqrt(px*px+py*py+pz*pz)
        alt=np.maximum(0.,r-r_e)
        dot_xs=px*sv[0]+pz*sv[2]
        mu_s=dot_xs/r
        h_tan=np.where(mu_s>=0.,alt,np.sqrt(np.maximum(0.,r*r-dot_xs*dot_xs))-r_e)
        # Tight physical solar disc penumbra + ~1.5 km refraction bend
        sun_vis=np.clip((h_tan+1.5)/3.8,0.,1.)
        sun_vis=sun_vis*sun_vis*(3.-2.*sun_vis)

        rho_r=np.exp(-alt/8.0)
        rho_m1=np.exp(-alt/1.85)
        rho_m2=np.exp(-.5*((alt-16.5)/4.4)**2)
        rho_o3=np.exp(-.5*((alt-23.5)/6.5)**2)

        d_r=(rho_r*ds)[:,:,None]*_SIG_R[None,None,:]
        d_m1=(rho_m1*ds)[:,:,None]*_SIG_M1[None,None,:]
        d_m2=(rho_m2*ds)[:,:,None]*_SIG_M2[None,None,:]
        d_o3=(rho_o3*ds)[:,:,None]*_SIG_O3[None,None,:]
        d_tau=d_r+1.12*(d_m1+d_m2)+d_o3

        c_r=_chapman_col(alt,r,mu_s,8.0,r_e)
        c_m1=_chapman_col(alt,r,mu_s,1.85,r_e)
        c_m2=_chapman_col(alt,r,mu_s,5.0,r_e)*.22*np.exp(-.5*(np.maximum(0.,h_tan-16.5)/5.0)**2)
        c_o3=_ozone_col(alt,r,mu_s,r_e)
        tau_s=(c_r[:,:,None]*_SIG_R+1.12*c_m1[:,:,None]*_SIG_M1
               +1.12*c_m2[:,:,None]*_SIG_M2+c_o3[:,:,None]*_SIG_O3)

        trans=np.exp(-tau_view-.5*d_tau-tau_s)*sun_vis[:,:,None]
        scat=d_r*(1.12*p_r[:,:,None])+d_m1*p_m1[:,:,None]+d_m2*p_m2[:,:,None]
        rad_spec+=trans*scat
        tau_view+=d_tau

    rgb=np.maximum(0.,np.einsum('ijL,cL->ijc',rad_spec,_W_RGB))
    # Localized orbital twilight crescent attenuation along the curved horizon:
    # unmistakable peak centered right on the rising Sun azimuth (phi=0..3.8 deg)
    # tapering cleanly toward BOTH the far left AND the right frame edge.
    phi_deg=np.degrees(phis)[None,:]  # (1, nphi)
    h_col=hs[:,None]                  # (nh, 1)
    w_low=np.clip((18.-h_col)/14.,0.,1.)
    az_warm=np.exp(-(phi_deg/13.5)**1.55)
    az_blue=np.exp(-(phi_deg/25.0)**1.30)
    sun_peak=.58+.82*np.exp(-(phi_deg/4.2)**2)
    az_env=(w_low*az_warm+(1.-w_low)*az_blue)*sun_peak
    rgb*=az_env[:,:,None]
    # Gentle grazing-edge glow only in the topmost ~5 km below solid limb near
    # sunrise azimuth; drops rapidly to velvety pitch-black night Earth below.
    below=np.maximum(0.,-hs)[:,None,None]
    limb_bleed=np.exp(-below/1.9)*(rgb[np.argmin(np.abs(hs-.5)):np.argmin(np.abs(hs-.5))+1,:,:]*.28)
    rgb=np.where((hs<0.)[:,None,None],limb_bleed,rgb)
    # Transpose to (nphi, nh, 3) so Blender U=impact height, V=azimuth
    return np.transpose(rgb,(1,0,2))


def dawn_atmosphere(scene,times,r_tan_km):
    """Replace EARTH_EMIT_Air with a 20-band spectral localized twilight crescent
    plus organic Pacific cumulonimbus cloud-top horizon silhouettes."""
    nh,nphi=256,80
    hs=np.linspace(-12.,64.,nh)
    phi_max_deg=40.
    s_phi=np.linspace(0.,1.,nphi)
    phis=np.radians(phi_max_deg*(s_phi*s_phi))
    # Three temporal epochs across D.Dawn (f1 pre-dawn, f107 mid-rise, f214 high)
    t_ep=[times[0][1],times[len(times)//2][1],times[-1][1]]
    tiles=[]
    for te in t_ep:
        tr=trace(te)
        tiles.append(_dawn_lut_tile(tr['sun_elevation_deg'],tr['altitude_m']*.001,r_tan_km,hs,phis))
    packed=np.concatenate(tiles,axis=0)  # (3*nphi, nh, 3)
    im=bpy.data.images.new('DAWN_SpectralLUT',width=nh,height=3*nphi,
                           alpha=False,float_buffer=True,is_data=True)
    rgba=np.ones((3*nphi,nh,4),np.float32)
    rgba[:,:,:3]=packed.astype(np.float32)
    im.pixels.foreach_set(rgba.ravel())
    im.update()
    im.pack()

    air_ob=scene.objects['EARTH_Atlas.Air']
    # Allow twilight crescent to reflect subtly in polished metal, never diffuse bounce
    air_ob.visible_diffuse=False
    air_ob.visible_shadow=False
    mat=bpy.data.materials['EARTH_EMIT_Air']
    mat.cycles.emission_sampling='NONE'
    g=Field(mat)
    g.n.clear()
    geo=g.node('NewGeometry')
    obj_info=g.node('ObjectInfo')
    # Vector from Earth centre to surface point (km)
    sub_p=g.node('VectorMath'); sub_p.operation='SUBTRACT'
    g.set(sub_p.inputs[0],geo.outputs['Position'])
    g.set(sub_p.inputs[1],obj_info.outputs['Location'])
    p_km=g.node('VectorMath'); p_km.operation='SCALE'
    g.set(p_km.inputs[0],sub_p.outputs['Vector'])
    p_km.inputs['Scale'].default_value=.001
    # Ray impact height h above oblate tangent radius (km)
    cr=g.node('VectorMath'); cr.operation='CROSS_PRODUCT'
    g.set(cr.inputs[0],p_km.outputs['Vector'])
    g.set(cr.inputs[1],geo.outputs['Incoming'])
    ln=g.node('VectorMath'); ln.operation='LENGTH'
    g.set(ln.inputs[0],cr.outputs['Vector'])
    h_node=g.node('Math','Impact height · km'); h_node.operation='SUBTRACT'
    g.set(h_node.inputs[0],ln.outputs['Value'])
    h_node.inputs[1].default_value=r_tan_km
    h=h_node.outputs[0]

    # Exact azimuthal angle phi along the Earth horizon from the rising Sun:
    # U = normalize(-EarthCenter) is spacecraft zenith; project D=-Incoming and SUN
    # onto the horizontal plane perpendicular to U.
    u_neg=g.node('VectorMath'); u_neg.operation='SCALE'
    g.set(u_neg.inputs[0],obj_info.outputs['Location'])
    u_neg.inputs['Scale'].default_value=-1.
    u_hat=g.node('VectorMath'); u_hat.operation='NORMALIZE'
    g.set(u_hat.inputs[0],u_neg.outputs['Vector'])

    d_ray=g.node('VectorMath'); d_ray.operation='SCALE'
    g.set(d_ray.inputs[0],geo.outputs['Incoming'])
    d_ray.inputs['Scale'].default_value=-1.

    def horiz_unit(vec_sock):
        dt=g.node('VectorMath'); dt.operation='DOT_PRODUCT'
        g.set(dt.inputs[0],vec_sock)
        g.set(dt.inputs[1],u_hat.outputs['Vector'])
        pr=g.node('VectorMath'); pr.operation='SCALE'
        g.set(pr.inputs[0],u_hat.outputs['Vector'])
        g.set(pr.inputs['Scale'],dt.outputs['Value'])
        sb=g.node('VectorMath'); sb.operation='SUBTRACT'
        g.set(sb.inputs[0],vec_sock)
        g.set(sb.inputs[1],pr.outputs['Vector'])
        nm=g.node('VectorMath'); nm.operation='NORMALIZE'
        g.set(nm.inputs[0],sb.outputs['Vector'])
        return nm.outputs['Vector']

    d_h=horiz_unit(d_ray.outputs['Vector'])
    s_vec=g.vec(float(SUN.x),float(SUN.y),float(SUN.z))
    s_h=horiz_unit(s_vec)
    c_phi=g.node('VectorMath'); c_phi.operation='DOT_PRODUCT'
    g.set(c_phi.inputs[0],d_h)
    g.set(c_phi.inputs[1],s_h)
    c_clamped=g.math('MINIMUM',1.,g.math('MAXIMUM',0.,c_phi.outputs['Value']))
    phi=g.math('ARCCOSINE',c_clamped)
    s_val=g.math('SQRT',g.math('MINIMUM',1.,g.math('MAXIMUM',0.,g.mul(phi,1./radians(phi_max_deg)))))

    # U coordinate along impact height h in [-12, 64] km
    u_map=g.node('MapRange')
    u_map.interpolation_type='LINEAR'
    u_map.clamp=True
    g.set(u_map.inputs[0],h)
    u_map.inputs[1].default_value=-12.
    u_map.inputs[2].default_value=64.
    u_map.inputs[3].default_value=.5/nh
    u_map.inputs[4].default_value=(nh-.5)/nh
    u_coord=u_map.outputs[0]

    def sample_tile(k):
        v_map=g.node('MapRange')
        v_map.interpolation_type='LINEAR'
        v_map.clamp=True
        g.set(v_map.inputs[0],s_val)
        v_map.inputs[1].default_value=0.
        v_map.inputs[2].default_value=1.
        v_map.inputs[3].default_value=(k*nphi+.5)/(3.*nphi)
        v_map.inputs[4].default_value=(k*nphi+nphi-.5)/(3.*nphi)
        tex=g.node('TexImage',f'Dawn LUT epoch {k}')
        tex.image=im
        tex.extension='EXTEND'
        tex.interpolation='Cubic'
        g.set(tex.inputs['Vector'],g.vec(u_coord,v_map.outputs[0],0.))
        return tex.outputs['Color']

    c0,c1,c2=sample_tile(0),sample_tile(1),sample_tile(2)
    f_start,f_mid,f_end=times[0][0],times[len(times)//2][0],times[-1][0]
    w01=g.envelope('Dawn phase 0..1',[(f_start,0.),(f_mid,1.),(f_end,1.)])
    w12=g.envelope('Dawn phase 1..2',[(f_start,0.),(f_mid,0.),(f_end,1.)])
    mix01=g.rgb(c0,c1,w01,'MIX')
    rad=g.rgb(mix01,c2,w12,'MIX')

    # Organic tropical Pacific cumulonimbus cloud-top silhouette relief (0..10 km)
    # evaluated at the ACTUAL ray tangent point (p_km - incoming * dot(p_km, incoming))
    # transformed into Earth object coordinates so storm towers sit cleanly on the
    # curved horizon 1746 km away and rotate smoothly with Earth.
    proj_t=g.node('VectorMath'); proj_t.operation='DOT_PRODUCT'
    g.set(proj_t.inputs[0],p_km.outputs['Vector'])
    g.set(proj_t.inputs[1],geo.outputs['Incoming'])
    inc_s=g.node('VectorMath'); inc_s.operation='SCALE'
    g.set(inc_s.inputs[0],geo.outputs['Incoming'])
    g.set(inc_s.inputs['Scale'],proj_t.outputs['Value'])
    t_vec=g.node('VectorMath'); t_vec.operation='SUBTRACT'
    g.set(t_vec.inputs[0],p_km.outputs['Vector'])
    g.set(t_vec.inputs[1],inc_s.outputs['Vector'])
    t_norm=g.node('VectorMath'); t_norm.operation='NORMALIZE'
    g.set(t_norm.inputs[0],t_vec.outputs['Vector'])
    t_obj=g.node('VectorTransform')
    t_obj.vector_type='NORMAL'
    t_obj.convert_from='WORLD'
    t_obj.convert_to='OBJECT'
    g.set(t_obj.inputs['Vector'],t_norm.outputs['Vector'])
    n_bank=g.node('TexNoise','Pacific storm banks')
    g.set(n_bank.inputs['Vector'],t_obj.outputs['Vector'])
    n_bank.inputs['Scale'].default_value=78.
    n_bank.inputs['Detail'].default_value=3.2
    n_bank.inputs['Roughness'].default_value=.58
    n_anvil=g.node('TexNoise','Cumulonimbus turrets')
    g.set(n_anvil.inputs['Vector'],t_obj.outputs['Vector'])
    n_anvil.inputs['Scale'].default_value=310.
    n_anvil.inputs['Detail'].default_value=4.2
    n_anvil.inputs['Roughness'].default_value=.64
    cloud_field=g.mad(n_bank.outputs['Fac'],.58,g.mul(n_anvil.outputs['Fac'],.42))
    # Most ocean horizon has 0.5..2.5 km marine deck; occasional 7..10.5 km storm anvils
    # Taper cloud ceiling down right inside the solar breach gap (phi < 2.2 deg)
    # so the refracted emerging solar sliver integrates smoothly into the crimson arc.
    clear_gap=g.remap(phi,radians(.8),radians(2.8),.18,1.,'Solar breach cloud clearance')
    h_cloud=g.mul(g.remap(cloud_field,.45,.75,0.4,10.5,'Cloud-top ceiling · km'),clear_gap)
    # Sharp dark silhouette behind towering Pacific storm clouds (breaks vector limb!)
    above_cloud=g.remap(g.math('SUBTRACT',h,h_cloud),-1.1,.8,.03,1.,'Cloud silhouette')
    # Fiery copper-amber forward-scattered rim on sunlit cloud crests near rising Sun
    crest_band=g.mul(g.remap(g.math('SUBTRACT',h,h_cloud),-0.9,0.2,0.,1.),
                     g.remap(g.math('SUBTRACT',h,h_cloud),0.2,1.6,1.,0.))
    near_sun=g.remap(phi,0.,radians(12.),1.,0.,'Cloud rim azimuth')
    rim_boost=g.mad(g.mul(crest_band,near_sun),.48,above_cloud)
    # Keep solid-Earth interior below h=0 velvety pitch-black
    above_limb=g.remap(h,-1.5,.5,0.,1.)
    front=g.math('SUBTRACT',1.,geo.outputs['Backfacing'])
    outer_fade=g.remap(h,42.,62.,1.,0.)
    vis_mask=g.mul(front,g.mul(outer_fade,g.mul(rim_boost,g.mad(above_limb,.72,.28))))

    # Dynamic pre-dawn -> sunrise brilliance ramp: strictly sub-white glowing
    # copper-amber & deep cobalt at f1..f49 (max < 225 sRGB), surging cleanly through f214.
    dawn_gain=g.envelope('Dawn brilliance',[(f_start,0.88),(49,1.82),(100,5.6),(155,7.4),(f_end,8.2)])
    em_gain=g.mul(vis_mask,dawn_gain)
    em_col=g.node('VectorMath'); em_col.operation='SCALE'
    g.set(em_col.inputs[0],rad)
    g.set(em_col.inputs['Scale'],em_gain)

    # 3D curved-horizon golden forward-scatter solar aureole (f95 -> f214 ONLY):
    # strictly 0.0 across pre-dawn f1..f95, then blooms smoothly ~3.5:1 ALONG
    # Earth's curved limb above h=0 in pure 32-bit float (zero straight streak
    # lifting off curved horizon, zero lower spill below dark Earth, zero banding).
    aur_ramp=g.envelope('Solar aureole ramp',[(f_start,0.),(95,0.),(140,.35),(180,.72),(f_end,1.05)])
    phi_n=g.math('DIVIDE',phi,radians(3.8))
    az_aur=g.math('EXPONENT',g.mul(g.mul(phi_n,phi_n),-1.))
    h_n=g.math('DIVIDE',g.math('SUBTRACT',h,10.),24.)
    h_aur=g.mul(g.math('EXPONENT',g.mul(g.mul(h_n,h_n),-1.)),
                g.mul(g.remap(h,-1.5,1.2,0.,1.),g.remap(h,44.,62.,1.,0.)))
    aur_w=g.mul(front,g.mul(aur_ramp,g.mul(az_aur,h_aur)))
    aur_col=g.node('VectorMath'); aur_col.operation='SCALE'
    aur_col.inputs[0].default_value=(1.0,.46,.12)
    g.set(aur_col.inputs['Scale'],aur_w)
    tot_col=g.node('VectorMath'); tot_col.operation='ADD'
    g.set(tot_col.inputs[0],em_col.outputs['Vector'])
    g.set(tot_col.inputs[1],aur_col.outputs['Vector'])

    em=g.node('Emission')
    g.set(em.inputs['Color'],tot_col.outputs['Vector'])
    em.inputs['Strength'].default_value=1.0

    # Atmospheric limb transmission: opaque near h=0, transparent high above
    t_limb=g.remap(h,-1.,14.,0.04,1.)
    trans=g.node('BsdfTransparent')
    g.set(trans.inputs['Color'],g.vec(t_limb,t_limb,t_limb))
    add=g.node('AddShader')
    g.set(add.inputs[0],em.outputs[0])
    g.set(add.inputs[1],trans.outputs[0])
    g.set(g.node('OutputMaterial').inputs[0],add.outputs[0])


def starfield_world(scene):
    """Inertial deep-space starfield for night-exposed D.Ignition (occluded by Earth)."""
    w=scene.world
    w.use_nodes=True
    nt=w.node_tree
    nt.nodes.clear()
    g=Field(w)
    tc=g.node('TexCoord').outputs['Generated']
    dir_n=g.node('VectorMath'); dir_n.operation='NORMALIZE'
    g.set(dir_n.inputs[0],tc)

    def tier(scale,rad,bright,thresh,seed_off):
        sh=g.node('VectorMath'); sh.operation='ADD'
        g.set(sh.inputs[0],dir_n.outputs['Vector'])
        sh.inputs[1].default_value=seed_off
        v=g.node('TexVoronoi')
        v.feature='F1'
        g.set(v.inputs['Vector'],sh.outputs['Vector'])
        v.inputs['Scale'].default_value=scale
        v.inputs['Randomness'].default_value=1.0
        # Hash cell color to filter star density & assign realistic B-V tint
        sep=g.node('SeparateXYZ')
        g.set(sep.inputs[0],v.outputs['Color'])
        keep=g.math('GREATER_THAN',sep.outputs[0],thresh)
        # Sharp circular pinpoint PSF
        d=v.outputs['Distance']
        psf=g.remap(d,0.,rad,1.,0.)
        psf=g.mul(psf,psf)
        mag=g.math('POWER',g.math('MAXIMUM',.05,sep.outputs[1]),2.2)
        strength=g.mul(keep,g.mul(psf,g.mul(mag,bright)))
        # Realistic B-V stellar tint: blue-white (0.76,0.86,1.0) to warm gold (1.0,0.84,0.64)
        col=g.rgb((.76,.86,1.,1.),(1.,.85,.66,1.),sep.outputs[2],'MIX')
        sc=g.node('VectorMath'); sc.operation='SCALE'
        g.set(sc.inputs[0],col)
        g.set(sc.inputs['Scale'],strength)
        return sc.outputs['Vector']

    # Three restrained archival magnitude tiers (~mag 1..3.8, subtle & sparse)
    s1=tier(26.,.048,1.55,.88,(1.3,-2.1,.7))
    s2=tier(78.,.072,.48,.79,(-3.7,4.2,1.9))
    s3=tier(165.,.095,.14,.70,(5.1,1.4,-6.3))
    a12=g.node('VectorMath'); a12.operation='ADD'
    g.set(a12.inputs[0],s1); g.set(a12.inputs[1],s2)
    a123=g.node('VectorMath'); a123.operation='ADD'
    g.set(a123.inputs[0],a12.outputs['Vector']); g.set(a123.inputs[1],s3)

    lp=g.node('LightPath')
    bg=g.node('Background')
    g.set(bg.inputs['Color'],a123.outputs['Vector'])
    g.set(bg.inputs['Strength'],lp.outputs['Is Camera Ray'])
    out=g.node('OutputWorld')
    g.set(out.inputs['Surface'],bg.outputs['Background'])
    w.cycles.sampling_method='NONE'


def black_world(scene):
    """Remove duplicate legacy World Sun/halo so D.Dawn has one physical Sun."""
    w=scene.world
    w.use_nodes=True
    nt=w.node_tree
    nt.nodes.clear()
    bg=nt.nodes.new('ShaderNodeBackground')
    bg.inputs['Color'].default_value=(0.,0.,0.,1.)
    bg.inputs['Strength'].default_value=0.
    out=nt.nodes.new('ShaderNodeOutputWorld')
    nt.links.new(bg.outputs[0],out.inputs[0])
    w.cycles.sampling_method='NONE'


def fix_print(scene,key):
    """Dial back the inherited 50x near-black print lift to natural cinema contrast
    (<=2.3x at black, neutral-cool shadow toe) and add subtle film-base grain in vacuum."""
    if not scene.use_nodes or not scene.node_tree:return
    nt=scene.node_tree
    ns=nt.nodes
    if 'FILM_stock_Toe' in ns:
        ns['FILM_stock_Toe'].inputs[1].default_value=.0055 if key=='D.S1' else .020
    if 'FILM_stock_Speed' in ns:
        ns['FILM_stock_Speed'].inputs[0].default_value=.016 if key=='D.Ignition' else (.019 if key=='D.S1' else .022)
    if 'FILM_stock_Return' in ns:
        ns['FILM_stock_Return'].inputs[2].default_value=(.98,1.00,1.04,1.)
    if 'FILM_stock_Flank' in ns:
        ns['FILM_stock_Flank'].inputs[1].default_value=.050
    if 'FILM_stock_Correction' in ns:
        ns['FILM_stock_Correction'].inputs[0].default_value=.008
    if 'FILM_stock_Silver' in ns:
        ns['FILM_stock_Silver'].inputs[2].default_value=(.08,.14,.22,1.)
    if 'FILM_stock_Print' in ns:
        ns['FILM_stock_Print'].inputs[2].default_value=(1.,1.,1.,1.)
    if 'FILM_stock_Shoulder' in ns:
        ns['FILM_stock_Shoulder'].inputs[1].default_value=-.18 if key=='D.Dawn' else (-.22 if key=='D.Ignition' else -.26)
    # Add tiny physical film-base grain pedestal in vacuum black (~sRGB 3..6)
    # since FILM_lens_grain multiplies the image (leaving pure 0 grainless).
    grain=ns.get('FILM_lens_grain')
    noise_one=ns.get('FILM_lens_noise_one')
    if grain and noise_one and 'TLI_base_grain' not in ns:
        ped=.00009 if key=='D.Ignition' else .00022
        base_n=nt.nodes.new('CompositorNodeMixRGB')
        base_n.name=base_n.label='TLI_base_grain'
        base_n.blend_type='MULTIPLY'
        base_n.inputs[0].default_value=1.
        base_n.inputs[2].default_value=(ped,ped,ped*1.04,1.)
        nt.links.new(noise_one.outputs[0],base_n.inputs[1])
        add_n=nt.nodes.new('CompositorNodeMixRGB')
        add_n.name=add_n.label='TLI_base_grain_add'
        add_n.blend_type='ADD'
        add_n.inputs[0].default_value=1.
        targets=[l.to_socket for l in grain.outputs[0].links]
        nt.links.new(grain.outputs[0],add_n.inputs[1])
        nt.links.new(base_n.outputs[0],add_n.inputs[2])
        for t in targets:
            nt.links.new(add_n.outputs[0],t)


def dawn_compositor(scene):
    """Multi-layer vintage 16mm/70mm optical sunrise glare tapped from unclamped
    HDR linear Render Layers BEFORE FILM_stock_Shoulder compresses highlights."""
    nt=scene.node_tree
    ns=nt.nodes
    hdr_src=ns['FILM_grade_out'].outputs[0] if 'FILM_grade_out' in ns else ns['Render Layers'].outputs['Image']
    halo=ns['FILM_lens_halation']
    halo.inputs['Threshold'].default_value=1.25
    halo.inputs['Strength'].default_value=.13
    halo.inputs['Size'].default_value=.45

    def make_glare(name,gtype,thresh,strength,size=.6,streaks=8,angle=0.,iters=3,fade=.87,cmod=.18,tint=(1.,1.,1.,1.)):
        g=nt.nodes.new('CompositorNodeGlare')
        g.name=g.label=name
        g.glare_type=gtype
        g.quality='HIGH'
        g.inputs['Threshold'].default_value=thresh
        g.inputs['Clamp'].default_value=False
        g.inputs['Strength'].default_value=strength
        if 'Size' in g.inputs:g.inputs['Size'].default_value=size
        if 'Smoothness' in g.inputs:g.inputs['Smoothness'].default_value=.35
        if 'Tint' in g.inputs:g.inputs['Tint'].default_value=tint
        if 'Streaks' in g.inputs:g.inputs['Streaks'].default_value=streaks
        if 'Streaks Angle' in g.inputs:g.inputs['Streaks Angle'].default_value=angle
        if 'Iterations' in g.inputs:g.inputs['Iterations'].default_value=iters
        if 'Fade' in g.inputs:g.inputs['Fade'].default_value=fade
        if 'Color Modulation' in g.inputs:g.inputs['Color Modulation'].default_value=cmod
        nt.links.new(hdr_src,g.inputs['Image'])
        return g.outputs['Glare']

    # Silky-smooth curved-horizon sky/Earth mask (128x128 float32, scaled to
    # RENDER_SIZE so proofs and 4K match identically): 1.0 above Earth's curved
    # limb, tapering smoothly to 0.16 below solid dark Earth so optical bloom
    # crowns sky-ward & along the limb without hanging as a round ball below it.
    mw,mh=128,128
    xs=np.linspace(0.,1.,mw,dtype=np.float32)[None,:]
    ys=np.linspace(0.,1.,mh,dtype=np.float32)[:,None]
    y_limb=-.105*xs*xs-.064*xs+.452
    sky_t=np.clip((ys-(y_limb-.040))/.065,0.,1.)
    sky_t=sky_t*sky_t*(3.-2.*sky_t)
    w_mask=(.16+.84*sky_t).astype(np.float32)
    v_mask=(.28+.72*sky_t).astype(np.float32)
    def make_mask_node(name,arr):
        im=bpy.data.images.new(name,width=mw,height=mh,alpha=False,float_buffer=True,is_data=True)
        rgba=np.ones((mh,mw,4),np.float32)
        rgba[:,:,0]=arr; rgba[:,:,1]=arr; rgba[:,:,2]=arr
        im.pixels.foreach_set(rgba.ravel())
        im.update(); im.pack()
        img_n=nt.nodes.new('CompositorNodeImage')
        img_n.name=img_n.label=name
        img_n.image=im
        sc_n=nt.nodes.new('CompositorNodeScale')
        sc_n.name=sc_n.label=name+'_scale'
        sc_n.space='RENDER_SIZE'
        sc_n.frame_method='STRETCH'
        nt.links.new(img_n.outputs['Image'],sc_n.inputs['Image'])
        return sc_n.outputs[0]

    m_wings=make_mask_node('DAWN_wings_hmask',w_mask)
    m_veil=make_mask_node('DAWN_veil_hmask',v_mask)

    def mul_rgb(name,a,b):
        m=nt.nodes.new('CompositorNodeMixRGB')
        m.name=m.label=name
        m.blend_type='MULTIPLY'
        m.inputs[0].default_value=1.
        nt.links.new(a,m.inputs[1])
        nt.links.new(b,m.inputs[2])
        return m.outputs[0]

    # Pure silky multi-scale FOG_GLOW (zero Rotate/Blur/STREAKS -> zero banding):
    # 1) Tight incandescent solar core cleanly crossing the limb edge
    g_core=make_glare('DAWN_glare_core','FOG_GLOW',thresh=6.5,strength=.45,size=.20,
                      tint=(1.,.93,.80,1.))
    # 2) Warm golden optical bloom attenuated ~84% below Earth's dark solid limb
    #    (pairs with 3D 3.5:1 curved-limb golden aureole -> stretched & sky-biased)
    g_wraw=make_glare('DAWN_glare_wings','FOG_GLOW',thresh=8.5,strength=.34,size=.46,
                      tint=(1.,.74,.36,1.))
    g_wings=mul_rgb('DAWN_wings_masked',g_wraw,m_wings)
    # 3) Broad coated-glass veiling glare washing subtly into surrounding black sky
    g_vraw=make_glare('DAWN_glare_veil','FOG_GLOW',thresh=13.0,strength=.16,size=.96,
                      tint=(1.,.80,.54,1.))
    g_veil=mul_rgb('DAWN_veil_masked',g_vraw,m_veil)

    def add_rgb(name,a,b):
        m=nt.nodes.new('CompositorNodeMixRGB')
        m.name=m.label=name
        m.blend_type='ADD'
        m.inputs[0].default_value=1.
        nt.links.new(a,m.inputs[1])
        nt.links.new(b,m.inputs[2])
        return m.outputs[0]

    s1=add_rgb('DAWN_glare_sum1',g_core,g_wings)
    glare_all=add_rgb('DAWN_glare_all',s1,g_veil)

    # Inject optical sunrise flare after FILM_lens_halation (into vignette -> grain)
    targets=[l.to_socket for l in halo.outputs[0].links]
    merged=add_rgb('DAWN_glare_merge',halo.outputs[0],glare_all)
    for t in targets:
        nt.links.new(merged,t)


def nightglow(scene,r_tan_km):
    # Physically calibrated 557.7 nm OI oxygen airglow layer (86..95 km altitude,
    # ~25-30 px crisp top edge + delicate soft lower skirt) + trace 589 nm Na band.
    globe=scene.objects['EARTH_Atlas.Surface']
    layer=globe.copy()
    layer.data=globe.data.copy()
    layer.name='Nightglow · 90 km'
    scene.collection.objects.link(layer)
    # Camera-only airglow shell: never bounce green skylight onto Earth clouds or S-IVB.
    for k in ('diffuse','glossy','shadow','transmission','volume_scatter'):
        setattr(layer,'visible_'+k,False)
    r_shell_km=r_tan_km+118.
    layer.scale*=r_shell_km/r_tan_km
    sub=layer.modifiers.new('SmoothLimb','SUBSURF')
    sub.levels=1
    sub.render_levels=1
    layer.data.materials.clear()
    m=bpy.data.materials.new('Nightglow, oxygen and sodium')
    layer.data.materials.append(m)
    m.use_nodes=True
    m.cycles.emission_sampling='NONE'
    g=Field(m)
    g.n.clear()
    geo=g.node('NewGeometry')
    dot=g.node('VectorMath')
    dot.operation='DOT_PRODUCT'
    g.set(dot.inputs[0],geo.outputs['Incoming'])
    g.set(dot.inputs[1],geo.outputs['Normal'])
    mu=dot.outputs['Value']
    sin2=g.math('MAXIMUM',0.,g.mad(mu,g.mul(mu,-1.),1.))
    b2=g.mul(sin2,r_shell_km*r_shell_km)
    b_km=g.math('SQRT',b2)
    def shell_chord(r1,r2):
        s2=g.math('SQRT',g.math('MAXIMUM',0.,g.math('SUBTRACT',r2*r2,b2)))
        s1=g.math('SQRT',g.math('MAXIMUM',0.,g.math('SUBTRACT',r1*r1,b2)))
        return g.math('DIVIDE',g.math('SUBTRACT',s2,s1),r2-r1)
    # Thin ~8.0 km Chapman peak (87.5..95.5 km) + trace 589 nm Na lower edge
    r1_oi,r2_oi=r_tan_km+87.5,r_tan_km+95.5
    r1_na,r2_na=r_tan_km+83.5,r_tan_km+89.0
    f_oi=shell_chord(r1_oi,r2_oi)
    f_na=shell_chord(r1_na,r2_na)
    # Soft lower atmospheric skirt (22..30% of peak between 55..87 km, falling
    # smoothly to near zero below solid Earth limb so Earth's black edge reads cleanly).
    skirt=g.remap(b_km,r_tan_km+6.,r_tan_km+86.,0.025,0.30,'Airglow lower skirt')
    peak_w=g.remap(b_km,r_tan_km+83.,r_tan_km+90.,0.,1.,'Chapman peak weight')
    att=g.mad(peak_w,g.math('SUBTRACT',1.,skirt),skirt)
    # Subtle natural horizontal airglow wave variation (gravity waves ~350 km)
    tc=g.node('TexCoord').outputs['Object']
    wv=g.node('TexNoise','Airglow gravity waves')
    g.set(wv.inputs['Vector'],tc)
    wv.inputs['Scale'].default_value=16.
    wv.inputs['Detail'].default_value=2.0
    wave_mod=g.remap(wv.outputs['Fac'],.25,.75,.78,1.22)
    # Restrained photographic 557.7 nm exposure (peaks gently ~sRGB 24..34 so the
    # eye finds the spacecraft and J-2 engine first, never a neon laser beam).
    base_oi=g.mul(g.mul(g.mul(f_oi,att),wave_mod),.000125)
    base_na=g.mul(g.mul(f_na,att),.000011)
    # Authentic 557.7 nm yellow-green OI emission (linear ~0.42, 1.0, 0.16)
    r_ch=g.mad(base_oi,.42,g.mul(base_na,1.00))
    g_ch=g.mad(base_oi,1.00,g.mul(base_na,.65))
    b_ch=g.mad(base_oi,.16,g.mul(base_na,.10))
    emission=g.node('Emission')
    g.set(emission.inputs[0],g.vec(r_ch,g_ch,b_ch))
    emission.inputs[1].default_value=1.0
    add=g.node('AddShader')
    g.set(add.inputs[0],emission.outputs[0])
    g.set(add.inputs[1],g.node('BsdfTransparent').outputs[0])
    g.set(g.node('OutputMaterial').inputs[0],add.outputs[0])


def tune_day_earth(scene,key):
    """Fix twilight plateau in D.S1 and sharpen limb/clouds in D.Parking."""
    # Patch packed EARTH_Scattering coefficients LUT so night/twilight side
    # (solar < 0) drops steeply (~0.35 decades/deg) instead of glowing flat navy.
    lut=bpy.data.images.get('EARTH_Scattering coefficients')
    if lut is not None:
        w,h=lut.size
        buf=np.empty(w*h*4,np.float32)
        lut.pixels.foreach_get(buf)
        arr=buf.reshape(h,w,4)
        ne=h//4
        sun_rows=np.linspace(-.24,1.,ne)
        # Below solar = -1.5 deg (true night side past terminator), steepen physical
        # twilight falloff while preserving smooth, continuous sunlit aerial
        # perspective over the sunlit Pacific disc (h < 0, solar >= 0) so D.S1
        # never develops an unphysical black band between the sunlit limb and
        # the sunlit lower-right clouds.
        sun_deg=np.degrees(np.arcsin(np.clip(sun_rows,-1.,1.)))
        att=np.where(sun_deg<-1.5,np.power(10.,-.34*np.maximum(0.,-1.5-sun_deg)),1.)
        disc_boost=np.ones((ne,w),np.float32)
        if key=='D.S1':
            # Continuous sunlit Rayleigh aerial perspective across the sunlit
            # Pacific ocean disc (cols 0..255 are h < 0) so the ocean holds rich
            # deep Apollo navy bridging smoothly from the crisp blue limb to the
            # sunlit lower-right clouds with ZERO black trough, while vacuum space
            # above the limb remains pitch black.
            sun_w=np.clip((sun_deg+1.5)/4.0,0.,1.)[:,None]
            disc_x=np.linspace(0.,1.,256)[None,:]
            disc_boost[:,:256]=1.+sun_w*(3.4+2.2*disc_x)
        for tile in range(4):
            arr[tile*ne:(tile+1)*ne,:,:3]*=(att[:,None]*disc_boost)[:,:,None]
        lut.pixels.foreach_set(arr.ravel())
        lut.update()
        lut.pack()

    air=bpy.data.materials.get('EARTH_EMIT_Air')
    if air and air.use_nodes and key=='D.Parking':
        # Tighten outer limb glow from broad 140 px haze to crisp ~78 px orbital rim
        for n in air.node_tree.nodes:
            if n.type=='MAP_RANGE' and abs(n.inputs[1].default_value-25.)<.5 and abs(n.inputs[2].default_value-56.)<.5:
                n.inputs[1].default_value=12.
                n.inputs[2].default_value=34.
    # Calibrate sunlit Pacific ocean navy in D.Parking (deeper navy) and D.S1
    # (continuous sunlit cobalt-navy ocean bridging limb to lower-right clouds).
    geo=bpy.data.materials.get('EARTH_Atlas.Geography')
    if geo and geo.use_nodes and key in ('D.Parking','D.S1'):
        for n in geo.node_tree.nodes:
            if n.type=='MIX_RGB' and n.blend_type=='MIX':
                c1=n.inputs['Color1'].default_value
                if abs(c1[0]-.0022)<.001 and abs(c1[2]-.020)<.004:
                    if key=='D.Parking':
                        n.inputs['Color1'].default_value=(.0007,.0030,.0108,1.)
                    else:
                        n.inputs['Color1'].default_value=(.0055,.0195,.0460,1.)
    cloud=bpy.data.materials.get('EARTH_Atlas.Cloud veil')
    if cloud and cloud.use_nodes and key=='D.Parking':
        nt=cloud.node_tree
        for n in nt.nodes:
            if n.type=='TEX_NOISE' and n.label.startswith('Cloud turrets'):
                n.inputs['Scale'].default_value=3200.
                n.inputs['Detail'].default_value=4.5
                n.inputs['Roughness'].default_value=.62
            elif n.type=='TEX_NOISE' and n.label.startswith('Cumulus banks'):
                n.inputs['Scale'].default_value=780.
                n.inputs['Detail'].default_value=3.8
            elif n.type=='BUMP':
                n.inputs['Strength'].default_value=.82
            elif n.type=='MIX_RGB' and n.blend_type=='MIX':
                c2=n.inputs['Color2'].default_value
                if abs(c2[0]-.279)<.02 and abs(c2[2]-.356)<.02:
                    n.inputs['Color2'].default_value=(.66,.70,.75,1.)
                    n.inputs['Color1'].default_value=(.07,.10,.16,1.)


def power(t):
    return ramp(t,1)


def mainstage(scene,times,power=power,start=9856.20,key=None):
    # Only the physical J-2 channels use this clock. Prevent an accidental
    # replay of the close-up's shutdown at second 1.5 of the new camera.
    for ob in scene.objects:
        if ob.name.startswith('LIFE_Free.J2.'):
            ob.animation_data_clear()
            ob.hide_render=False
            if key=='D.Ignition' and 'BounceHalo' in ob.name:
                # Diffuse-only aft-bay bounce in D.Ignition so metallic powerhead
                # foil never outshines the incandescent J-2 throat core.
                ob.visible_glossy=False
    for m in bpy.data.materials:
        if not m.name.startswith(('LIFE_EMIT_J2.','JET_EMIT_Thrust chamber')):continue
        chamber=m.name.startswith('JET_')
        is_bounce='BounceHalo' in m.name
        is_fan='ExpansionFan' in m.name
        is_bell=(chamber or 'Hydrogen' in m.name)
        for fc in curves(m.node_tree):
            p=fc.data_path
            glow='nodes["Emission"].inputs[1]' in p
            metal='nodes["Principled BSDF"].inputs[28]' in p
            if 'Vector Math' in p:continue
            if 'nodes["Value"]' in p and not chamber:
                set_curve(fc,[(0.,0.),(220.,0.)])
                continue
            run=[]
            for f,t in times:
                # Interpolate a small variation in brightness. Neither
                # shock diamonds nor a coloured oxygen-rich Mach cone.
                level=fc.evaluate(14.+12.*sin(.081*f))
                if glow:
                    # In D.Dawn, modulate the J-2 nozzle interior & aft bounce
                    # gently downward as blinding orbital sunrise takes over.
                    # In D.Ignition, establish crisp documentary exposure hierarchy:
                    # incandescent throat > translucent proximal plume > moody aft bay.
                    if key=='D.Dawn':
                        dawn_dim=1.-.45*ease((t-10108.)/9.)
                        sc=(.55 if is_bounce else (.40 if is_bell else 1.))*dawn_dim
                    elif key=='D.Ignition':
                        sc=.26 if is_bounce else (3.4 if is_bell else (1.70 if is_fan else 1.))
                    else:
                        sc=1.
                    level*=power(t)*(.984+.016*sin(.34*f))*sc
                if metal:level*=ease((t-(start+.11))/3.8)
                run.append((f,level))
            set_curve(fc,run)
    gas=scene.objects['S1_Gas'].data
    gas.animation_data_clear()
    if key in ('D.Ignition','D.Dawn'):
        # Baked S1_Gas has shadow_soft_size=0.59 m, which pokes outside the
        # 0.21 m J-2 throat wall at z=+1.96 m and leaks light onto the exterior
        # powerhead foil! Shrink to 0.14 m so 100% stays strictly inside the throat.
        gas.shadow_soft_size=.14
    for f,t in times:
        if key=='D.Dawn':
            gas.energy=(1.25-.65*ease((t-10108.)/9.))*power(t)
        elif key=='D.Ignition':
            # S1_Gas sits deep in the J-2 throat (z=+1.96 m): crisp incandescent
            # near-white throat core fading naturally by 1/r^2 to dark brushed exit lip.
            gas.energy=72.0*power(t)
        else:
            gas.energy=4.55*power(t)
        gas.keyframe_insert('energy',frame=f)
    smooth(gas)
    for label in ('S1_Sea','S1_Skirt'):scene.objects[label].data.energy=0.
    # J-2 injector and lip respond to pressure. Use loaded metal at
    # sunrise and follow the ramp in the dark, with no early coast event.
    seen=set()
    for ob in scene.objects:
        if not ob.name.startswith('JET_'):continue
        for block in (ob,getattr(ob.data,'shape_keys',None)):
            for fc in curves(block):
                if fc in seen:continue
                seen.add(fc)
                if fc.data_path in ('delta_location','delta_rotation_euler') or 'key_blocks' in fc.data_path:
                    set_curve(fc,[(f,fc.evaluate(9.+5.*sin(.071*f))*power(t)) for f,t in times])


def spill(scene,rig,key,times,power=power):
    # Physically grounded Earthshine on the +X (Earth-facing) side:
    # - D.Parking (sun_el +63.8 deg): neutral-cool daylight cloud/ocean bounce (~2 stops under key)
    # - D.Ignition (eclipse, -34 deg): minimal starlight/airglow return only (no fake cyan flood)
    # - D.Dawn (night side + distant twilight crescent): stark deep-space night contrast with
    #   only subtle grazing twilight return as sunrise intensifies.
    d=bpy.data.lights.new('Pacific sky return','AREA')
    d.shape='RECTANGLE'
    d.size=75.
    d.size_y=112.
    d.use_custom_distance=True
    d.cutoff_distance=166.
    lamp=link(scene,d.name,d)
    lamp.parent=rig
    lamp.visible_camera=False
    lamp.location=(34.,-26.,-4.) if key=='D.Ignition' else ((38.,-20.,-10.) if key=='D.Dawn' else (52.,-4.2,-10. if key=='D.Parking' else -12.0))
    aim=V((0,0,-8.)) if key=='D.Ignition' else (V((0,0,-12.)) if key=='D.Dawn' else V((0,0,-9.)))
    lamp.rotation_euler=(aim-lamp.location).to_track_quat('-Z','Y').to_euler()
    if key=='D.Parking':
        # 191 km above bright sunlit Pacific clouds: ~2 stops under solar key
        d.color=(.80,.87,.96)
        d.energy=580.
        return
    elif key=='D.Dawn':
        # Subtle grazing twilight-limb rim along the Earthward S-IVB cylinder
        # so the stage body connects subtly to the aft bay across f1..f214.
        d.color=(.56,.68,.88)
        for f,t in times:
            d.energy=105.+75.*ease((t-10105.)/12.)
            d.keyframe_insert('energy',frame=f)
        smooth(d)
    elif key=='D.Ignition':
        # Deep eclipse (D.Ignition): soft diffuse-only airglow/moonlit sky return
        # illuminating the S-IVB barrel and outer bell silhouette legibly at both
        # f78 & f156 without casting competing specular glints on J-2 powerhead foil.
        d.color=(.60,.72,.88)
        d.energy=880.
        lamp.visible_glossy=False
    else:
        # Boost shots (D.Stage / D.Aft) preserve original spill contract
        d.color=(.418,.634,1.)
        d.energy=71.
    # RP-1 exhaust and the faint H2 return have very different colour
    # and opacity. Keep J-2 scattered return very restrained in D.Ignition &
    # D.Dawn so it never floodlights the concave J-2 nozzle mouth evenly from
    # outside (letting deep-throat S1_Gas + carbon-film exit darkening read).
    d=bpy.data.lights.new('J-2 scattered return','POINT')
    d.shadow_soft_size=1.65 if key=='D.Ignition' else 1.35
    d.color=(.58,.76,1.)
    lamp=link(scene,d.name,d)
    lamp.parent=rig
    lamp.location=(0.,0.,LIP-2.4)
    lamp.visible_camera=False
    if key=='D.Ignition':
        lamp.visible_glossy=False
    for f,t in times:
        base_j2=30. if key=='D.Aft' else (1.8 if key=='D.Ignition' else 1.4)
        d.energy=base_j2*power(t)
        d.keyframe_insert('energy',frame=f)
    smooth(d)
    if key=='D.Ignition':
        # Subtle plume-colored grazing rim light on the camera-side exterior
        # of the metallic J-2 bell cone so the bell visibly joins the powerhead
        # and aft stage at both f78 & f156 (no floating black gap) while staying
        # far below throat luminance and never blowing out exterior foil.
        rd=bpy.data.lights.new('J-2 bell exterior rim','AREA')
        rd.shape='DISK'
        rd.size=2.6
        rd.use_custom_distance=True
        rd.cutoff_distance=7.2
        rd.color=(.56,.74,1.)
        rd.cycles.max_bounces=1
        rlamp=link(scene,rd.name,rd)
        rlamp.parent=rig
        rlamp.location=(-1.8,-2.8,LIP-.9)
        rlamp.rotation_euler=(V((0.,0.,LIP+1.9))-rlamp.location).to_track_quat('-Z','Y').to_euler()
        rlamp.visible_camera=False
        for f,t in times:
            rd.energy=5.8*(.55+.45*power(t))
            rd.keyframe_insert('energy',frame=f)
        smooth(rd)
    # Fallback aft-bay bounce ONLY if sivb_detail's LIFE_Free.J2.BounceHalo is absent
    # (prevents double-counting / bright floodlit aft bay in D.Dawn & D.Ignition).
    if key in ('D.Ignition','D.Dawn') and 'LIFE_Free.J2.BounceHalo' not in scene.objects:
        ad=bpy.data.lights.new('J-2 aft bay return','AREA')
        ad.shape='DISK'
        ad.size=3.2
        ad.use_custom_distance=True
        ad.cutoff_distance=11.
        ad.color=(.58,.74,1.)
        ad.cycles.max_bounces=1
        alamp=link(scene,ad.name,ad)
        alamp.parent=rig
        alamp.location=(0.,0.,LIP-.45)
        alamp.rotation_euler=(pi,0.,0.)
        alamp.visible_camera=False
        for f,t in times:
            ad.energy=(4.8 if key=='D.Ignition' else 3.0)*power(t)
            ad.keyframe_insert('energy',frame=f)
        smooth(ad)


def expanding_gas(scene,times,power=power,brightness=.008):
    # shot_s1.veil trimmed the free jet at 1.56 and 1.94 m to keep
    # polygons out of the lens. The trailing camera can see farther.
    # Continue region_life.hydrogen's radial fit and integrate the
    # faint tail in space. Model a transparent, expanding gas. Density
    # falls with inverse area and the collisional term with density^2.
    # The coefficients are optical estimates, not thermochemistry.
    mesh=bpy.data.meshes.new('S-IVB near field')
    n=72
    mesh.from_pydata([(radius*cos(2*pi*j/n),radius*sin(2*pi*j/n),-z)
                      for z,radius in ((.06,2.11),(6.7,8.42)) for j in range(n)],[],
                     [(i,n+i,n+(i+1)%n,(i+1)%n) for i in range(n)]+
                     [tuple(range(n)),tuple(range(2*n-1,n-1,-1))])
    mesh.update()
    plume=link(scene,'S-IVB · free expansion',mesh)
    plume.parent=scene.objects['JET_J2.1']
    m=bpy.data.materials.new('Low density hydrogen products')
    m.use_nodes=True
    m.cycles.volume_step_rate=.74
    m.cycles.emission_sampling='NONE'
    mesh.materials.append(m)
    g=Field(m)
    g.n.clear()
    sep=g.node('SeparateXYZ')
    g.set(sep.inputs[0],g.node('TexCoord').outputs['Object'])
    x,y,z=sep.outputs
    z=g.mul(z,-1.)
    q=g.envelope('Pressure envelope',[(f,power(t)**2) for f,t in times])
    d=g.envelope('At lip',[(f,-.59*f) for f,t in times])
    radius=g.mad(z,.19,g.mad(g.math('POWER',z,1.52),.197,.932))
    cross=g.math('DIVIDE',g.mad(x,x,g.mul(y,y)),g.mul(radius,radius))
    field=g.noise(g.vec(g.mul(x,2.81),g.mul(y,2.81),g.mad(z,.227,d)),2.31)
    radial=g.mul(g.math('EXPONENT',g.mul(cross,-2.62)),g.remap(cross,.43,1.8,1.,0.))
    margin=g.mul(g.remap(z,.08,.89,0.,1.),g.remap(z,3.25,5.65,1.,0.))
    ripple=g.mad(field,1.21,.396)
    if brightness>.012:
        # At the shallow viewing angle a ray passes tangentially
        # through the lip sheet. Keep a fading inner core, stretch
        # variation along the diverging streamlines. No Mach discs.
        a=g.math('DIVIDE',x,radius)
        b=g.math('DIVIDE',y,radius)
        vein=g.noise(g.vec(g.mul(a,8.3),g.mul(b,8.3),g.mad(z,.31,d)),2.55)
        ripple=g.mul(ripple,g.mad(vein,1.62,.143))
        core=g.math('EXPONENT',g.mul(cross,-8.2))
        radial=g.mul(radial,g.mad(core,1.39,.29))
    strength=g.mul(g.mul(g.mul(margin,radial),g.math('POWER',radius,-4.)),g.mul(ripple,q))
    em=g.node('Emission')
    em.inputs[0].default_value=(.444,.652,1.,1.)
    g.set(em.inputs[1],g.mul(strength,brightness))
    g.set(g.node('OutputMaterial').inputs['Volume'],em.outputs[0])
    return plume


def camera(scene,key,times):
    cam=scene.camera
    setup(cam)
    cam.data.clip_start=.075
    n=SCHEDULE[key][0]
    for f,t in times:
        u=(f-1)/(n-1.)
        if key=='D.Parking':
            eye=V((-10.88+.82*u,-54.72+.44*u,3.44-3.11*u))
            target=V((1.,0.,-7.28))
            lens=40.1+2.24*u
            angle=-10.+.84*u
        elif key=='D.Ignition':
            # Trailing view, in eclipse. Let the faint airglow paint an
            # arc past the silver rim. Keep the vehicle in the foreground.
            eye=V((-2.97+.22*u,-7.68-.39*u,-31.1+1.03*u))
            target=V((.19,.66,LIP+1.87-.78*u))
            lens=25.7+.95*u
            angle=-8.
        else:
            # Looking almost up-Sun, through the earthward flank of the
            # vehicle. The apparent motion is mostly orbital motion, not
            # camera travel. Keep the 0.525 degree disc off the optical axis.
            eye=V((-16.1-.72*u,-12.94+.66*u,-70.6+2.41*u))
            target=V((2.21,.89-2.05*u,-9.86+1.21*u))
            lens=53.1-1.45*u
            angle=5.
        ray=(target-eye).normalized()
        right=ray.cross(V((-1.,0.,0.))).normalized()
        up=right.cross(ray)
        cam.location=eye
        cam.keyframe_insert('location',frame=f)
        keyq(cam,f,Matrix((right,up,-ray)).transposed().to_quaternion()@Q(Z,radians(angle)))
        cam.data.lens=lens
        cam.data.keyframe_insert('lens',frame=f)
        cam.data.dof.focus_distance=(target-eye).length
        cam.data.dof.keyframe_insert('focus_distance',frame=f)
    linear_cam(cam)


def apply(key,scene):
    n,at,s=SCHEDULE[key]
    times=[(f,s+(f-at)/24.) for f in range(-3,n+5)]
    scene.frame_end=n
    scene.frame_set(9)
    rig=geometry(scene,key,times)
    r_tan_km=float(Field(bpy.data.materials['EARTH_EMIT_Air']).by_label('Impact height · km').inputs[1].default_value)
    if key!='D.S1':
        fix_print(scene,key)
        mainstage(scene,times,key=key)
        camera(scene,key,times)
        spill(scene,rig,key,times)
        if key!='D.Parking':
            expanding_gas(scene,times,brightness=.0185 if key=='D.Ignition' else .0075)
        if key=='D.Dawn':
            scene.view_settings.exposure=1.06
            # Allow direct camera-ray solar photosphere to deliver true HDR
            # linear radiance into the compositor while indirect stays clamped.
            scene.cycles.sample_clamp_direct=2500.
            black_world(scene)
            dawn_atmosphere(scene,times,r_tan_km)
            dawn_compositor(scene)
        elif key=='D.Ignition':
            scene.view_settings.exposure=2.12
            starfield_world(scene)
            nightglow(scene,r_tan_km)
            halo=scene.node_tree.nodes['FILM_lens_halation']
            halo.inputs['Strength'].default_value=.14
            halo.inputs['Size'].default_value=.48
        else:
            # D.Parking daylight orbit: hold crisp sunlit tank seams & bright clouds
            scene.view_settings.exposure=1.02
            tune_day_earth(scene,key)
            halo=scene.node_tree.nodes['FILM_lens_halation']
            halo.inputs['Strength'].default_value=.16
            halo.inputs['Size'].default_value=.48
    else:
        # Keep the original camera's azimuth relative to nadir AND preserve
        # D.S1's smooth deep cobalt-navy Pacific ocean & pitch-black space
        # continuity beneath the upgraded J-2 bell and open S-IVB aft bay.
        pivot=link(scene,'Cutoff · camera bracket')
        pivot.parent=rig
        pivot.rotation_euler.z=radians(152.)
        scene.camera.parent=pivot
        scene.objects['S1_Sea'].parent=pivot
        if 'S1_Gas' in scene.objects:
            scene.objects['S1_Gas'].data.shadow_soft_size=.14
        # D.S1 keeps its native 50x near-black FILM_stock curve to preserve the
        # smooth cobalt-navy ocean gradient; hide the 13 m ExpansionFan frustum
        # on D.S1 ONLY (leaving LIFE_Free.J2.Hydrogen for the close-up bell/lip
        # cutoff glow) so outer space above Earth's limb stays pitch-black [0,0,0]
        # across f20/f35/f39/f55 with zero slate-blue fog or cutoff snap.
        fan=scene.objects.get('LIFE_Free.J2.ExpansionFan')
        if fan is not None:
            fan.hide_render=True
    scene.frame_set(1)
    print('S-IVB',key,'reference',at,trace(s),flush=True)
