"""LET release, the cleared starboard window and the second staging.

Analytic plume envelopes for the small solid motors. Use the reconstructed
relative motion at every shutter sample, without a static flame image.
"""
from math import pi,cos,sin,tan,radians,tau
import bpy
from mathutils import Quaternion as Q,Matrix,Vector as V

import boost_nav as nav
from fields import Field
from tli import geometry,keyq,link,smooth,mainstage,expanding_gas,spill,Z
from rendezvous import setup,linear_cam
from saturn import role,second_stage,third_stage,Skin,form,clock
import adapter,hardware,azimuth

PLAN={'D.Cover':(118,49,nav.LET),'D.Port':(103,37,216.),'D.Stage':(234,43,nav.SEPARATE),
      'D.Aft':(234,43,nav.SEPARATE)}
X=V((1.,0.,0.))
Y=V((0.,1.,0.))


def mask(ob,at=None):
    if at is not None:
        ob.hide_render=False
        ob.keyframe_insert('hide_render',frame=at-1)
    ob.hide_render=True
    if at is not None:ob.keyframe_insert('hide_render',frame=at)


def hide(root):
    for child in root.children_recursive:mask(child)


def plume(scene,source,label,pos,direction,drive,radius,width,length,intensity,seed):
    # Axisymmetric volume in a frustum widening faster than the visible
    # jet. Solid-motor products can scatter sunlight and self-emit. The
    # envelope falls with inverse area. A fast travelling perturbation
    # breaks up the sheet without adding buoyant eddies in vacuum.
    n=44
    geo=bpy.data.meshes.new(label)
    geo.from_pydata([(r*cos(i*tau/n),r*sin(i*tau/n),z)
                      for z,r in ((0.,radius*2.),(length,2*(radius+width*length)))
                      for i in range(n)],[],
                     [(i,(i+1)%n,n+(i+1)%n,n+i) for i in range(n)]+
                     [tuple(range(n-1,-1,-1)),tuple(range(n,2*n))])
    geo.update()
    ob=link(scene,label,geo)
    ob.parent=source
    ob.location=pos
    ob.rotation_mode='QUATERNION'
    ob.rotation_quaternion=Z.rotation_difference(direction.normalized())
    material=bpy.data.materials.new(label)
    material.use_nodes=True
    material.cycles.volume_step_rate=.53
    material.cycles.emission_sampling='NONE'
    geo.materials.append(material)
    lamp=bpy.data.lights.new(label+' · return','POINT')
    lamp.shadow_soft_size=radius*2.2
    lamp.color=(1.,.662,.384)
    little=link(scene,lamp.name,lamp)
    little.parent=ob
    little.location.z=radius*4.
    for f,gain in drive:
        lamp.energy=intensity*.045*gain
        lamp.keyframe_insert('energy',frame=f)
    smooth(lamp)
    field=Field(material)
    field.n.clear()
    g=field
    split=g.node('SeparateXYZ')
    g.set(split.inputs[0],g.node('TexCoord').outputs['Object'])
    x,y,z=split.outputs
    gain=g.envelope('Impulse',drive)
    phase=g.envelope('Flight time',[(f,seed-f*1.18) for f,_ in drive])
    r=g.mad(z,width,radius)
    cross=g.math('DIVIDE',g.mad(x,x,g.mul(y,y)),g.mul(r,r))
    sq=g.math('DIVIDE',radius**2,g.mul(r,r))
    margin=g.mul(g.remap(cross,1.,3.97,1.,0.),g.remap(z,.32*length,length,1.,0.))
    # Most of the visible core has cooled within a few diameters.
    # Streamwise structure is a proxy for incandescent particulates
    # and variation in the jet opening angle. No external combustion.
    u=g.math('DIVIDE',x,r)
    v=g.math('DIVIDE',y,r)
    a=g.noise(g.vec(g.mul(u,4.7),g.mad(v,4.7,seed),g.mad(z,.37,g.mul(phase,.15))),3.54)
    b=g.noise(g.vec(g.mad(u,16.,seed),g.mul(v,16.),g.mad(z,.93,phase)),2.25)
    spread=g.mad(a,4.81,-.07)
    center=g.math('EXPONENT',g.mul(cross,g.mul(spread,-1.)))
    streak=g.math('POWER',g.mad(b,1.18,.26),1.55)
    near=g.mul(center,g.mul(g.mad(a,1.25,.35),streak))
    law=g.mul(g.mul(margin,gain),near)
    hot=g.mul(g.mul(law,g.math('POWER',sq,1.58)),intensity*.235)
    emit=g.node('Emission')
    g.set(emit.inputs[0],g.rgb((1.,.84,.66,1.),(1.,.96,.88,1.),g.remap(sq,.006,.45,0.,1.)))
    g.set(emit.inputs[1],hot)
    scatter=g.node('VolumeScatter')
    g.set(scatter.inputs['Density'],g.mul(g.mul(sq,law),1.15))
    scatter.inputs['Color'].default_value=(.98,.94,.87,1.)
    scatter.inputs['Anisotropy'].default_value=.45
    add=g.node('AddShader')
    g.set(add.inputs[0],emit.outputs[0])
    g.set(add.inputs[1],scatter.outputs[0])
    g.set(g.node('OutputMaterial').inputs['Volume'],add.outputs[0])
    # Don't march a large inactive volume for the rest of the shot.
    live=[f for f,gain in drive if gain>0.]
    for f,flag in ((live[0]-2,True),(live[0]-1,False),(live[-1]+1,False),(live[-1]+2,True)):
        ob.hide_render=flag
        ob.keyframe_insert('hide_render',frame=f)
    return ob


def clear_cover(scene,times):
    tower=scene.objects['BASE.LES']
    datum=scene.objects['BASE.LES.Datum']
    for child in datum.children:
        if child.name.startswith('506 TJM closure'):mask(child,50)
    # The BPC pulls the EVA-light retaining pin. Hinge deployment is
    # estimated from the clear sweep, not a timed telemetry event.
    mast=scene.objects['MIRROR_CSM.EVA light']
    for f,t in times:
        mast.rotation_euler.x=-.996*(1.-nav.ease((t-nav.LET-.10)/.67))
        mast.keyframe_insert('rotation_euler',frame=f)
    smooth(mast)
    # Tilt about the assembly centre of gravity, not about its base.
    x0=tower.location.z
    for f,t in times:
        x,z,q,*_=nav.tower(t)
        R=Q(Y,q)
        tower.location=V((x,0,nav.CG+z))+R@V((0.,0.,x0-nav.CG))
        tower.keyframe_insert('location',frame=f)
        keyq(tower,f,R@Q(Z,-pi*.5))
    smooth(tower)
    bias=tan(nav.CANT)/tan(radians(30))
    for side in (-1,1):
        jet=V((0.,.5*side,-cos(radians(30))))
        plume(scene,datum,'Tower separation '+str(side),V((0.,side*.383,108.176)),jet,
              [(f,nav.motor(t)) for f,t in times],.124,.205,10.,178.*(1+side*bias),side*2.7)


def interface(scene):
    """Terminate the conical interstage at the physical mating plane.

    LE originally had the S-IVB lower face at 72.691. D's finished
    flange and boots extend below it. Keep the diameter, match D's
    rolled edge and stop the inward projections short of the blanket.
    """
    datum=scene.objects['BASE.SII.Datum']
    for o in datum.children:
        if o.type!='MESH':continue
        if not any(role(o,n) for n in ('Taper crown','Taper liner','Channel','Longerons','Strake')):continue
        if not any(v.co.z>72.68 for v in o.data.vertices):continue
        if role(o,'Longerons'):
            # Vertical stringers belong on the outside, where LE already
            # models them. Inside the cone the main stiffeners are rings.
            mask(o)
            continue
        if o.data.users>1:o.data=o.data.copy()
        for v in o.data.vertices:
            x,y,z=v.co
            if z<72.50:continue
            if role(o,'Channel'):
                r=(x*x+y*y)**.5
                R=3.274 if r<3.2 else 3.334
                v.co=(x*R/r,y*R/r,72.620 if z>72.65 else 72.549)
            elif role(o,'Taper liner'):
                v.co=(1.018*x,1.018*y,72.551)
            elif role(o,'Strake'):v.co.z-=.069
            elif role(o,'Taper crown'):
                v.co.z-=(z-72.50)*(.071/.191)
        o.data.update()
    webbing(datum)
    bulkhead(datum)


def bulkhead(parent):
    """The S-II LH2 dome is visible through the departing interstage.

    CR-123487 p. 1, Saturn V News Reference 4-2/4-5 and AS-506
    figure 5. Approximate the section under the white external foam
    insulation. Do not expose the shell's hidden aluminium welds.
    """
    cap=next(o for o in parent.children if role(o,'Tank crown'))
    mask(cap)
    wrap=form('LH2 tank phenolic facing',(.568,.542,.477),.018,.65)
    overlap=form('Cloth lap',(.511,.485,.417),.067,.73)
    door=form('Service closure',(.414,.417,.387),.51,.455)
    crown=Skin()
    def point(z,r,i):
        a=tau*i/240.
        return r*cos(a),r*sin(a),z
    def skin(profile,ids):
        crown.strip([[point(z,r,i) for i in range(240)] for z,r in profile],ids)
    for i in range(12):
        lines=[]
        for j in range(25):
            a=(pi*.5-.122)*j/24
            lines.append([point(63.608+3.255*sin(a)+(.004 if k==.25 else 0.),
                                4.954*cos(a),20*i+k) for k in (0,.25,*range(1,21))])
        crown.strip([row[1:] for row in lines],0,closed=False)
        crown.strip([row[:2] for row in lines],1,closed=False)
    skin([(66.805,.67),(66.851,.66),(66.859,.59),(66.853,.515),
          (66.89,.489),(66.901,.462),(66.900,.421),(66.88,.406),
          (66.91,.002)],[1,1,0,2,2,2,2,0])
    skin([(63.58,4.967),(64.651,4.958),(66.835,4.948),(66.915,4.957)],2)
    for z in (64.18,64.94,65.57,66.18,66.67):
        skin([(z-.037,4.968),(z-.038,4.855),(z+.038,4.855),(z+.037,4.968)],2)
    crown.finish(parent,'S-II insulated ellipsoid',[wrap,overlap,door])


def webbing(parent):
    """S-IVB aft interstage, Saturn V News Reference fig D-NRV-2.

    Read the framed top rail, five intermediate rings and access door
    back off the cutaway. Cross sections and finishes are approximations.
    Keep the spars low enough to pass the feet of D's insulated skirt.
    """
    zinc=form('Interstage zinc chromate',(.258,.269,.215),.37,.52)
    bright=form('Pressed duralumin',(.508,.509,.488),.66,.36)
    dark=form('Annulus return',(.113,.126,.135),.61,.45)
    liner=next(o for o in parent.children if role(o,'Taper liner'))
    liner.data.materials[0]=zinc
    rail=Skin()
    def r(z):return 4.957+(3.227*1.018-4.957)*(z-66.913)/(72.551-66.913)
    def point(z,a,d):return ((r(z)-d)*cos(a),(r(z)-d)*sin(a),z)
    def ring(z,width,depth):
        path=[(-width,-.016),(-width,depth-.028),(-width-.011,depth-.015),
              (-width-.01,depth),(width+.01,depth),(width+.011,depth-.015),
              (width,depth-.028),(width,-.016)]
        rail.strip([[point(z+h,tau*j/220,d) for j in range(220)] for h,d in path],
                   [2,0,1,0,1,1,1],flip=True)
    def web(a,lo,hi,w,d,tint=1):
        rail.strip([[point(z,a+dw/r(z),q) for dw,q in
                     ((-w,-.011),(-w,d),(w,d),(w,-.011))] for z in (lo,hi)],
                   [0,tint,2],closed=False)
    for z in (67.80,68.64,69.53,70.39,71.28):
        ring(z,.024,.105)
    ring(66.998,.062,.185)
    ring(72.06,.046,.146)
    ring(72.457,.046,.145)
    for i in range(72):
        web(tau*i/72,72.08,72.43,.014,.142 if i%3 else .171)
    for i in range(12):
        a=tau*(i+.5)/12
        web(a,67.054,72.062,.033,.117)
        if i%3==1:
            for side in (-1,1):
                web(a+.082*side,69.49,72.05,.029,.131)
    a=.7854-tau/12
    for side in (-1,1):web(a+.084*side,70.51,71.965,.031,.131)
    rail.strip([[point(z,a+(j-6.)*.014,.055) for j in range(13)] for z in (70.54,71.94)],
               2,flip=True,closed=False)
    rail.finish(parent,'S-IVB interstage frames',[zinc,bright,dark])


def retro_throats(parent):
    """Match the divergent axes of the four exposed outlets to the jets."""
    old=next(o for o in parent.children if role(o,'SII retro throat'))
    metal=next(o for o in parent.children if role(o,'Retro band')).data.materials[0]
    soot=old.data.materials[0]
    for ob in parent.children:
        if role(ob,'SII retro throat') or role(ob,'Retro closure'):mask(ob)
    for i in range(4):
        angle=radians(45+90*i)
        v=V((cos(angle),sin(angle),0.))
        axis=v*sin(radians(9))+Z*cos(radians(9))
        origin=3.597*v+72.197*Z
        tip=origin+axis*.183
        shape=Skin()
        profile=[(-.06,.128),(-.006,.108),(.013,.099),(.172,.151),(.183,.152),
                 (.183,.134),(.018,.082),(.012,.0001)]
        shape.strip([[(rad*cos(j*tau/48),rad*sin(j*tau/48),z) for j in range(48)]
                     for z,rad in profile],[0,0,1,0,0,1,1])
        throat=shape.finish(parent,'S-II retro outlet '+str(i+1),[metal,soot])
        throat.location=origin
        throat.rotation_mode='QUATERNION'
        throat.rotation_quaternion=Z.rotation_difference(axis)
        yield tip,axis


def split(scene,times):
    # The four retrorockets travel with the taper. The two smaller
    # ullage cases stay on the third stage until T+561, beyond the cut.
    stage=scene.objects['BASE.SII']
    for o in scene.objects:
        if role(o,'Ullage cover'):mask(o,41)
    for f,t in times:
        gap,_=nav.separation(t)
        stage.location.z=57.9-gap
        stage.keyframe_insert('location',frame=f)
    smooth(stage)
    for i,(p,ray) in enumerate(retro_throats(scene.objects['BASE.SII.Datum'])):
        plume(scene,scene.objects['BASE.SII.Datum'],f'S-II retrorocket {i+1}',p,ray,
              [(f,nav.retro(t)) for f,t in times],.134,.225,21.5,380.,9.1*i)
    mounts=[o for o in scene.objects if role(o,'S-IVB ullage mount')]
    assert len(mounts)==2
    for i,parent in enumerate(mounts):
        plume(scene,parent,f'S-IVB ullage {i+1}',V((.404,0.,.041)),V((.451,0.,-1.)),
              [(f,nav.ullage(t)) for f,t in times],.102,.245,13.5,64.,55.+3.*i)


def camera(scene,key,times):
    cam=scene.camera
    setup(cam)
    cam.data.clip_start=.058
    length,at,s=PLAN[key]
    for f,t in times:
        u=(f-1)/(length-1.)
        if key=='D.Cover':
            # Sight down the joint towards the Earth limb, then stay on
            # the exposed CM as the tower accelerates out of the frame.
            v=nav.ease((t-nav.LET-.38)/1.59)
            eye=V((-4.57-.51*u,-26.36-.49*u,16.91-2.6*u))
            target=V((.03,-.11,11.27+.6*u-2.1*v))
            lens=40.5+2.38*u
            bank=63.-2.5*u
        elif key=='D.Port':
            eye=V((4.01-1.79*u,5.51+.08*u,12.08-.73*u))
            target=V((1.13-.11*u,1.06+.04*u,8.41+.53*u))
            lens=38.5+6.1*u
            bank=21.4
        elif key=='D.Aft':
            # Upper stage in the foreground, the second stage falling
            # toward the atmospheric limb. The J-2 bell clears the joint
            # three seconds before full brightness.
            eye=V((3.51+.19*u,5.21-.41*u,-18.16-.72*u))
            target=V((1.55-.25*u,-.46+.74*u,-31.54+1.*u))
            lens=21.43+1.77*u
            bank=-125.+4.*u
        else:
            # Stationary relative to the third stage at first, opening
            # out to leave room for the interstage as it clears the J-2.
            a=nav.ease((t-548.8)/4.6)
            b=nav.ease((t-550.)/7.6)
            eye=V((-8.93+6.09*b,-43.74-7.1*u,-9.03+17.95*b))
            target=V((.52,.54,-18.33-9.14*a+11.72*b))
            lens=38.1-9.9*a+5.2*b
            bank=63.55+8.5*u
        ray=(target-eye).normalized()
        right=ray.cross(Z).normalized()
        up=right.cross(ray)
        basis=Matrix((right,up,-ray)).transposed()
        cam.location=eye
        cam.keyframe_insert('location',frame=f)
        keyq(cam,f,basis.to_quaternion()@Q(Z,radians(bank)))
        cam.data.lens=lens
        cam.data.keyframe_insert('lens',frame=f)
        cam.data.dof.focus_distance=(eye-target).length
        cam.data.dof.keyframe_insert('focus_distance',frame=f)
    linear_cam(cam)


def apply(key,scene):
    assert scene['upper']=='LE.S3'
    n,at,s=PLAN[key]
    scene.frame_end=n
    scene.frame_set(9)
    times=[(f,s+(f-at)/24.) for f in range(-3,n+5)]
    second_stage(key,scene)
    interface(scene)
    third_stage(key,scene)
    # saturn.third_stage rotated the APS pods by -45 deg onto Positions I/III
    # (0 and 180 deg). Clock the two S-IVB solid ullage mounts by -43.5 deg
    # (from 337.5/157.5 to 294/114 deg), giving 66 deg (~3.8 m) clearance from
    # APS pods, 13 deg (~0.75 m) from the 101 deg conduit, clear separation
    # from the J-2 bay in D.Stage, and +5.15 m out-of-frame margin in D.Aft.
    for ob in scene.objects:
        if role(ob,'S-IVB ullage mount'):
            clock(ob,-radians(43.5))
    hardware.apply('D.S1',scene)
    adapter.fit('D.S1',scene)
    azimuth.fix(scene,'stack')
    import probe
    probe.inbound(scene,key)
    rig=geometry(scene,key,times,nav.orbit)
    mainstage(scene,times,nav.ramp,nav.START)
    camera(scene,key,times)
    if key!='D.Cover':hide(scene.objects['BASE.LES'])
    else:clear_cover(scene,times)
    if key in ('D.Stage','D.Aft'):
        split(scene,times)
        if key=='D.Aft':
            free=expanding_gas(scene,times,nav.ramp,brightness=.078)
            free.hide_render=True
            free.keyframe_insert('hide_render',frame=118)
            free.hide_render=False
            free.keyframe_insert('hide_render',frame=119)
            import sivb_detail
            sivb_detail.tune_aft_plume(key,scene)
        spill(scene,rig,key,times,nav.ramp)
    scene.view_settings.exposure=.96
    # Match neutral cinema print curve so D.Stage/D.Aft IU black & shadows stay neutral (no navy lift!)
    ns=scene.node_tree.nodes
    if 'FILM_stock_Toe' in ns:ns['FILM_stock_Toe'].inputs[1].default_value=.018
    if 'FILM_stock_Speed' in ns:ns['FILM_stock_Speed'].inputs[0].default_value=.020
    if 'FILM_stock_Return' in ns:ns['FILM_stock_Return'].inputs[2].default_value=(.99,1.00,1.02,1.)
    if 'FILM_stock_Flank' in ns:ns['FILM_stock_Flank'].inputs[1].default_value=.050
    if 'FILM_stock_Correction' in ns:ns['FILM_stock_Correction'].inputs[0].default_value=.006
    if 'FILM_stock_Silver' in ns:ns['FILM_stock_Silver'].inputs[2].default_value=(.12,.14,.18,1.)
    halo=ns['FILM_lens_halation']
    halo.inputs['Strength'].default_value=.161
    halo.inputs['Size'].default_value=.5
    scene.frame_set(1)
