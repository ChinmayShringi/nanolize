"""Align Position I, the hatch, the S-IVB tunnels and the LET nozzles.

69-HC-718 is looking south. The white room meets the east (+X)
side of the CM. Its umbilical is on the opposite side. North is
Position II, toward the LUT, not toward the command-module hatch.
"""
from math import cos,sin,pi,radians,tau,atan2,hypot
import bpy
import numpy as np
from mathutils import Vector as V
from saturn import role,Skin,form


def fix_kapton_attributes(scene):
    """Reconstruct zero-padded MIRROR_grain / MIRROR_oxide on trimmed CM strips.

    scenes/D/region_mirror.py:390-392 padded point attributes with zeros for
    vertices appended by trim_to_reveals() around windows and access hatches,
    compressing 108x bump noise across split triangles into hatched wedges.
    Uses per-strip polygon-adjacency BFS so attributes never bleed across strip seams.
    """
    from collections import deque
    from mathutils.kdtree import KDTree
    for ob in scene.objects:
        if ob.type!='MESH' or not ob.name.startswith('MIRROR_CSM.Kapton strips'):
            continue
        me=ob.data
        if me.users>1:me=ob.data=me.copy()
        ag=me.attributes.get('MIRROR_grain')
        ao=me.attributes.get('MIRROR_oxide')
        if ag is None or ao is None:continue
        n=len(me.vertices)
        g=np.empty(n*3,'f'); ag.data.foreach_get('vector',g); g=g.reshape(n,3)
        ox=np.empty(n,'f'); ao.data.foreach_get('value',ox)
        bad=np.all(g==0.,axis=1)&(ox==0.)
        if not bad.any():continue
        good=~bad
        if not good.any():continue
        co=np.empty(n*3,'f'); me.vertices.foreach_get('co',co); co=co.reshape(n,3)
        course=1 if float(co[:,2].mean())>6.33 else 0
        z0=6.337 if course else 4.709
        scale=.70 if course else 1.47
        adj=[[] for _ in range(n)]
        for p in me.polygons:
            vs=p.vertices
            k=len(vs)
            for i in range(k):
                u,v=vs[i],vs[(i+1)%k]
                adj[u].append(v); adj[v].append(u)
        ref_all=np.full(n,-1,dtype=np.int32)
        q=deque()
        for vi in np.flatnonzero(good):
            ref_all[vi]=vi
            q.append(int(vi))
        while q:
            u=q.popleft()
            ru=ref_all[u]
            for v in adj[u]:
                if ref_all[v]==-1:
                    ref_all[v]=ru
                    q.append(v)
        orphan=np.flatnonzero(bad&(ref_all==-1))
        if len(orphan):
            good_idx=np.flatnonzero(good)
            kd=KDTree(len(good_idx))
            for vi in good_idx:
                kd.insert(co[vi],int(vi))
            kd.balance()
            for vi in orphan:
                ref_all[vi]=kd.find(co[vi])[1]
        bad_idx=np.flatnonzero(bad)
        ref=ref_all[bad_idx]
        az_ref=np.arctan2(co[ref,0],-co[ref,1])
        az_bad=np.arctan2(co[bad_idx,0],-co[bad_idx,1])
        d_az=(az_bad-az_ref+pi)%tau-pi
        g[bad_idx,0]=g[ref,0]+d_az*scale
        g[bad_idx,1]=(co[bad_idx,2]-z0)*.224
        g[bad_idx,2]=.106*course
        ox[bad_idx]=ox[ref]
        ag.data.foreach_set('vector',g.ravel())
        ao.data.foreach_set('value',ox)
        if course:
            ac=me.attributes.get('MIRROR_cure')
            if ac is not None:
                cu=np.empty(n,'f'); ac.data.foreach_get('value',cu)
                cu[bad_idx]=cu[ref]
                ac.data.foreach_set('value',cu)
        me.update()
        print('KAPTON_FIX',ob.name,len(bad_idx),'vertices',flush=True)


def restyle_sivb_aps(scene):
    """Restyle S-IVB APS pods to bare brushed aluminum with pointed nose (69-HC-341)."""
    iv=next((o for o in scene.objects if role(o,'SIVB.Datum')),None)
    if iv is None:return
    pods=[o for o in iv.children if role(o,'Auxiliary unit')]
    if not pods:return
    alum=form('APS bare aluminum',(.84,.86,.88),.94,.30,.00016,125.,.12)
    body_parts=('APS mounting strip','APS doubler','Crown plate','Shroud seal','APS cover')
    hide_parts=('Nose clip','Cap catch','Catch key','Cap land','APS inset')
    done=0
    for idx,pod in enumerate(pods):
        for ob in list(pod.children_recursive):
            if ob.type!='MESH' or ob.hide_render:continue
            if any(role(ob,s) for s in hide_parts):
                ob.hide_render=True
                continue
            if ob.name.startswith('STAGE_APS shroud'):
                # Hide legacy 8-vert dark box proxy so sleek pointed fairing reads cleanly
                ob.hide_render=True
                continue
            if role(ob,'APS shroud'):
                if ob.data.users>1:ob.data=ob.data.copy()
                me=ob.data
                for i,m in enumerate(me.materials):
                    if m and ('Enamel' in m.name or 'Seal coat' in m.name or 'Stringers' in m.name):
                        me.materials[i]=alum
                # Taper forward end of shroud cleanly under the sculpted pointed nose cone
                for v in me.vertices:
                    z=v.co.z
                    if z>.40:
                        u=min(1.,max(0.,(z-.40)/(.924-.40)))
                        v.co.z=.40+.45*u
                        taper=max(.04,(1.-u)**.75)
                        v.co.x=-.02+(v.co.x+.02)*taper
                        v.co.y*=taper
                me.polygons.foreach_set('use_smooth',np.ones(len(me.polygons),bool))
                me.update()
                done+=1
            elif any(role(ob,s) for s in body_parts):
                if ob.data.users>1:ob.data=ob.data.copy()
                for i,m in enumerate(ob.data.materials):
                    if m and ('Enamel' in m.name or 'Seal coat' in m.name):
                        ob.data.materials[i]=alum
        # Build sleek sculpted pointed conical nose fairing (69-HC-341) directly on pod
        # Pod local frame: +X radially outward (0..0.53 m), Y tangential (-0.39..+0.39 m), +Z forward.
        cone=Skin()
        rings=[]
        n_az=48
        levels=[(.36,1.00),(.54,.97),(.74,.88),(.98,.73),(1.24,.55),(1.50,.35),(1.74,.16),(1.90,.04),(1.95,.003)]
        for z,t in levels:
            # Blend from half-ellipse pod cross-section (x in [-0.04, 0.53], y in [-0.39, 0.39])
            # smoothly down to a pointed aerodynamic nose tucked close to the S-IVB tank wall (x~0.04)
            rx=.55*t
            ry=.39*t
            x0=-.02+.05*(1.-t)
            ring=[]
            for i in range(n_az):
                a=-pi*.5+pi*i/(n_az-1) if i<n_az-1 else pi*.5
                # Closed D-profile: front half-ellipse + slightly curved back chord tucked inside tank wall
                ang=tau*i/n_az
                ca,sa=cos(ang),sin(ang)
                px=x0+(rx*ca if ca>=0 else .04*t*ca)
                py=ry*sa
                ring.append((px,py,z))
            rings.append(ring)
        cone.strip(rings,0)
        cone.finish(pod,f'APS pointed nose {idx+1}',[alum])
    if done:
        print('APS_STYLE',done,'bare aluminum pointed pods',flush=True)


def bearing(scene,parent,az,name):
    frame=bpy.data.objects.new(name,None)
    scene.collection.objects.link(frame)
    frame.parent=parent
    frame.rotation_euler.z=az
    return frame


def fix(scene,phase):
    # Work in three sets of coordinates. Ground / boost use pad axes.
    # On the transposition negative we look along a rotated vehicle
    # frame. Preserve the relative orientation of cameras, SLA and
    # deployed LM by moving the bare S-IVB instead of those cameras.
    if phase!='pad':
        floodlight(scene)
        fix_kapton_attributes(scene)
        restyle_sivb_aps(scene)
    if phase=='transposition':
        iv=scene.objects['STAGE_SIVB.Datum']
        clock=bearing(scene,iv,pi*.5,'Position I · transposition')
        for o in iv.children:
            if o.name.startswith(('STAGE_','JET_')):o.parent=clock
        return
    cs=next((o for o in scene.objects if role(o,'CSM.Root')),None)
    if not cs:return
    frame=bearing(scene,cs.parent,-pi*.5,'Spacecraft station zero')
    cs.parent=frame
    if phase=='stack':
        for n in ('EAGLE_LM.Eagle','PANELS_SLA'):
            scene.objects[n].parent=frame
        iv=scene.objects['STAGE_SIVB.Datum']
        hardware=bearing(scene,iv,-pi*.5,'SLA field joints')
        for o in iv.children:
            if o.name.startswith('MOUNTS_'):o.parent=hardware
    tower=next((o for o in scene.objects if role(o,'LES')),None)
    if tower:
        tower.rotation_euler.z-=pi*.5
        outlets(scene,tower)
        shroud(scene,tower)
    print('AZIMUTH',cs.name,phase,flush=True)


def floodlight(scene):
    """Block II AOH §2.12.4.2.4 and NASA 20090016336, slide 30.

    Keep the rod and head, but hinge them to the service module fairing,
    below the CM/SM interface. The original builder attached them high
    up the conical ablator. The fairing centre is at spacecraft z=4.261.
    """
    mast=scene.objects.get('MIRROR_CSM.EVA light') or scene.objects.get('CONE_EVA light')
    if mast is None:return
    sm=scene.objects.get('SERVICE_CSM.SM') or scene.objects['BASE_SM']
    radial=V((mast.location.x,mast.location.y,0.)).normalized()
    base=1.97*radial+V((0.,0.,4.285))
    bracket=scene.objects.get('MIRROR_CM.EVA bracket')
    if bracket:
        bracket.parent=sm
        bracket.location=base
        bracket.rotation_euler=(0.,0.,radians(61))
    mast.parent=sm
    mast.location=base+.102*radial


def shroud(scene,tower):
    """Drape the BPC over the CM/SM bridge, docking probe and shoulders.

    The pad and staging negatives have a closed docking tunnel. The
    linked jettison negative has a real probe in it. Leave the fabric
    tangent to the sloped windows in both. The boot profile is inferred.
    """
    datum=next(o for o in tower.children if role(o,'LES.Datum'))
    cloth=next((o for o in datum.children if role(o,'BPC')),None)
    if cloth is None:return
    fabric=next(o for o in cloth.children if role(o,'Boost protection'))
    def ease(x):
        x=min(max(x,0.),1.)
        return x*x*(3.-2.*x)
    def allowance(x,y,z):
        # Positive Y in the CM frame is opposite the hatch, just aft
        # of the raised cover bridging the two spacecraft modules.
        band=ease((.255-abs(atan2(x,y)))/.103)
        return .019*ease((5.034-z)/.332)+.183*band*ease((5.51-z)/.36)
    shape=Skin()
    rings=[]
    levels=[4.545,4.60,4.68,4.73,4.83,4.95,5.034,5.15,5.23,5.34,5.45,5.51,
            6.30,7.446,7.50]
    for z in levels:
        r=1.994-.54*(min(7.5,max(z,4.68))-4.68)-.007*max((4.68-z)/.135,0.)
        ring=[]
        for i in range(240):
            a=tau*i/240
            w=r+allowance(cos(a),sin(a),z)
            ring.append((w*cos(a),w*sin(a),z))
        rings.append(ring)
    shape.strip(rings)
    shape.finish(cloth,'Relieved glass fabric',[fabric.data.materials[0]])
    fabric.hide_render=True
    for ob in cloth.children:
        if role(ob,'Nose plug') and scene.get('upper')=='LE.S3':
            # Normal jettison shears the pins at the probe. The short
            # tension link leaves with the BPC (NASA TN D-6854 Fig 10).
            # Ferrule profile is approximate. The CM pilot ends at 7.36.
            link=Skin()
            link.strip([[(r*cos(tau*i/48),r*sin(tau*i/48),z) for i in range(48)]
                        for r,z in ((.0001,7.3603),(.025,7.3603),(.027,7.367),
                                    (.027,7.379),(.013,7.389),(.013,7.470),
                                    (.049,7.479),(.049,7.490),(.0001,7.490))])
            link.finish(cloth,'Tension tie',[ob.data.materials[0]])
        if not any(role(ob,n) for n in ('BPC seam','BPC hem','Panel seam')):continue
        if ob.data.users>1:ob.data=ob.data.copy()
        m=ob.matrix_basis
        im=m.inverted()
        def adjust(p):
            v=m@V(p.co[:3])
            r=hypot(v.x,v.y)
            v+=V((v.x,v.y,0.))*allowance(*v)/r
            p.co[:3]=im@v
        if ob.type=='MESH':
            for p in ob.data.vertices:adjust(p)
            ob.data.update()
        else:
            for spline in ob.data.splines:
                for p in spline.points:adjust(p)
                for p in spline.bezier_points:
                    p.handle_left_type=p.handle_right_type='AUTO'
                    adjust(p)
    # Cut the bottoms of the four protective boots on the cone. The
    # longerons still meet the same truss at the first cross member.
    for ob in datum.children:
        if not any(role(ob,n) for n in ('Longeron','Tower foot pad','Foot','Tower shoe',
                                        'Girt','Truss','Truss splice','Top ferrule')):continue
        if ob.data.users>1:ob.data=ob.data.copy()
        m=ob.matrix_basis
        im=m.inverted()
        for point in ob.data.vertices:
            v=m@point.co
            if v.z>=103.94:continue
            side=V((1. if v.x>0 else -1.,1. if v.y>0 else -1.,0.)).normalized()
            v+=.172*min(1.,(103.94-v.z)/3.408)*side
            if role(ob,'Tower foot pad') and v.z<100.50:
                v.z=94.232+4.68+(1.994-hypot(v.x,v.y))/.54-.012
            elif role(ob,'Foot') and v.z<100.51:v.z+=.057
            point.co=im@v
        ob.data.update()


def outlets(scene,tower):
    # TN D-7083 figs. 1 and 3. Inert escape motor bells at the base
    # are NOT the two mouths of the tower-jettison motor. The submerged
    # nozzles come out of the side of its interstage. Size and colour of
    # the nozzle closures are inferred. Profile is in local exit axes.
    datum=next(o for o in tower.children if role(o,'LES.Datum'))
    def material(stem):
        return next(o for o in datum.children if role(o,stem)).data.materials[0]
    white,alloy,dark=[material(m) for m in ('Escape motor','Top ferrule','LES bore')] if any(
        role(o,'Top ferrule') for o in datum.children) else [material(m) for m in ('Escape motor','Nozzle fairing','LES bore')]
    angles=[tau*i/48 for i in range(48)]
    for sign in (-1,1):
        mouth=V((0.,sign*.383,108.176))
        jet=V((0.,sign*.5,-cos(radians(30))))
        transform=V((0,0,1)).rotation_difference(jet)
        def shell(label,profile,ids):
            obj=Skin()
            obj.strip([[(r*cos(a),r*sin(a),z) for a in angles] for z,r in profile],ids)
            ob=obj.finish(datum,'TJM '+label,[white,alloy,dark])
            ob.location=mouth
            ob.rotation_mode='QUATERNION'
            ob.rotation_quaternion=transform
            return ob
        shell('recess',[(-.468,.117),(-.18,.13),(-.024,.145),(.014,.146),(.018,.135),(.010,.13),
                       (-.007,.126),(-.211,.097),(-.241,.0001)],[0,0,1,1,0,1,2,2])
        shell('closure',[(.008,.134),(.012,.134),(.012,.0001)],[0,0])
