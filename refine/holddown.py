"""Grounded draw pins, die carriers and the central load-bearing seat.

Phillips and Tolson, Holddown Arm Release Mechanism Used on Saturn
Vehicles, pp. 343 and 356, fig. 12. The eye at the heat shield travels
with the stage. The threaded stem and nut stay on the ground bracket.
Stroke per NASA (6 inches). The other dimensions are fitted to the model.
"""
from math import cos,sin,tau

import bpy
import numpy as np

from saturn import form,role,mesh,Skin

TRAVEL=.1524
SEAT=5.810
THROAT=5.488
X=5.077
Y=.654
R=.0275
DZ=.00038
BORE=R+DZ
ROOTS=('Hold pin','Draw die','Die oil groove','Pin root fillet','Bushing lip',
       'Lathe runout','Collar port','Collar weep','Wrench mark','Grease squeeze',
       'Drain witness','Collar keeper seat')


def metal():
    # LB uses the existing milled and painted surfaces of the foreground
    # casting. The other pad scenes use the same construction at a
    # distance. Keep the machined paths straight along the pin.
    def get(key,rgb,metal,rough):
        return bpy.data.materials.get('HOLD_'+key) or form('ML '+key,rgb,metal,rough,.00017,105.)
    return [get(*row) for row in (
        ('tool',(.157,.146,.134),.77,.34),
        ('turned',(.49,.448,.39),.9,.211),
        ('black oxide',(.034,.036,.044),.71,.368),
        ('cast',(.161,.157,.154),.47,.65),
        ('plated',(.35,.305,.237),.84,.26),
        ('draw bronze',(.254,.161,.079),.77,.36),
        ('paint',(.216,.212,.197),.24,.52),
        ('pin',(.523,.458,.353),.82,.185))]


def taper(h):
    """Section coordinates in terminal (extruded) length, metres.

    A front runs UP a fixed pin. The thickest part enters first. For
    A(q,h) the current area, integrate dz/dq=A_out/A(q,h), preserving
    each thin slice's volume. Released metal stays drawn. No springback,
    heat or force is inferred from this purely kinematic approximation.
    """
    q=np.linspace(0.,TRAVEL,97)
    w=np.clip((q-h)/.016,0,1)
    r=R*(1.+.126*(1.-q/TRAVEL)*w*w*(3.-2.*w))
    a=(r[1:]**2+r[1:]*r[:-1]+r[:-1]**2)/3
    z=np.r_[0.,np.cumsum(np.diff(q)*R**2/a)]
    return r,z


def pin(parent,mats,y,samples,close):
    t=np.arange(64 if close else 20)*tau/(64 if close else 20)
    c=np.cos(t)
    s=np.sin(t)
    def body(h):
        r,z=taper(h)
        # Flatten the small pilot on the free end without changing the
        # length over which the land draws. Keep a little centre mark.
        r=np.r_[r, R-.0015,.0088,.0042,.00001]
        z=np.r_[z,z[-1]+np.array([.0015,.0015,-.0033,-.0036])]
        return np.stack((r[:,None]*c,r[:,None]*s,z[:,None]+c*0.),axis=-1)
    v=Skin()
    v.strip(body(samples[0][1]),[7]*96+[1,1,2,2])
    ob=v.finish(parent,'ML draw pin',mats)
    ob.location=(X,y,THROAT-2.80)
    ob['stroke_m']=TRAVEL
    if len(samples)==1:return
    initial=ob.shape_key_add(name='Stock',from_mix=False)
    keys=ob.data.shape_keys
    keys.use_relative=False
    for j,(f,h) in enumerate(samples):
        if j==0:b=initial
        else:
            b=ob.shape_key_add(name=f'{h*1000:.2f} mm',from_mix=False)
            b.data.foreach_set('co',np.asarray(body(h),dtype='f').ravel())
        b.interpolation='KEY_LINEAR'
        keys.eval_time=b.frame
        keys.keyframe_insert('eval_time',frame=f)
    for fc in keys.animation_data.action.fcurves:
        fc.extrapolation='CONSTANT'
        for k in fc.keyframe_points:k.interpolation='LINEAR'


class Steel:
    """Lathed parts and bevelled webs in the local axes of one arm."""
    def __init__(self,parent,mats,height,close):
        self.parent=parent
        self.mats=mats
        self.z=height
        self.close=close
        self.v=Skin()
        self.flat=Skin()

    def ring(self,x,y,z,profile,indices=0,n=0,axis=2):
        d=n or (64 if self.close else 24)
        def point(a,r,h):
            u,v=cos(a)*r,sin(a)*r
            dx,dy,dz=[(h,u,v),(v,h,u),(u,v,h)][axis]
            return x+dx,y+dy,z+dz-self.z
        (self.flat if n and n<=8 else self.v).strip(
            [[point((j+.5)*tau/d,r,h) for j in range(d)] for r,h in profile],indices)

    def slab(self,x,y,z,w,d,h,m,r=.002,lean=0.):
        r=min(r,.3*min(w,d,h))
        def row(dx,dz):
            a,b=w/2-dx,d/2-dx
            e=min(.86*r,a*.4,b*.4)
            return [(x+u,y+v+lean*dz,z-self.z+dz) for u,v in [
                (a,-b+e),(a,b-e),(a-e,b),(-a+e,b),(-a,b-e),
                (-a,-b+e),(-a+e,-b),(a-e,-b)]]
        base=len(self.flat.points)
        self.flat.strip([row(r,-h/2),row(0.,-h/2+r),row(0.,h/2-r),row(r,h/2)],m)
        self.flat.faces.extend([tuple(range(base+7,base-1,-1)),tuple(range(base+24,base+32))])
        self.flat.indices.extend([m,m])

    def bolt(self,x,y,z,r,axis,sgn):
        self.ring(x,y,z,[(r*1.31,-.14*r),(r*1.31,.14*r)],4,24,axis)
        profile=[(r*.89,.09*r),(r,.17*r),(r,.75*r),(.91*r,.82*r),(.00001,.82*r)]
        if sgn<0:profile=[(u,-v) for u,v in reversed(profile)]
        self.ring(x,y,z,profile,1,6,axis)

    def finish(self,label):
        self.v.finish(self.parent,label,self.mats)
        v=self.flat
        return mesh(self.parent,label+' webs',v.points,v.faces,self.mats,v.indices,False)


def hardware(pad,die,s):
    y=s*Y
    # The bracket is supported by the web on the side of the casting.
    pad.slab(5.28,s*.538,5.356,.468,.370,.073,3,.006)
    pad.slab(X,s*.598,5.356,.171,.295,.073,3,.006)
    pad.slab(5.356,s*.425,5.193,.323,.079,.372,3,.004)
    for x in (5.202,5.382):
        pad.slab(x,s*.534,5.21,.036,.157,.245,3,.004,s*.70)
        for z in (5.071,5.173,5.276):pad.bolt(x,s*.466,z,.024,1,s)
    # Two lock nuts, a washer and an unyielding shoulder.
    for z in (5.246,5.28):
        pad.ring(X,y,z,[(.024,-.015),(.049,-.015),(.053,-.011),
                        (.053,.011),(.049,.015),(.024,.015)],0,6)
    pad.ring(X,y,0.,[(.00001,5.194),(.023,5.194),(.026,5.199),(.026,5.296),
                      (.054,5.296),(.059,5.30),(.059,5.32),(.030,5.32),
                      (.03,5.3925),(.047,5.3925),(.047,5.398),(.033,5.402),
                      (.033,5.451),(R,5.456),(R,THROAT)],
             [2,1,1,1,0,1,0,2,0,4,4,1,1,7])
    if pad.close:
        pad.slab(X+.032,y,5.427,.002,.017,.029,2,.001)
        for j in range(9):
            h=5.200+j*.0032
            pad.ring(X,y,h,[(.025,0),(.0272,.0012),(.025,.0028)],[1,2],28)

    # Eye carried on the vehicle just at the perimeter of the M-31.
    die.ring(X,y,SEAT,[(.029,-.041),(.059,-.041),(.067,-.031),
        (.067,.031),(.059,.041),(.029,.041),(.029,-.041)],[0,4,0,4,0,1],axis=0)
    die.ring(X,y,SEAT,[(.0288,-.087),(.0288,.042),(.048,.042),(.048,.052),
         (.045,.055),(.00001,.055)],[0,1,4,1,0],axis=0)
    die.bolt(X+.056,y,SEAT,.031,0,1)
    die.slab(X-.066,y,SEAT+.053,.053,.183,.181,3,.005)
    die.slab(X-.054,y,SEAT-.088,.101,.082,.089,0,.004)
    die.slab(X,y,SEAT-.081,.065,.067,.081,0,.004)
    # Do not let the cross bolt enter the top of the pin's travel.
    die.ring(X,y,SEAT-.124,[(.00001,-.092),(.023,-.092),(.023,.092),(.00001,.092)],
             [0,1,0],axis=1)
    for a in (-1,1):
        die.slab(X,y+a*.053,THROAT+.113,.081,.027,.224,0,.003)
        die.bolt(X,y+a*.071,SEAT-.124,.022,1,a)
    # Land at z=THROAT, entry cone above it. Leave positive running
    # clearance through the entire draw, even between mesh samples.
    die.ring(X,y,THROAT,[(BORE,-.016),(.052,-.016),(.058,-.011),(.058,.004),
         (.060,.007),(.060,.024),(.056,.032),(.036,.032),(.034,.023),
         (.0322,.010),(BORE,0.),(BORE,-.016)],[1,0,1,1,5,1,0,1,1,1,2])


def motion(key,shoe):
    if key not in ('LB.S6','LC.Lift'):
        return [(1,TRAVEL if key.startswith('LC.') else 0.)]
    # Sample the actual parent trajectory at half-frame resolution.
    stack=shoe.parent.parent.parent
    assert stack.name.endswith('.Stack')
    fc=stack.animation_data.action.fcurves.find('location',index=2)
    out=[]
    first,last=(18,53) if key=='LB.S6' else (0,18)
    for j in range(first*2,last*2+1):
        h=fc.evaluate(j*.5)
        out.append((j*.5,max(0.,min(h,TRAVEL))))
        if h>TRAVEL:break
    assert out[0][1]<1.e-5 and out[-1][1]==TRAVEL,(key,out)
    return out


def apply(key,scene):
    # Retain all four shoe datums even when only the S-IC is present.
    shoes={int(o.name[-1]):o for o in scene.objects if o.name.endswith(
        tuple('Shoe'+str(i) for i in range(1,5)))}
    if not shoes:return
    assert len(shoes)==4,key
    anchors={int(o.name[-1]):o for o in scene.objects if o.name.endswith(
        tuple('.Anchor'+str(i) for i in range(1,5)))}
    assert not anchors or set(anchors)==set(shoes)
    samples=motion(key,shoes[1]) if anchors else []
    mats=metal()
    if anchors:
        import casting
        foundry=casting.finish(mats)
    for i,shoe in sorted(shoes.items()):
        anchor=anchors.get(i)
        close=key=='LB.S6' and i==1
        pad=Steel(anchor,mats,2.80,close)
        die=Steel(shoe,mats,.71,close)
        if anchor:casting.decorate(scene,key,anchor,i,foundry)
        for parent in (shoe,anchor):
            if not parent:continue
            for ob in parent.children:
                if any(role(ob,stem) for stem in ROOTS):
                    ob.hide_render=True
                    for child in ob.children_recursive:child.hide_render=True
        for side in (-1,1):
            hardware(pad,die,side)
            if anchor:pin(anchor,mats,side*Y,samples,close)
        if anchor:pad.finish('ML support')
        die.finish('ML release carriage')
    # Include the new foreground pieces in the old lamp receiver collection.
    group=bpy.data.collections.get('HOLD')
    if group:
        principal=set(anchors[1].children_recursive) if anchors else set()
        for o in scene.objects:
            if o.name.startswith('506 ML ') and (o.parent==shoes[1] or o in principal) and o.name not in group.objects:
                group.objects.link(o)
    if key=='LB.S6':
        # Keep both the moving die and threaded foot in the camera gate.
        # Preserve the mount, ground vibration and high-speed shutter.
        cam=scene.camera
        cam.data.lens=40.8
        cam.data.shift_x=-.075
        cam.data.shift_y=-.015
        cam.data.dof.focus_distance=3.75
        cam.data.dof.aperture_fstop=5.6
    print('LAUNCH SHOES',key,len(shoes),len(anchors),len(samples),flush=True)
