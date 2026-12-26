"""S-II base of AS-506, for the views in which the engines are exposed.

CR-61390 §6.1 and Figure 6.1-1, measured from the S-II 1st plane.
The installation was changed for AS-507 per the MSFC AS-501 through
AS-508 Trend Report Table 14. The loaded limit is an interpretation
of the compliance change, not an angle from the tape. The shield's
relief, folds, fastener details and thickness are also reconstructions.
"""
from math import tau,pi,sin,cos,sqrt,acos,radians,hypot
import bpy
from mathutils import Vector as V,Quaternion as Q,Matrix
from mathutils.geometry import tessellate_polygon
from saturn import Skin,form,role,mesh,INCH
from retime import curves
from stage_motion import ramp,T0

PLANE=42.656
FACE=PLANE+44*INCH
HINGE=PLANE+100*INCH
EXIT=PLANE-16*INCH
CLIP=PLANE+24*INCH
MOUNT=105*INCH
UNLOADED=2.3
POWERED=1.
Z=V((0,0,1))
SLOT=1.122
THETA=acos(.166/SLOT)
SPAN=128*INCH


def axis(t):
    return V((cos(t),sin(t),0.))


def clock(key,f):
    if key=='LE.S4':return 192.3+(f-19)/40.
    return T0+(f-(36 if key=='LE.S2' else -51))/24.


def loads(key):
    if key=='LE.S4':return [(1,1.)]
    if key=='LE.S2':return [(f,ramp(clock(key,f))) for f in range(75,90)]
    return [(f,ramp(clock(key,f))) for f in range(-3,55)]


def blanket(vault,mats):
    """Four cutouts at 105 in centres and the central curtain opening.
    Use curved notches and flats in the projected proportions of 6.1-1.
    """
    r=SPAN/cos(radians(8.))
    tip=axis(radians(37.))*r
    def border(ang):
        u=axis(ang)
        v=Z.cross(u)
        a=[u*(MOUNT-SLOT*cos(THETA*j/40))+v*(SLOT*sin(THETA*j/40)) for j in range(41)]
        a.extend([tip.x*u+tip.y*v,tip.y*u+tip.x*v])
        a.extend(v*(MOUNT-SLOT*cos(THETA*j/40))+u*(SLOT*sin(THETA*j/40)) for j in range(40,-1,-1))
        return a
    fix=Skin()
    rim=Skin()
    deck=FACE+.087
    def cap(p,z):
        def crown(m,n,turn,vals):
            rim.strip([[p+axis(turn+tau*t/n)*r+Z*(z+h) for t in range(n)]
                      for r,h in vals],m)
        crown(1,20,0,[(.0214,0.),(.0214,.002),(.019,.004),(.009,.004)])
        crown(2,6,5.6*p.x-8.8*p.y,[(.014,.004),(.014,.012),(.012,.014),(.0001,.014)])
    def bead(p,q,w,h,m=1):
        v=(q-p).normalized().cross(Z)
        rim.strip([[a+d*w*v+Z*(deck+hh*h) for a in (p,q)] for d,hh in
                  ((-1,0.),(-.88,.69),(-.54,1.),(.54,1.),(.88,.69),(1.,0.))],m,closed=False)
    for k in range(4):
        phi=pi*.25+k*pi*.5
        outer=border(phi)
        inner=[axis(phi+pi*j/80)*SLOT for j in range(41)]
        contour=outer+inner[::-1]
        n=len(contour)
        points=[]
        for h in (FACE,FACE+.087):
            points.extend((p.x,p.y,h) for p in contour)
        tris=tessellate_polygon([contour])
        assert tris and len(tris)==n-2
        idx={tuple(p):i for i,p in enumerate(contour)}
        faces=[]
        for vec in tris:
            a,b,c=[v if isinstance(v,int) else idx[tuple(v)] for v in vec]
            if (contour[b]-contour[a]).cross(contour[c]-contour[a]).z<0:b,c=c,b
            faces.extend([(a,c,b),(n+a,n+b,n+c)])
        faces.extend((j,(j+1)%n,(j+1)%n+n,n+j) for j in range(n))
        mesh(vault,'S-II • sector '+str(k+1),points,faces,[mats[0]],smooth=False)
        # On the forward face the mount camera sees the flats and
        # the backs of the fasteners. Stop the battens short of the hem.
        for p,q in zip(outer[40:43],outer[41:44]):
            v=(q-p).normalized()
            inset=Z.cross(v)*.033
            bead(p+inset+.01*v,q+inset-.01*v,.039,.019)
            nbolts=max(round((p-q).length/.143),2)
            for j in range(nbolts):
                cap(p.lerp(q,(j+.5)/nbolts)+inset,deck+.019)
        for s in (-1.,1.):
            center=axis(phi+pi/4)
            v=Z.cross(center)*s
            corner=SPAN*center+.383*v
            knee=center*2.344+.34*v
            mid=2.07*center+.037*v
            bead(corner-.085*center,knee,.016,.015)
            bead(knee,mid,.016,.015)
            bead(mid,center*1.212+v*.037,.016,.015)
            for x in (2.42,2.76,3.06):
                cap(center*x+v*(.34+.043*(x-2.344)/.906),deck+.015)
        for r0 in (1.887,2.292,2.797):
            end=sqrt(SLOT**2-(MOUNT*.70710678-r0)**2)
            half=MOUNT*.70710678-end-.029
            bead(center*r0-v*half,center*r0+v*half,.008,.007,3)
        # Rolled edge and discrete attachment points. At the three flats
        # use the local face normal, on the two scallops follow the cutout.
        for l,h in enumerate([inner,outer[:41],outer[43:],outer[40:44]]):
            path=h if l!=0 else list(reversed(h))
            U=[(path[min(j+1,len(path)-1)]-path[max(j-1,0)]).normalized().cross(Z)
               for j in range(len(path))]
            strip=[[p+d*u+z*Z for u,p in zip(U,path)]
                   for d,z in [(-.039,FACE+.001),(-.036,FACE-.007),(.002,FACE-.007),
                               (.007,FACE-.001),(.007,FACE+.088),(-.012,FACE+.09)]]
            fix.strip(strip,[1,2,1,1,1],closed=False)
            for j in range(1,len(path)):
                count=round((path[j]-path[j-1]).length/.113)
                if count<1 and j%2:continue
                for m in range(max(1,count)):
                    p=path[j-1].lerp(path[j],(.5+m)/max(1,count))-.018*U[j]
                    fix.strip([[p+rad*axis(tau*q/10)+Z*(FACE+z) for q in range(10)]
                               for rad,z in [(0.,-.013),(.009,-.013),(.011,-.01),(.011,-.006)]],2)
    fix.finish(vault,'S-II • segmented collar',mats)
    rim.finish(vault,'S-II • forward battens',mats)


def bounce(scene,datum):
    """Diffuse return from the ribbed inner skirt on the forward face."""
    collector=bpy.data.collections.new('S-II • returned light')
    for ob in datum.children:
        if ob.name.startswith('506 S-II • '):collector.objects.link(ob)
    for pos,col,energy,w,h in [((-4.33,1.47,45.26),(.73,.82,1.),32.,2.1,1.2),
                               ((-1.54,-2.19,44.64),(1.,.777,.53),13.,1.4,.59)]:
        data=bpy.data.lights.new('S-II • lining', 'AREA')
        data.shape='ELLIPSE'
        data.size,data.size_y=w,h
        data.energy=energy
        data.color=col
        data.cycles.max_bounces=1
        ob=bpy.data.objects.new(data.name,data)
        ob.parent=datum
        scene.collection.objects.link(ob)
        ob.location=pos
        ob.rotation_mode='QUATERNION'
        ob.rotation_quaternion=(V((-2.8,0.,FACE))-V(pos)).to_track_quat('-Z','Y')
        ob.light_linking.receiver_collection=collector


def deploy(scene,datum,p,previous,u,samples,i):
    """Apply identical joint motions to the bell, its inlet and its light.
    Preserve the old per-frame motion of the internal return lights.
    """
    j=scene.objects['BELLS_J2.'+str(i+1)]
    objects=[j,scene.objects['HYDRO_Hydrogen'+str(i)],scene.objects['HYDRO_LAMP_Return'+str(i)]]
    pivots={}
    for o in objects:
        parent=o.parent
        if parent not in pivots:
            g=bpy.data.objects.new('506 S-II axis '+str(i+1),None)
            scene.collection.objects.link(g)
            g.parent=parent
            g.location=p
            g.rotation_mode='QUATERNION'
            if i==4:g.rotation_quaternion=Q()
            else:
                for f,w in samples:
                    g.rotation_quaternion=Q(u.cross(Z),radians(UNLOADED*(1.-w)+POWERED*w))
                    if len(samples)>1:g.keyframe_insert('rotation_quaternion',frame=f)
                for line in curves(g):
                    for point in line.keyframe_points:point.interpolation='LINEAR'
            pivots[parent]=g
        old=o.matrix_parent_inverse.copy()
        o.parent=pivots[parent]
        o.matrix_parent_inverse=Matrix.Translation(-previous)@old
    return j


def curtain(datum,i,p,axis_dir,mats,samples,engine):
    """Suspended fabric between the rigid plate and an engine ferrule.

    Rigid seats follow the pitch joint. Only the fabric folds. Angular
    interpolation error at the ferrule is <0.2 mm for this 1.3° sweep.
    """
    lower=CLIP-EXIT
    neck=Skin()
    for profile in [[(.763,-.018),(.794,-.018),(.809,-.009),(.809,.026),
                     (.794,.028),(.76,.023)],[(.809,.004),(.817,.007),(.817,.013),(.809,.017)]]:
        neck.strip([[axis(tau*q/112)*r+Z*(lower+z) for q in range(112)] for r,z in profile],1)
    neck.finish(engine,'S-II • clamp',mats)
    center=i==4
    def geometry(deg):
        s=Skin()
        q=Q(axis_dir.cross(Z),radians(deg))
        v=axis_dir.cross(Z)
        steps=24
        polar=[-THETA+2.*THETA*j/80 for j in range(81)] if not center else [tau*j/160 for j in range(160)]
        rows=[]
        for k in range(steps+1):
            t=k/steps
            hoop=[]
            for a in polar:
                w=v*sin(a)-axis_dir*cos(a)
                crest=sin(t*pi)**.7
                d=.058*crest+.014*sin(9*pi*t+1.16*sin(13*a))*crest
                d+=.018*sin(32*a+3.5*t+.5*sin(7*a))*crest
                start=p+q@(w*.809+Z*(CLIP-HINGE))
                end=p+w*SLOT+Z*(FACE-HINGE)
                hoop.append(start.lerp(end,t)+w*d)
            rows.append(hoop)
        s.strip(rows,[1,1]+[3]*(steps-4)+[2,1],closed=center)
        # Hem the exposed edges of the partial curtains.
        if not center:
            for e in (0,-1):
                s.strip([[row[e]+.009*(axis_dir*cos(tau*k/8)+v*sin(tau*k/8))
                          for k in range(8)] for row in rows],2)
        return s
    moving=not center and len(samples)>1
    surf=geometry(0. if center else UNLOADED if moving else POWERED)
    ob=surf.finish(datum,'S-II • flexible curtain '+str(i+1),mats)
    if moving:
        ob.shape_key_add(name='Unloaded')
        load=ob.shape_key_add(name='Thrust')
        b=geometry(POWERED)
        for vert,point in zip(load.data,b.points):vert.co=point
        for f,w in samples:
            load.value=w
            load.keyframe_insert('value',frame=f)
        for line in curves(ob.data.shape_keys):
            for pt in line.keyframe_points:pt.interpolation='LINEAR'


def install(key,scene):
    if key not in ('LE.S2','LE.S3','LE.S4'):return
    datum=scene.objects['BASE.SII.Datum']
    for ob in datum.children:
        if ob.name.startswith('S4_Shield.') or any(role(ob,n) for n in
                ('Heat shield','Web','Gimbal bellows','Valve skirt','Channel')):
            if ob.location.z>41.9 or ob.name.startswith(('S4_Shield.','STACK_Channel','STACK_Web')):
                ob.hide_render=True
    mats=[form('Base barrier',(.166,.150,.121),.56,.436),
          form('Retainer alloy',(.199,.202,.201),.86,.365),
          form('Fasteners',(.272,.262,.254),.86,.294),
          form('Thermal fabric',(.171,.155,.126),.64,.442,.001,148.,.346)]
    blanket(datum,mats)
    if key=='LE.S4':bounce(scene,datum)
    history=loads(key)
    for i in range(5):
        u=axis(pi*.25+i*pi*.5)
        j=scene.objects['BELLS_J2.'+str(i+1)]
        a=j.location.copy()
        assert abs(a.z-42.24)<.02,(j.name,a)
        p=u*(MOUNT if i<4 else 0.)+Z*HINGE
        old=a+(HINGE-EXIT)*Z
        engine=deploy(scene,datum,p,old,u,history,i)
        curtain(datum,i,p,u,mats,history,engine)
    scene.frame_set(scene.frame_current)
    print('S-II PLATE',key,FACE,EXIT,HINGE,history[0],history[-1],flush=True)
