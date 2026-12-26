"""ML-1 pneumatic hold-down, version for the AS-506 camera reconstructions.

All four sectors share one four-bar closure (toggle.py). Fixed main
pivot, two short links, separate deck pins, sliding separator and a
protective hood. No primary release pyrotechnic is shown. Major dimensions
from Phillips & Tolson pp. 343, 354-357. Cross sections and small fittings
are indicative. Coordinates here are before subtracting deck height.
"""
from math import cos,sin,radians,tau,atan2,pi,hypot
import bpy
import numpy as np
from saturn import form,mesh,Skin
from retime import curves,set_curve
from toggle import A,B,C,D,links,point,smooth,ON,STOP
from holddown import Steel,SEAT
from rise import height

HEIGHT=2.80
SOLE=SEAT-100.75*.0254
TOP=SOLE+125*.0254


def node(parent,name,p=(0.,0.),index=1):
    o=bpy.data.objects.new(f'506 HDA{index} • '+name,None)
    bpy.context.scene.collection.objects.link(o)
    o.parent=parent
    x,z=p
    o.location=(x,0,z)
    return o


def pivot(master,name,p,i):
    g=node(master,name,p,i)
    return g,node(g,name+' local',(-p[0],-p[1]),i)


def panel(space,name,profile,y,width,mat,b=.009,close=False):
    n=len(profile)
    if sum(x*w-z*v for (x,z),(v,w) in zip(profile,profile[1:]+profile[:1]))<0:profile=profile[::-1]
    pts=[(x,j,z) for j in (y-.5*width,y+.5*width) for x,z in profile]
    faces=[tuple(range(n)),tuple(range(2*n-1,n-1,-1))]
    faces.extend((j,j+n,(j+1)%n+n,(j+1)%n) for j in range(n))
    ob=mesh(space,'ML '+name,pts,faces,[mat],smooth=False)
    if b:
        m=ob.modifiers.new('Cast round','BEVEL')
        m.width=min(b,.44*width)
        m.segments=4 if close else 2
        m.harden_normals=True
        m.limit_method='ANGLE'
        m.angle_limit=radians(13.)
        ob.modifiers.new('Machined faces','WEIGHTED_NORMAL').keep_sharp=True
    return ob


def arc(x,z,r,start,stop,n):
    a,d=radians(start),radians(stop-start)/n
    return [(x+r*cos(a+j*d),z+r*sin(a+j*d)) for j in range(n+1)]


def pin(k,x,z,r,w,side=0):
    # Solid stepped pin with plated end cheeks, witness and a cottered
    # hex lock. Axes normal to the plane of the moving linkage.
    k.ring(x,0,z,[(0.,-w),(r,-w),(r,w),(0.,w)],2,axis=1)
    for s in (-1,1):
        def band(pts,m):
            vals=[(d*r,s*(w+a*r)) for d,a in pts]
            k.ring(x,0,z,vals if s==1 else vals[::-1],m,axis=1)
        band([(.72,-.028),(1.24,-.028),(1.24,.015),(1.17,.067),(.89,.067),(.89,-.025)],0)
        band([(.69,.053),(1.16,.053),(1.16,.091),(1.09,.139),(.69,.139)],4)
        band([(.66,.127),(.875,.127),(.875,.192),(.83,.227),(.61,.227),(.61,.194),(.001,.194)],1)
        if k.close:
            for a in (pi*.28,pi*.78,pi*1.28,pi*1.78):
                k.bolt(x+r*.995*cos(a),s*(w+.136*r),z+r*.995*sin(a),r*.112,1,s)
            band([(.002,.196),(.24,.196),(.24,.212),(.173,.243),(.12,.243),(.078,.227),(.002,.227)],2)


def cast_base(s,m,close):
    k=Steel(s,m,0.,close)
    foot=5.222+23.75*.0254
    end=foot+117*.0254
    w=76.*.0254
    k.slab((end+foot)/2,0,HEIGHT+(SOLE-HEIGHT)*.5-.007,
            end-foot-.115,w-.16,SOLE-HEIGHT-.014,8,.013)
    k.slab((end+foot)/2,0,SOLE-.037,end-foot,w,.074,0,.011)
    k.slab((end+foot)/2,0,SOLE+.019,end-foot,w-.08,.038,3,.009)
    for sign in (-1,1):
        for j in range(8):
            k.bolt(foot+.178+j*(end-foot-.356)/7,.862*sign,SOLE+.05,.038,2,1)
    # Sloping internal web, flanked by cast cheeks. The upper and centre
    # links fall into the recess between the cheeks, never a solid block.
    panel(s,'front web',[(5.854,SOLE+.03),(6.014,SOLE+.03),(5.356,5.588),
                         (5.184,5.588)],0.,.688,m[3],.023,close)
    k.slab(5.304,0,5.589,.487,.8128,.10,3,.013)
    k.slab(5.304,0,5.641,.465,.788,.006,1,.001)
    for a in (-1,1):
        cheek=[(5.124,5.628),(5.533,5.628),(5.588,5.713),(5.588,A[1])]
        cheek+=arc(*A,.25,173.,81.,12)
        cheek+=[(6.464,6.18),(7.64,5.978),(8.57,SOLE+.034),(5.86,SOLE+.034),(5.211,5.402)]
        panel(s,'cast cheek',cheek,a*.409,.096,m[3],.021,close)
        panel(s,'rim gusset',[(5.372,5.55),(5.711,5.879),(6.252,5.932),
              (7.657,5.712),(8.083,4.414),(8.081,SOLE+.14),(6.102,SOLE+.14),
              (5.617,4.791)],a*.459,.025,m[8],.011,close)
        panel(s,'apron flange',[(5.887,SOLE+.036),(8.556,SOLE+.036),(8.26,SOLE+.623),
              (6.042,SOLE+.623)],a*.578,.239,m[3],.025,close)
        panel(s,'hand hole',[(6.47,4.14),(6.47,4.87),(6.587,4.966),(7.202,4.966),
              (7.295,4.876),(7.295,4.14),(7.212,4.061),(6.559,4.061)],a*.491,.043,m[0],.014,close)
        k.slab(6.887,a*.52,4.517,.71,.02,.815,3,.009)
        for j in range(5):
            for x in (6.553,7.22):k.bolt(x,a*.537,4.181+.17*j,.023,1,a)
        for z in (4.152,4.885):
            for x in (6.728,6.895,7.062):k.bolt(x,a*.537,z,.023,1,a)
        # Quiet machining on the rim of the casting seen by the pad camera.
        for j in range(7):
            k.bolt(5.708+.066*j,.488*a,5.674-.218*j,.019,1,a)
        for x,z in ((5.796,5.728),(5.575,5.492),(5.794,5.473),(6.021,5.506),
                    (6.216,5.558),(6.114,5.954),(6.009,5.752)):
            k.bolt(x,.489*a,z,.0175,1,a)
        for j in range(4):
            x=6.32+.269*j
            k.bolt(x,.485*a,6.14-(x-6.32)*.167,.023,1,a)
            k.bolt(x,.487*a,5.93-(x-6.32)*.167,.015,1,a)
        if close:
            for j in range(5):
                k.bolt(5.175+.071*j,.413*a,5.59,.0135,1,a)
    for a in (-3,-2,-1,0,1,2,3):
        panel(s,'buttress',[(7.666,3.293),(8.737,3.293),(8.701,3.539),
                            (7.661,4.984)],a*.216,.042,m[3],.01)
        k.bolt(8.611,a*.216+.067,SOLE+.053,.03,2,1)
    # Arm base shim pack and the retainer on the spherical bearing.
    for z,dx in ((5.649,.359),(5.656,.356),(5.664,.34)):
        k.slab(5.23,0,z,dx,.553,.007,4,.001)
    k.ring(5.235,0,5.662,[(.16,0),(.166,.004),(.166,.071),(.16,.078),
                           (.129,.078),(.128,.071),(.128,.062),(.144,.058),
                           (.134,.025),(.111,.017),(.001,.017)],0)
    k.ring(5.235,0,5.681,[(.001,0.),(.103,.001),(.124,.011),(.132,.024),
                           (.133,.043),(.11,.05),(.11,.084),(.117,.095),
                           (.117,.104),(.001,.104)],1)
    # Leave a 50 micron numerical gap at the intended zero-clearance seat.
    k.slab(5.223,0,5.79595,.223,.42,.028,0,.004)
    for a in (-1,1):
        for x in (5.118,5.333):k.bolt(x,.224*a,5.669,.019,2,1)
    pin(k,*A,.114,.471)
    pin(k,*D,.092,.52)
    k.finish('HDA base')
    bumper=panel(s,'oak buffer',[(5.636,4.728),(5.824,4.656),(5.876,4.793),(5.688,4.865)],0,.635,m[9],.004)
    casing=panel(s,'blast casing',[(6.42,6.524),(7.703,6.312),(8.364,5.394),
               (8.301,5.348),(7.651,6.266),(6.414,6.476)],0.,.973,m[3],.013,close)
    for sign in (-1,1):
        panel(s,'blast lip',[(6.421,6.52),(7.697,6.302),(8.326,5.401),
                    (8.161,5.31),(7.62,5.977),(6.391,6.133)],sign*.475,.040,m[6],.009,close)


def jaw(s,m,close):
    k=Steel(s,m,0.,close)
    # The lip is integral to the upper link. Only the small ground face
    # shown below carries the contact constraint on the top of the shoe.
    path=[(5.131,6.222),(5.131,6.36)]
    path+=arc(5.347,6.36,.216,175.,87.,12)
    path+=[(6.038,6.466),(6.116,6.355),(6.119,6.178),
           (B[0]+.014,6.225)]
    path+=arc(*B,.135,78,-94,12)
    path+=[(5.882,5.724),(5.738,5.747),(5.608,5.839),(5.452,6.14),
           (5.393,6.199),(5.342,6.222)]
    panel(s,'upper toggle',path,0.,.416,m[10],.022,close)
    panel(s,'contact',[(5.145,6.194),(5.32,6.194),(5.348,6.221),
                       (5.313,6.237),(5.145,6.237)],0.,.374,m[1],.004,close)
    for a in (-1,1):
        panel(s,'forged beam',[(5.194,6.289),(5.283,6.478),(5.373,6.508),
             (5.921,6.427),(6.007,6.339),(6.014,6.249),(5.932,6.164),
             (5.793,6.128),(5.648,6.181),(5.562,6.257)],.212*a,.022,m[0],.009,close)
        panel(s,'beam web',[(5.315,6.342),(5.358,6.462),(5.92,6.371),
              (5.949,6.306),(5.865,6.236),(5.707,6.251),(5.554,6.31)],
              .227*a,.015,m[3],.005,close)
        for j in range(6):
            x=5.355+.102*j
            k.bolt(x,.239*a,6.435-(x-5.355)*.145,.0158,1,a)
            if j>2:k.bolt(x,.239*a,6.342-(x-5.355)*.145,.0125,1,a)
        for x,z in [(5.31,6.364),(5.336,6.297),(5.964,6.315),(5.613,6.176)]:
            k.bolt(x,.23*a,z,.016,1,a)
    k.ring(5.25,0,6.308,[(.037,-.248),(.057,-.237),(.057,.237),(.037,.248)],0,axis=1)
    pin(k,5.251,6.308,.043,.233)
    pin(k,*B,.078,.335)
    k.finish('HDA upper pins')


def elbow(centre,lower,air,body,m,close):
    k=Steel(centre,m,0.,close)
    for side in (-1,1):
        sec=arc(*C,.118,178.,357.,14)+arc(*B,.119,-2,177,14)
        panel(centre,'centre link',sec,.286*side,.091,m[10],.009,close)
    pin(k,*C,.08,.338)
    k.finish('HDA centre')
    profile=arc(*D,.146,181.,363.,14)+arc(*C,.125,3.,179.,14)
    panel(lower,'lower link',profile,0.,.394,m[10],.013,close)
    for side in (-1,1):
        panel(lower,'lower rib',[(D[0]-.086,D[1]),(D[0]+.078,D[1]),
              (C[0]+.055,C[1]),(C[0]-.063,C[1])],side*.201,.024,m[3],.01,close)
    base=Steel(body,m,0.,close)
    base.ring(7.63,0,C[1],[(.057,0),(.158,0),(.161,.181),(.18,.193),(.18,.234),
        (.142,.234),(.142,.59),(.17,.61),(.17,.689),(.119,.728),(.001,.728)],
        [1,3,1,1,1,0,2,2,3,3],axis=0)
    for j in range(10):
        a=.36+tau*j/10
        base.bolt(8.337,.132*cos(a),C[1]+.132*sin(a),.017,0,1)
    base.finish('HDA separator')
    head=Steel(air,m,0.,close)
    head.ring(C[0]+.126,0,C[1],[(.001,0.),(.014,.005),(.066,.016),(.089,.027),
                (.09,.049),(.056,.063),(.056,.53),(.069,.59),(.001,.606)],[0,0,0,0,1,1,2,2],axis=0)
    head.finish('HDA ram')


def hood(space,m,close):
    r=.994
    a,b=34.,68.
    profile=arc(*A,r,a,b,33)
    inside=arc(*A,r-.026,b,a,33)
    panel(space,'protective hood',profile+inside,0.,1.134,m[11],.006,close)
    k=Steel(space,m,0.,close)
    for side in (-1,1):
        panel(space,'hood wall',profile+arc(*A,.171,b+85,a-83+360,19),side*.564,.022,m[11],.005,close)
        panel(space,'folded skirt',arc(*A,r+.003,a,b,33)+arc(*A,r-.052,b,a,33),
              .582*side,.016,m[0],.003)
        for t in np.linspace(a+2,b-2,8):
            x=A[0]+(r-.021)*cos(radians(t))
            z=A[1]+(r-.021)*sin(radians(t))
            k.bolt(x,.591*side,z,.0092,1,side)
        for t in (a+2.,b-2.):
            d=radians(t)
            panel(space,'hem',[(A[0]+u*cos(d)-v*sin(d),A[1]+u*sin(d)+v*cos(d))
                  for u,v in ((.15,-.017),(.999,-.017),(.999,.017),(.15,.017))],
                  .586*side,.016,m[6],.005)
            if close:
                for i in range(8):
                    radius=.238+.095*i
                    x=A[0]+radius*cos(d)
                    z=A[1]+radius*sin(d)
                    k.bolt(x,side*.595,z,.0095,1,side)
        if close:
            for radius in (.315,.732):
                panel(space,'lap',arc(*A,radius+.014,a+2.,b-2.,24)+arc(*A,radius-.014,b-2.,a+2.,24),
                      .577*side,.008,m[6],.002)
                for t in np.arange(a+7.,b-2.,7.):
                    x=A[0]+radius*cos(radians(t))
                    z=A[1]+radius*sin(radians(t))
                    k.bolt(x,.5835*side,z,.009 if radius>.5 else .006,1,side)
            for j in range(7):
                t=radians(a+6.5+3.5*j)
                for r0 in (.445,.61):
                    k.bolt(A[0]+r0*cos(t),.576*side,A[1]+r0*sin(t),.006,1,side)
            for r0,thick,colour in ((.117,.009,2),(.13,.005,0),(.142,.003,1)):
                k.ring(A[0],side*.585,A[1],[(r0-thick,-.011),(r0-thick,.012),
                       (r0,.013),(r0,.011),(r0,-.012)],colour,axis=1)
    for y in (-.514,0.,.514):
        panel(space,'rolled hoop',arc(*A,r+.012,a,b,33)+arc(*A,r-.002,b,a,33),y,.034,m[6],.004)
    pin(k,*A,.092,.59)
    k.finish('HDA hood fasteners')


def motion(key):
    if key in ('LC.Lift','LB.S6'):
        fps,start=(50.,-.06) if key=='LB.S6' else (24.,.30)
        return [(1.+fps*(t-start),t) for t in np.r_[np.linspace(.297,.55,241),
                                                    np.linspace(.557,1.609,104)]]
    return [(1.,1.6 if key.startswith('LC.') else 0.)]


def decorate(scene,key,anchor,i,mats):
    # Remove the obsolete casting and the external cylinder as a unit.
    # Leave the launcher, TSM, vehicle and umbilicals in their own frames.
    # Deck corner plates, not attached to this mechanism, are retained.
    for o in anchor.children:
        if o.name.startswith('DECK_ML.Corner'):continue
        for item in [o,*o.children_recursive]:
            if item.type not in ('MESH','CURVE','FONT','LIGHT'):continue
            for fc in curves(item):
                if fc.data_path=='hide_render':fc.mute=True
            item.hide_render=True
    close=key=='LB.S6' and i==1
    space=node(anchor,'pedestal',(0.,-HEIGHT),i)
    a,top=pivot(space,'upper',A,i)
    b,mid=pivot(space,'centre',B,i)
    d,toe=pivot(space,'lower',D,i)
    seal=node(space,'separator',index=i)
    lid,guard=pivot(space,'hood',A,i)
    cast_base(space,mats,close)
    jaw(top,mats,close)
    elbow(mid,toe,seal,space,mats,close)
    hood(guard,mats,close)
    samples=motion(key)
    for f,t in samples:
        theta,p,q,beta,gamma=links(t)
        a.rotation_euler.y=theta
        b.location=(p[0],0.,p[1])
        b.rotation_euler.y=beta
        d.rotation_euler.y=gamma
        # A short push to break the alignment of the two short links.
        # Draw the piston back inside its cylinder as they continue to fall.
        seal.location.x=max(-.106,min(0.,q[0]-C[0]))*(1.-smooth(t,.347,.562))
        # Hood lanyard. Slack and effective lever arm are estimates.
        # HDA No.1 remained open, the other three closed late.
        lid.rotation_euler.y=0. if i==1 else -radians(51.)*smooth(height(t),.108,.994)
        if len(samples)>1:
            for part in (a,b,d,lid):
                part.keyframe_insert('rotation_euler',index=1,frame=f)
            seal.keyframe_insert('location',index=0,frame=f)
            b.keyframe_insert('location',index=0,frame=f)
            b.keyframe_insert('location',index=2,frame=f)
    for obj in (a,b,d,lid,seal):
        for fc in curves(obj):
            for k in fc.keyframe_points:k.interpolation='LINEAR'
    return space


def finish(mats):
    return mats+[
        form('Casting recess',(.065,.071,.078),.54,.53,.0009,92.,.38),
        form('Oak cushion',(.113,.067,.031),0.,.537,.0013,64.,.48),
        form('Toggle satin',(.202,.211,.224),.63,.391,.00074,167.,.253),
        form('Hood paint',(.285,.287,.284),.61,.46,.00085,87.,.36)]
