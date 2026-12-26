"""Offline inverse kinematics of the Eagle impact transient.

Frame J317 is the first load, subsecond clocks on the different plots
are aligned to the onset of the roll transient. Angles in degrees for
the illustrations, SI throughout the mechanical model. Independent from
the builder and the ray test in check_landing.
"""
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.interpolate import PchipInterpolator, CubicSpline, make_interp_spline
from scipy.optimize import least_squares


import lmrig as leg
from solve_descent import body,CG,FT,G,TOUCH,DATA
from attitude import at_j

# Hand readings. Mission Report figure 5-13 and NASA TN D-6850
# figure 16. The gimbal charts have approximately one sample/second.
# Reading their connecting lines as the angular velocities would lose
# the rapid pitch-up and rebound. Align the break on each rate plot
# separately to within the line thickness and the frame quantisation.
PITCH=[
 (-1.,-1.04),(-.67,-.45),(-.47,.51),(-.31,1.04),(0.,.67),
 (.081,.56),(.105,2.7),(.155,5.29),(.245,8.40),(.290,8.89),
 (.363,7.93),(.457,7.22),(.498,6.51),(.55,4.55),(.589,-.97),
 (.661,-3.34),(.732,-.43),(.88,.54),(1.145,.07),(1.24,.14),
 (1.41,.49),(1.58,.42),(1.65,-.09),(1.73,.44),(1.86,-.17),
 (1.99,.31),(2.14,.0),(2.38,.38),(2.51,-.31),(2.87,.0)]
ROLL=[
 (-1.,2.91),(-.73,1.66),(-.55,.94),(-.366,1.12),(-.255,.13),
 (-.10,-1.75),(-.028,-2.60),(0.,-3.52),
 (.085,-6.30),(.150,-7.31),(.263,-5.52),(.323,-4.84),(.45,-4.43),
 (.536,-3.6),(.647,-1.75),(.690,-.52),(.754,2.32),(.83,.21),(.973,-.86),
 (1.267,.33),(1.605,-.38),(1.70,.02),(1.9,-.05),(2.06,.31),(2.28,.83),
 (2.65,.03),(2.9,0.)]
YAW=[
 (-1.,-.53),(-.62,-.68),(-.39,-.68),(-.26,-.36),
 (0.,-.63),(.120,-1.17),(.222,-2.23),(.318,-2.06),(.43,-2.61),
 (.62,-2.25),(.72,-2.17),(.93,-1.02),(1.16,-.28),(1.35,-.71),
 (1.62,.0),(1.72,-.22),(1.92,.0),(2.06,.16),(2.22,-.05),
 (2.37,.32),(2.50,-.09),(2.72,.25),(2.9,.0)]

PIVOT=body([.80,2.60,15.30])
REST=body([4.404,.5,13.32])
V0=FT*np.array([2.1*np.cos(PIVOT.as_euler('xyz')[2]),
                2.1*np.sin(PIVOT.as_euler('xyz')[2]),-1.7])
D=np.array([-1.,-1.,1.])
FPS=24
def ease(v):
    x=np.clip(v,0,1)
    return x*x*(3.-2.*x)

def angles(r):
    q=Rotation.from_euler('z',-.3,degrees=True)*r
    o,m,i=q.as_euler('zxy',degrees=True).T
    return np.stack([i,-m,o+90.],axis=-1)

def history(j,verbose=False):
    # Integrate in the rotating vehicle frame. Smoothly absorb residual
    # chart reading/zero errors rather than snapping to the final gimbals.
    t=np.arange(-24*8,72*8+1)/(FPS*8.)
    x=(t[1:]+t[:-1])*.5
    w=np.stack([PchipInterpolator(*np.array(v).T)(np.clip(x,-1,2.9))
                for v in (PITCH,ROLL,YAW)],axis=-1)*D
    inc=Rotation.from_rotvec(np.deg2rad(w)/192.).as_matrix()
    q=np.zeros((len(t),3,3))
    mid=24*8
    q[mid]=PIVOT.as_matrix()
    for i in range(mid,len(x)):q[i+1]=q[i]@inc[i]
    for i in reversed(range(mid)):q[i]=q[i+1]@inc[i].T
    r=Rotation.from_matrix(q)
    err=(r[-1].inv()*REST).as_rotvec()
    if verbose:print('Angular closure residual, deg',np.rad2deg(err))
    r=r*Rotation.from_rotvec(ease((t-.04)/.92)[:,None]*err)
    # Ignore rate changes comparable to the gyro trace thickness once
    # the load has settled. Remove the motion over the next half second.
    r=r*Rotation.from_rotvec(ease((t-.85)/.60)[:,None]*(r.inv()*REST).as_rotvec())
    # Join the TRW interpolation in the half second before take-up.
    ix=np.clip((j-317+24)*8,0,len(t)-1)
    a=r[ix]
    _,lead=at_j(np.minimum(j,317))
    lead=Rotation.from_quat(np.roll(lead,-1,axis=1))
    return lead*Rotation.from_rotvec(ease((j-301)/13)[:,None]*(lead.inv()*a).as_rotvec())

def print_history():
    j=np.arange(294,388)
    q=history(j,True)
    v=(q[:-1].inv()*q[1:]).as_rotvec(degrees=True)*D*FPS
    for k in (300,304,306,309,311,314,316,317,318,319,320,323,326,328,330,331,333,339,345,353,375,385):
        i=int(k-j[0])
        print(k,'IMO',angles(q[i]).round(2),'ω',v[i].round(2))



# Front (+Z), left (-Y), aft (-Z), right (+Y). The poses of the last
# two pads are less certain. Use the start of rate recovery for timing.
CONTACT=np.array([2,12,11,0])
NAMES=['Front','Left','Aft','Right']
H=np.array(leg.H)
B=np.array(leg.B)
P=H+(B-H)*(1.-leg.PORTION)
LEN=leg.LENGTH
PIN=np.array([[-.155,0,0],[.155,0,0]])
K=np.array([leg.K,leg.K])*np.array([[-1,1,1],[1,1,1]])
L0=np.linalg.norm(K-P-PIN,axis=1)
AXES=Rotation.from_euler('z',np.arange(4)[:,None]*90.,degrees=True).as_matrix()
RING=.274
NORMAL=REST.apply([0,0,1.])
UP=np.array([0.,0.,1.])
# Table V, extension in right/left order. First member of front pair
# has no photo. Last member of aft pair conflicts with all simulations.
ROGERS=np.array([[0,4.0],[3.2,0],[2.5,4.5],[2.8,.5]])*.0254
UNCERT=np.array([[1.3,1.6],[1.4,1.25],[1.25,4.1],[.36,.45]])*.0254
# Soft model comparison, not an additional observation. Table 6,
# Rogers and Zupp simulators, nearest 0.1 inch.
MODELS=.0254*np.array([[0,2.9],[1.2,1.3],[2.35,.1],[2.6,.85]])

def norm(x):
    return np.sqrt((x*x).sum(axis=-1))

def legs(ab):
    """Universal at fixed upper hinge, no primary compression. Solve
    the socket on its sphere. The two clevis pins rotate with the ram.
    """
    arm=np.zeros((*ab.shape[:-1],3))
    arm[...,0]=ab[...,0]
    arm[...,1]=B[1]-H[1]-ab[...,1]
    arm[...,2]=-np.sqrt(LEN**2-(arm[...,:2]**2).sum(axis=-1))
    # Minimum rotation applied to the pin axis.
    u=(B-H)/LEN
    w=arm/LEN
    v=np.cross(u,w)
    d=np.zeros_like(v)
    d[...,0]=1.
    vd=np.cross(v,d)
    d+=vd+np.cross(v,vd)/(1.+(u*w).sum(axis=-1,keepdims=True))
    clevis=H+arm*(1.-leg.PORTION)
    stroke=norm(clevis[...,None,:]+d[...,None,:]*PIN[:,0,None]-K)-L0
    return H+arm,stroke

def table(t,s):
    a=CubicSpline(t,np.eye(len(t)),bc_type='clamped')
    return a(np.clip(s,t[0],t[-1]))

def diff(x):
    return x[1:]-x[:-1]

class Impact:
    """Small inverse animation solve. Angular motion supplied by gyro
    integration. Balance inertial acceleration, smooth load transfer,
    surface non-penetration before load, collapse and skid measurements.
    Traction is a soft limit. Soil can develop lateral bearing resistance.
    This is not a predictive multibody or regolith dynamics simulator.
    """
    def __init__(self,order=1):
        j=np.arange(0,73)
        self.j=j
        q=history(j+317)
        m=q.as_matrix()
        self.q=q
        self.axes=m[:,None]@AXES
        self.cg=q.apply(CG)
        self.up=m[:,:,2]
        self.tips=RING*norm(np.cross(self.up,NORMAL))
        self.s=j[:,None]-CONTACT[None,:]
        nodes=np.r_[0,2,4,7,10,12,14,16,19,23,27,33,40,53,62,72]
        # Positions given in the final local tangent frame. Set the
        # velocity exactly at load onset and zero after the last sample.
        self.b=table(nodes,j)
        self.drift=CubicSpline(nodes/FPS,np.zeros((len(nodes),3)),
             bc_type=((1,V0),(1,np.zeros(3))))(j/FPS)
        self.n=len(nodes)
        self.nodes=nodes
        self.strut=np.array([table(np.array([0,2,4,7,10,13,16,19,22,26,30]),s)[:,1:] for s in self.s.T])
        self.h=self.strut.shape[-1]
        self.order=order
        self.loaded=self.s>=0
        self.c=np.arange(4)
        self.load=(CONTACT,self.c)
        self.samples=(self.s>=0)&(self.s<=22)
        # Reference shape of the pressure sink. It is intentionally soft:
        # the compression duration differs for each foot in the solve.
        self.crush=ease(self.s/np.array([8,3,4,7]))
        self.gravity=G*UP
        # Approximate thrust tail-off in Ali fig. 2, only used to
        # regularise CG loads. Flight computer stop is a distinct cue.
        self.aexp=(1.-ease((j[:,None]/FPS-.008)/.22))*G*self.up-self.gravity
        self.aexp=self.aexp[1:-1]
        self.rtable=table(np.array([0,6,10,13,16,19,24,29,36]),j)[:,:-1]

    def rot(self,x):
        return self.rtable@x[-24:].reshape(8,3)
    def attitude(self,x):
        return self.q*Rotation.from_rotvec(np.deg2rad(self.rot(x)))
    def state(self,x):
        q=self.attitude(x)
        axes=q.as_matrix()[:,None]@AXES
        root=x[:3*self.n].reshape(-1,3)
        ab=np.einsum('ijk,ikl->jil',self.strut,x[3*self.n:-24].reshape(4,self.h,2))
        cg=self.b@root+self.drift
        sole,stroke=legs(ab)
        pos=cg-q.apply(CG)
        floor=pos[:,None]+np.einsum('tjrs,tjs->tjr',axes,sole-.10*UP)
        return pos,cg,sole,stroke,floor

    def errors(self,x):
        p,c,sole,stroke,f=self.state(x)
        a=diff(diff(c))*FPS**2
        v=diff(c)*FPS
        rho=a-self.aexp
        n=rho@NORMAL
        friction=rho-n[:,None]*NORMAL
        d=f[1:]-f[:-1]
        ux=d@NORMAL
        sh=d-ux[...,None]*NORMAL
        skid=norm(sh)*(self.s[:-1]>=0)
        path=skid.sum(0)
        h=(f@NORMAL)-self.tips[:,None]
        first=h[self.load]
        sink=first-h
        height=sink[-1]
        strain=diff(stroke)
        ds=f[-1]-f[self.load]
        rot=self.rot(x)
        gross=f-f[self.load]
        across=gross-(gross@NORMAL)[...,None]*NORMAL
        hi=(norm(across)*self.loaded)
        return np.concatenate([np.asarray(r).ravel() for r in [ (stroke[-1,3]-ROGERS[3])/.008,
            rot[0]/.114,rot[19]/.14,
            rot[:33:4]/.20,diff(rot)[:30]*FPS/.46,
            diff(diff(rot))[:29]*FPS**2/10.,
            p[-1,:2]/.00008,
            (p[-1,2]+.070)/.014,
            (v[0]-V0)*48./np.array([.37,.37,.42]),
            v[-1]/.012,
            v[20:]/.083,
            a/2.4,diff(a)/.82,
            np.minimum(n-.025,0.)/.16,
            np.maximum(norm(friction)-.54*n,0.)/.32,
            # No jump in CG speed through contact.
            np.maximum(norm(v[:,:2])-.644,0.)/.008,
            # Settlement and local plane. Touch at a sole edge.
            (height-.041)/.010,
            (first-.016)/.020,
            np.maximum(sink[-1]-.053,0.)/.0035,
            np.minimum(sink[-1]-.024,0.)/.004,
            np.maximum(sink+.002,0.)[~self.loaded]/.0018,
            ((sink-self.crush*height)[self.loaded])/.018,
            np.minimum(sink-.003,0.)[self.s>0]/.0018,
            np.maximum(sink-.073,0.)[self.loaded]/.005,
            np.minimum(diff(sink),0.)[self.loaded[:-1]]/.006,
            # Tensile stroke at each of eight secondary dampers.
            (stroke[-1,:,::self.order]-ROGERS)/UNCERT*2.1,
            (stroke[-1,:,::self.order]-MODELS)/.027,
            np.minimum(stroke,0.)/.0018,
            np.minimum(strain,0.)/.0015,
            np.maximum(strain-.025,0.)/.006,
            diff(strain)/.0042,
            # A soft photographic constraint on total skid after contact.
            np.maximum(path-.092,0.)/.009,
            np.maximum(hi-np.array([.073,.070,.066,.070]),0.)[self.loaded]/.004,
            np.maximum(norm(ds[:,:2])-np.array([.072,.070,.067,.068]),0.)/.003,
            path/.072,skid/.012,
            (c[48:]-c[-1])/.00025,
            (ds[3,:2]-np.array([.022,-.054]))/.006,
            (ds[2,:2]-np.array([.009,-.03]))/.035,
            np.minimum(sh[:,3]@np.r_[.264,-.964,0.],0.)/.003,
            (f[-1]@NORMAL+.031)/.015] ])

    def init(self):
        j=self.nodes/24.
        c=self.cg[0]+np.array([.06,.148,.239])
        end=self.cg[-1]-UP*.084
        start=CubicSpline([0,.7,1.5],np.array([c,.03*c+.97*end,end]),bc_type=((1,V0),(1,UP*0)))
        pins=np.zeros((4,self.h,2));pins[:,:,1]=np.linspace(.01,.094,self.h)
        return np.r_[start(np.minimum(j,1.5)).ravel(),pins.ravel(),np.zeros(24)]

    def solve(self,start=None,maxeval=84):
        opt=least_squares(self.errors,self.init() if start is None else start,
                          max_nfev=maxeval,ftol=2.e-6)
        return opt.x

    def report(self,x,full=False):
        p,c,shoe,st,f=self.state(x)
        a=diff(diff(c))*FPS**2
        v=diff(c)*FPS
        d=f[1:]-f[:-1]
        u=d-(d@NORMAL)[...,None]*NORMAL
        h=f@NORMAL-self.tips[:,None]
        sink=h[self.load]-h
        thrust=a-self.aexp
        reaction=thrust@NORMAL
        mu=norm(thrust-reaction[:,None]*NORMAL)
        print('cost',np.linalg.norm(self.errors(x)).round(3),
              'p0',p[0].round(4),'rest',p[-1].round(4),'cg shift',(c[-1]-c[0]).round(4))
        print('first mm',np.round(h[self.load]*1000,2),'settle',np.round(h[-1]*1000,1))
        print('sink mm',np.round(sink[-1]*1000,1),'peak',np.round((sink*self.loaded).max(0)*1000,1))
        print('slip mm',np.round(np.sum(norm(u)*self.loaded[:-1],axis=0)*1000,1),
              'shift mm',np.round((f[-1]-f[self.load])[:,:2]*1000).astype(int).tolist())
        print("peak from first mm",np.round((norm(f-f[self.load]-((f-f[self.load])@NORMAL)[...,None]*NORMAL)*self.loaded).max(0)*1000,2))
        print("angular residuals",self.rot(x)[0].round(2),np.abs(self.rot(x)).max(0).round(2),"peak dps",(norm(diff(self.rot(x)))*FPS).max().round(2))
        print('Strut R/L mm' ,np.round(st[-1,:,::self.order]*1000).astype(int).tolist())
        if full:
            for j in range(0,26):
                print(j,*v[j].round(2),'decel',*a[j].round(1),'load',round(reaction[j],2),
                      'shear',round(mu[j],2),'sink',*(sink[j]*1000).round(1))

def solution(s,x):
    post,cg,balls,stroke,f=s.state(x)
    q=s.attitude(x)
    # The last measurable attitude fluctuation is near J349. Settle
    # the last fraction of a millimetre over 12 frames. Hold for inserts.
    post[:,:2]-=post[-1,:2]
    hold=ease((s.j-31)/12.)
    post=post+(post[-1]-post)*hold[:,None]
    j=np.arange(-4,317)
    base,old=at_j(np.r_[j,317])
    old=Rotation.from_quat(np.roll(old,-1,axis=1))
    before=base+old.apply(CG)
    delta=(post[0]+q[0].apply(CG))-before[-1]
    u=np.clip((j-145)/172.,0.,1.)
    w=u**3*(10.-15.*u+6.*u**2)
    angle=history(j)*Rotation.from_rotvec(ease((j-301)/16.)[:,None]*np.deg2rad(s.rot(x)[0]))
    base=before[:-1]+w[:,None]*delta-angle.apply(CG)
    # The lower surface on a raw 1.70 m boom reaches the near grade
    # within two frames. A small smooth correction during J165..317
    # places first load on the south probe at the contact lamp and
    # carries its gouge inside the exit radius (AS11-40-5921).
    adjust=np.array([-.030,.342,-.018])
    zero=np.zeros(3)
    bounds=[(1,zero),(2,zero)]
    correction=make_interp_spline([105.,235.,317.],[zero,adjust,zero],k=5,
                                 bc_type=(bounds,bounds))(np.clip(j,105.,317.))
    base+=correction
    handoff=(w[:,None]*delta+correction)[:301+4]
    angle=Rotation.concatenate([angle,q])
    pos=np.vstack((base,post))
    j=np.arange(-4,390)
    xyz=angle.as_euler('xyz',degrees=True)
    w=(angle[:-1].inv()*angle[1:]).as_rotvec(degrees=True)*FPS*D
    ball=np.concatenate([np.broadcast_to(B,(len(base),4,3)),balls])
    shoe=pos[:,None]+np.einsum('tjrs,tjs->tjr',angle.as_matrix()[:,None]@AXES,ball-.1*UP)
    velocity=diff(pos+angle.apply(CG))*FPS
    impact=int(np.where(j==317)[0][0])
    print('CHECK approach speed',velocity[impact-1], 'root',pos[impact],'angles',xyz[impact])
    print('peak rates',w[impact:,0].max(),w[impact:,1].min(),w[impact:,2].min())
    print('leg reset, maximum translation after J353',np.abs(post[36:]-post[-1]).max())
    assert np.linalg.norm(velocity[impact-1]-V0)<.005
    assert np.max(np.abs(ball[-1]-ball[-10]))<1.e-8
    assert abs(w[impact+17:,0]).max()<2.
    assert np.max(np.abs(velocity[impact+36:]))<.011
    return dict(j=j,site=pos,angle=xyz,ball=ball,shoe=shoe,stroke=stroke,
                contact=CONTACT+317,loaded=shoe[impact+CONTACT,np.arange(4)],
                cg=pos+angle.apply(CG),target=V0,rate=w,params=x,handoff=handoff)

def main():
    s=Impact()
    x=s.solve()
    s.report(x)
    d=solution(s,x)
    np.savez_compressed(DATA/'touch.npz',**d)
    print(DATA/'touch.npz')

if __name__=='__main__':main()
