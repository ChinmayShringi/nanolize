"""Fit an ENU flight path to the LM-5 gimbals, LR words and terminal data.

Offline only. The TRW cards are transcription-quality readings from Appendix D,
PDF pp.135-142, not a machine-readable PCM stream. Times in the tables are
UTC, angles are in degrees (negatives folded from 360), LR units ft or ft/s.
"""
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.integrate import cumulative_trapezoid
from scipy.spatial.transform import Rotation

DATA=Path(__file__).resolve().parent/'data'
TOUCH=45*60+39.9
J1=TOUCH-316/24
G=1.622
FT=.3048


def cards():
    a=np.genfromtxt(DATA/'imu.csv',delimiter=',',skip_header=1,
                    dtype='i4,i4,f8,f8,f8,f8,U1,f8')
    t=28*60+a['f1']*60+a['f2']
    assert len(a)==142 and np.all(np.diff(t)>0)
    return t,np.stack([a[k] for k in ('f3','f4','f5')],axis=1),a['f6'],a['f7']*FT


def body(angles,delta=.3):
    """Body mesh into east, north, up. LM X is mesh +z, Y -x and Z -y.

    Klumpp R-695 stable member sequence. Extrinsic Z, X, Y. A local
    azimuth correction belongs on the left of the 3-gimbal rotation.
    """
    i,m,o=np.asarray(angles).T
    rot=Rotation.from_euler('zxy',np.stack((o-90.,-m,i),axis=-1),degrees=True)
    return Rotation.from_euler('z',delta,degrees=True)*rot

from scipy.interpolate import BSpline, RegularGridInterpolator

# Approximate CG height per NASA reconstruction, Table 1. The loading
# evolves during powered flight. The CG is assumed on-axis for the short
# approach, and the trim and lever arm remain estimates.
CG=np.array([0.,0.,3.62])
ANTENNA=np.array([1.467,1.497,1.0275])
# The original vehicle's local origin is in the plane of the sole bottoms.
P0=np.array([.034,.415,.238])
AZIMUTH=.3
VERTICAL=np.array([0.,0.,1.])
MOUNT=Rotation.from_euler('xyz',[2.94/60.,0.,-(5+49.23/60.)],degrees=True)
ANTENNA_AXES=MOUNT.apply([[0.,0.,1.],[-1.,0.,0.],[0.,-1.,0.]])
RANGE=MOUNT.apply(Rotation.from_euler('x',20.38,degrees=True).apply(-VERTICAL))


def attitude():
    t,a,*_=cards()
    # The 39.215 and 40.387 s cards straddle impact. Do not interpolate a
    # fictitious slow rotation between them. Read the inner and outer
    # extrema from Figures 5-13 and 16 on their common GET clock.
    add=np.array([[39.54,.37,2.69,15.625],[39.9,.679,2.52,15.30]])
    return PchipInterpolator(np.r_[t[:-1],2700.+add[:,0]],np.r_[a[:-1],add[:,1:]])


class PathFit:
    """Joint linear least squares for centre of mass coordinates.

    Unknowns are three spline coefficient vectors and two mean trim
    corrections. The fit penalises lateral accelerations unexplained by
    the measured attitude, allows residual trim and RCS, and damps jerk.
    Range observations are evaluated over the current pierce point with
    progressively updated DTM height. This is an offline cinematic
    reconstruction, not the mission's best-estimated trajectory.
    """
    def __init__(self,delta=AZIMUTH,step=2.3):
        self.delta=delta
        self.gimbals=attitude()
        self.start=self.gimbals.x[0]
        k=4
        knots=np.r_[np.full(k+1,self.start),np.arange(self.start+step,TOUCH-1,step),np.full(k+1,TOUCH)]
        self.n=len(knots)-k-1
        self.b=BSpline(knots,np.eye(self.n),k)
        self.u=None
        self.upper=np.zeros(2)
        t,a,axis,value=cards()
        v=(axis!='r')&(t<=2722.33)
        self.v_time=t[v]
        self.v_value=value[v]
        self.v_axis=axis[v]
        self.v_dir=self.q(t[v]).apply(ANTENNA_AXES[['xyz'.index(k) for k in self.v_axis]])
        self.v_offset=(self.q(t[v]+.06).apply(ANTENNA-CG)-self.q(t[v]-.06).apply(ANTENNA-CG))/.12
        r=(axis=='r')&(t<=2727.3)
        self.r_time=t[r]
        self.r_value=value[r]
        self.r_pt=self.q(t[r]).apply((ANTENNA-CG)+value[r,None]*RANGE)
        # Expand beyond the render's dense grid using the outer samples
        # only during the earliest high-altitude LR observations.
        with np.load(DATA/'tranquility.npz') as m:
            self.terrain=RegularGridInterpolator((m['north'],m['east']),m['height_mm']*.001,
                                                 bounds_error=False,fill_value=0)
            self.bounds=[float(m['east'].min()),float(m['east'].max())]
        with np.load(DATA/'range.npz') as m:
            self.coarse=RegularGridInterpolator((m['north'],m['east']),m['height'])

    def q(self,t):
        return body(self.gimbals(t),self.delta)

    def position(self,t):
        return self.b(t)@self.u-self.q(t).apply(CG)

    def velocity(self,t):
        return self.b(t,1)@self.u

    def range_z(self):
        if self.u is None:return np.zeros_like(self.r_value)
        hit=self.b(self.r_time)@self.u+self.r_pt
        xy=hit[:,[1,0]]
        w=np.clip((self.bounds[1]-hit[:,0])/50.,0.,1.)
        return w*self.terrain(xy)+(1.-w)*self.coarse(xy)

    def errors(self):
        hit=self.b(self.r_time)@self.u+self.r_pt
        vr=np.sum((self.velocity(self.v_time)+self.v_offset)*self.v_dir,axis=1)
        return vr-self.v_value,hit[:,2]-self.range_z()

    def solve(self,niters=6,control=None):
        n=self.n
        times=np.linspace(self.start,TOUCH,512)
        sep=np.diff(times).mean()
        gvec=self.q(times).apply(VERTICAL)
        tan=gvec[:,:2]/gvec[:,2:]
        acc=self.b(times,2)
        xyz=np.eye(3)
        def col(v,b):
            v=np.atleast_2d(v)
            b=np.atleast_2d(b)
            return np.pad((v[:,:,None]*b[:,None,:]).reshape(len(b),3*n),((0,0),(0,2)))
        reg=[]
        def put(w,rhs,sigma,l=reg):
            l.append(np.column_stack([w,np.broadcast_to(rhs,(len(w),))])/np.asarray(sigma).reshape(-1,1))
        sparse=np.logical_or((times>2649.)&(times<2666.3),(times>2697.)&(times<2707.3))
        for k in (0,1):
            w=col(xyz[k]-tan[:,k,None]*VERTICAL,acc)
            w[:,-2+k]=-1.
            put(w,tan[:,k]*G,(.022+.030*sparse)/np.sqrt(sep))
            put(np.eye(3*n+2)[[-2+k]],0.,.039)
        put(col(VERTICAL,acc),0.,.255/np.sqrt(sep))
        for k in (0,1,2):
            put(col(xyz[k],self.b(times,3)),0.,(.054 if k<2 else .088)/np.sqrt(sep))
        # Position and left/down terminal velocity at the LM reference
        # centre. Use the crew's horizontal left, not world due south.
        az=self.q(TOUCH).as_euler('xyz')[2]
        self.v0=FT*np.array([2.1*np.cos(az),2.1*np.sin(az),-1.7])
        end=P0+self.q(TOUCH).apply(CG)
        for k in (0,1,2):
            put(col(xyz[k],self.b(TOUCH)),end[k],.00001)
            put(col(xyz[k],self.b(TOUCH,1)),self.v0[k],.00001)
        def datum(t,i,value,sd):
            put(col(xyz[i],self.b(t)),value+self.q(t).apply(CG)[i],sd)
        # Independent, rounded verbal reports. Give the old splice an
        # uncertain horizontal prior. Do not constrain any old pitch key.
        for t,h in ((2581,750),(2606,400),(2626,300),(2647,250),(2656,220),(2664,200),
                    (2671,160),(2680,120),(2685,100),(2694,75),(2717,40)):
            datum(t,2,h*FT,.95+.025*h*FT)
        for i,(v,s) in enumerate(((2.,1.7),(3.,1.3),(5.7,.44))):
            datum(J1,i,v,s)
        datum(J1+246/24.,2,1.815,.024)
        # Antenna component observations are asynchronous and quantized.
        # Range has a footprint, the DTM has error, and loss of lock
        # produced two explicit gaps. Omit dubious terminal returns.
        vbase=col(self.v_dir,self.b(self.v_time,1))
        vtarget=self.v_value-np.sum(self.v_dir*self.v_offset,axis=1)
        vnoise=.111+.003*np.abs(self.v_value)
        rbase=col(VERTICAL,self.b(self.r_time))
        rnoise=.73+.006*self.r_value+1.6*(self.r_time<2593.)
        for iteration in range(niters):
            vv=vnoise
            rr=rnoise
            if self.u is not None:
                v,r=self.errors()
                vv=vv*np.sqrt(np.maximum(1.,np.abs(v)/(2.*vnoise)))
                rr=rr*np.sqrt(np.maximum(1.,np.abs(r)/(1.8*rnoise)))
            system=reg.copy()
            put(vbase,vtarget,vv,system)
            put(rbase,self.range_z()-self.r_pt[:,2],rr,system)
            A=np.concatenate(system)
            if control is not None:
                x=control.least_squares(self,A,times,iteration)
            else:
                x=np.linalg.lstsq(A[:,:-1],A[:,-1],rcond=None)[0]
            self.u=x[:-2].reshape(3,n).T
            self.upper=x[-2:]
        return self


def inspect(fit):
    err,he=fit.errors()
    print('Trim equivalent (deg)',np.degrees(fit.upper/G).round(3),
          'median absolute residual, m/s, m',np.round([np.median(np.abs(err)),np.median(np.abs(he))],3))
    for t in [2578,2581,2587,2596,2606,2610,2616,2626,2639,2647,2656,2664,
              2671,2685,2694,2702,2711,2717,2725,J1,2732,2736.98,TOUCH]:
        print('GET',round(t,2),'base',fit.position(t).round(2),'v',fit.velocity(t).round(2),
              'angles',fit.q(t).as_euler('xyz',degrees=True).round(1))


if __name__=='__main__':
    inspect(PathFit().solve())
