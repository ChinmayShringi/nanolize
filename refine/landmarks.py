"""Combine LM-5 sight lines with the gimbals and radar observations.

No image or tracking library is needed at render time. The state vector
augments the trajectory splines by a six-parameter camera and estimates
smooth corrections to attitude *inside* the two long gaps in the cards.
"""
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import solve as dense

from solve_descent import PathFit,body,CG,G,VERTICAL,attitude,TOUCH,J1,DATA
from compare_dac import unpack,cam,project,INITIAL,EYE,time

GAPS=((2649.215,2666.195,11),(2697.215,2707.215,7))
COLUMNS=sum(q[2] for q in GAPS)
# The first dropout immediately follows a rapid pitch input. Resolve the
# deceleration at its leading edge with a slightly denser first interval.
BASIS=[CubicSpline(a+(b-a)*np.linspace(0.,1.,n+2)**(1.2 if k==0 else 1.),
                   np.pad(np.eye(n),((1,1),(0,0))),bc_type='clamped')
       for k,(a,b,n) in enumerate(GAPS)]
# A 10 mm Kern lens with a 54.9 degree gate. The perspective transfer
# has a ~580-pixel long dimension before the diamond was outer-cropped.
PRIOR=np.array([12.,61.,-8.,558.,.25,.12])
WIDTH=np.array([4.,4.,6.,10.,.8,.68])


def coefficients(t):
    return np.concatenate([M(np.clip(t,a,b)) for M,(a,b,n) in zip(BASIS,GAPS)],axis=-1)


class Gimbals:
    def __init__(self):
        self.source=attitude()
        self.x=self.source.x
        self.increment=np.zeros((COLUMNS,3))

    def __call__(self,t):
        return self.source(t)+coefficients(t)@self.increment


class Landmarks:
    def __init__(self,table):
        self.table=table
        self.t,self.uv,self.P,self.ncc=unpack(table)
        self.dim=COLUMNS*3+6
        self.gimbals=Gimbals()
        self.mean=np.r_[PRIOR,np.zeros(self.dim-6)]
        self.param=np.r_[INITIAL,np.zeros(self.dim-6)]
        self.width=np.r_[WIDTH,np.tile([2.3,1.8,.92],COLUMNS)]
        self.penalty=self.regular()
        self.costs=[]

    def regular(self):
        # No allowance outside the source gaps. Resist angular rate
        # changes inside them, especially about the LM's vertical axis.
        weight=np.diag(1./self.width)
        v=[]
        for M,(a,b,n) in zip(BASIS,GAPS):
            x=np.arange(a,b,.4)
            a2=np.column_stack([Q(np.clip(x,l,r),2)*((x>=l)&(x<=r))[:,None]
                                for Q,(l,r,w) in zip(BASIS,GAPS)])
            v.append(np.kron(a2,np.diag([1.,1.7,2.]))*.097)
        return np.vstack([weight,np.pad(np.vstack(v),((0,0),(6,0)))])

    def sight(self,fit,v,full=False):
        t=time(self.t,v)
        angle=self.gimbals.source(t)+coefficients(t)@v[6:].reshape(-1,3)
        q=body(angle,fit.delta)
        R=q.as_matrix()@cam(v[:3])
        b=fit.b(t)
        u=(self.uv-360.)/v[3]
        # Each film measurement defines two planes sharing the ray.
        axes=R.transpose(0,2,1)
        normals=axes[:,:2]-u[:,:,None]*axes[:,2:]
        offset=self.P-q.apply(EYE-CG)
        base=offset-b@fit.u
        error=np.einsum('ijk,ik->ij',normals,base)
        if not full:return error
        J=(normals[:,:,:,None]*b[:,None,None,:]).reshape(2*len(t),3*fit.n)
        distance=np.einsum('ij,ij->i',axes[:,2],base)
        return error,np.pad(J,((0,0),(0,2))),distance

    def adjust(self,fit,times):
        d=coefficients(times)
        base=self.gimbals.source(times)
        b=fit.b(times,2)
        vert=G+(b@fit.u)[:,2]
        sigma=(.022+.030*np.any(d!=0.,axis=1))/np.sqrt(np.diff(times).mean())
        def tan(v):
            g=body(base+d@v[6:].reshape(-1,3),fit.delta).apply(VERTICAL)
            return g[:,:2]/g[:,2:]
        v=self.param
        ref=tan(self.mean)
        delta=tan(v)-ref
        eps=1.e-4
        basis=np.eye(len(v))
        grad=np.stack([(tan(v+eps*e)-ref-delta)/eps for e in basis],axis=-1)
        scale=(vert/sigma)[:,None]
        return (delta.T*scale[:,0]).ravel(),(grad*scale[:,None,:]).transpose(1,0,2).reshape(-1,len(v))

    def least_squares(self,fit,A,times,iteration):
        n=fit.n*3+2
        if fit.u is None:return np.linalg.lstsq(A[:,:-1],A[:,-1],rcond=None)[0]
        direct=np.r_[fit.u.T.ravel(),fit.upper]
        v=self.param
        f,J,rho=self.sight(fit,v,True)
        eps=.0003
        d=np.stack([((self.sight(fit,v+dv)-f)/eps).ravel()
                    for dv in np.eye(len(v))*eps],axis=1)
        # Weight a *field*, not every overlapping patch independently.
        # DTM uncertainty and exposure timing add a common image shift.
        spread=.17+.0046*rho
        w=(.50+self.ncc)/1.34
        dist=np.linalg.norm(f,axis=1)/spread
        scale=max(1.9,12.-2.*iteration)
        w/=np.sqrt(1.+(dist/scale)**2)
        count=np.unique(self.t,return_inverse=True,return_counts=True)
        w/=np.sqrt(count[-1][count[-2]])*.86
        w/=spread
        B=np.column_stack([J,-d])*np.repeat(w,2)[:,None]
        rhs=(f*w[:,None]).ravel()
        C=np.pad(A[:,:-1],((0,0),(0,self.dim)))
        h=A[:,-1]-A[:,:-1]@direct
        bias,sensitivity=self.adjust(fit,times)
        for i in (0,1):
            k=len(times)
            a=i*(k+1)
            h[a:a+k]+=bias[i*k:i*k+k]
            C[a:a+k,n:]-=sensitivity[i*k:i*k+k]
        D=np.pad(self.penalty,((0,0),(n,0)))
        H=C.T@C+B.T@B+D.T@D
        g=C.T@h+B.T@rhs+D.T@self.penalty@(self.mean-v)
        dx=dense(H,g,assume_a='pos')
        self.param=v+dx[n:]
        self.gimbals.increment=self.param[6:].reshape(-1,3)
        self.costs.append([float(np.median(dist)),float(np.linalg.norm(dx))])
        return direct+dx[:n]


def solve(folder,verbose=True):
    m=np.loadtxt(folder/'landmarks.csv',delimiter=',',skiprows=1)
    hold=((m[:,0]-139.)//4%5)==3
    fit=PathFit().solve()
    baseline=metrics(m,INITIAL,fit)
    control=Landmarks(m[~hold])
    fit.solve(niters=11,control=control)
    fit.gimbals=control.gimbals
    view=control.param[:6]
    final=metrics(m,view,fit)
    errors=fit.errors()
    medians=np.array([np.median(np.abs(e)) for e in errors])
    res={'trained':int((~hold).sum()),'held_out':int(hold.sum()),
         'initial':INITIAL.tolist(),'fit':view.tolist(),
         'interpolated_additions_deg':control.gimbals.increment.tolist(),
         'before_px':summary(baseline[hold]),'held_out_px':summary(final[hold]),
         'trained_px':summary(final[~hold]),'observed_median_abs':medians.tolist(),
         'epochs':control.costs}
    (folder/'sight.json').write_text(json.dumps(res,indent=2)+'\n')
    np.savetxt(folder/'reprojections.csv',np.c_[m[:,0],hold,baseline,final],fmt='%.5f',
               header='field,held_out,initial_u,initial_v,final_u,final_v',comments='',delimiter=',')
    if verbose:
        print('Optics',view.round(4),'gaps',control.gimbals.increment.round(2).tolist())
        print('Radar',medians.round(3),'holdout reprojection before and after',
              np.round(res['before_px'],3),np.round(res['held_out_px'],3),
              'train',np.round(res['trained_px'],3))
        print(np.round(control.costs[-1],4))
    return fit,control


def summary(v):
    return np.percentile(np.linalg.norm(v,axis=1),[25,50,75,90,95,99]).tolist()


def metrics(m,v,fit):
    t,uv,P,w=unpack(m)
    return project(P,t,v,fit)-uv


def export(fit,control):
    """A render-ready table in m, GET s, scalar-first quaternions."""
    t=TOUCH-np.arange(0,15601,dtype='f8')[::-1]/96.
    base=fit.position(t)
    R=fit.q(t)
    q=R.as_quat()[:,[3,0,1,2]]
    eye=control.param[:6]
    assert np.min(np.sum(q[1:]*q[:-1],axis=1))>.99999
    assert t[0]>fit.start and t[0]<2577.9
    assert np.min(np.diff(base[:,2]))>-.12
    assert np.max(np.linalg.norm(fit.velocity(t),axis=1))<36.
    np.savez_compressed(DATA/'descent.npz',epoch=t[0],period=1./96.,j1=J1,
                        site=base,q=q,angles=fit.gimbals(t),cg_v=fit.velocity(t),
                        lens=eye,dac_origin=EYE,dac_axes=cam(eye[:3]))


if __name__=='__main__':
    from solve_descent import inspect
    fit,control=solve(Path('out/refine/qa/nav'))
    inspect(fit)
    export(fit,control)
