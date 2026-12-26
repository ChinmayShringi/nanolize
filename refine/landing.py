"""Bridge from the offline IMU and gear solution to the native J builders.

No simulation, external dependencies or hooks are needed at render time.
All load, instrument, probe and soil keys are in the original 24 Hz J clock.
"""
from pathlib import Path
import math
import numpy as np

SIDES=('Front','Left','Aft','Right')
with np.load(Path(__file__).parent/'data'/'touch.npz') as f:
    TRACK={k:f[k] for k in f.files if k!='params'}
J=TRACK['j']
assert J[0]==-4 and J[-1]==389 and np.all(np.diff(J)==1)
XYZ=TRACK['site']
ANGLE=TRACK['angle']
SHOE=TRACK['shoe']
BALL=TRACK['ball']
CONTACT=dict(zip(SIDES,map(int,TRACK['contact'])))
XYZEND=tuple(XYZ[-1].tolist())
ROTEND=tuple(np.radians(ANGLE[-1]).tolist())
POSES=[(int(j),tuple(p),tuple(a)) for j,p,a in zip(J,XYZ.tolist(),ANGLE.tolist())]
START={side:tuple(float(v) for v in p) for side,p in zip(SIDES,TRACK['loaded'])}
END={side:tuple(float(v) for v in p) for side,p in zip(SIDES,SHOE[-1])}
SENSORS={}
PROBES=[]
EMISSION=[]

def ease(u):
    u=np.clip(u,0.,1.)
    return u*u*(3.-2.*u)

def matrix(xyz_deg):
    """Extrinsic XYZ, body to site."""
    a,b,c=np.radians(xyz_deg).T
    ca,cb,cc=np.cos([a,b,c])
    sa,sb,sc=np.sin([a,b,c])
    return np.array([[cb*cc,sa*sb*cc-ca*sc,ca*sb*cc+sa*sc],
                     [cb*sc,sa*sb*sc+ca*cc,ca*sb*sc-sa*cc],
                     [-sb,sa*cb,ca*cb]]).transpose(2,0,1)

ROT=matrix(ANGLE)
AXES=matrix(np.array([[0,0,i*90.] for i in range(4)]))
NORMAL=ROT[-1,:,2]
def at(j,values):
    k=float(max(0,min(len(J)-1,j+4)))
    i=min(int(k),len(J)-2)
    return values[i]+(values[i+1]-values[i])*(k-i)

def pose(j):
    return tuple(at(j,XYZ)),tuple(np.radians(at(j,ANGLE)))

def sole(side,j):
    return tuple(at(j,SHOE)[SIDES.index(side)]),tuple(at(j,ROT)[:,2])

def hinge(side,j):
    k=SIDES.index(side)
    return at(j,SHOE)[k]+at(j,ROT)@AXES[k]@np.array([0,.335,.014])

def bearing(side,j):
    return tuple(at(j,BALL)[SIDES.index(side)])

def height(x,y,xs,ys,z):
    i=np.clip(np.searchsorted(xs,x),1,len(xs)-1)
    k=np.clip(np.searchsorted(ys,y),1,len(ys)-1)
    a=np.clip((x-xs[i-1])/(xs[i]-xs[i-1]),0.,1.)
    b=np.clip((y-ys[k-1])/(ys[k]-ys[k-1]),0.,1.)
    return (1.-b)*((1.-a)*z[k-1,i-1]+a*z[k-1,i])+b*((1.-a)*z[k,i-1]+a*z[k,i])

def relief(xs,ys,z):
    """Grade within each sub-pixel foot patch. This is reconstructed
    soil below the orbital DEM resolution. Retain local undulations.
    """
    def patch(x,y,r):
        a,b=np.searchsorted(xs,[x-r,x+r])
        l,h=np.searchsorted(ys,[y-r,y+r])
        return xs[None,a:b],ys[l:h,None],z[l:h,a:b]
    for i,side in enumerate(SIDES):
        x,y,h=START[side]
        u,v,bed=patch(x,y,1.38)
        rr=np.hypot(u-x,v-y)
        normal=ROT[CONTACT[side]+4,:,2]
        gap=.274*np.linalg.norm(np.cross(normal,NORMAL))/NORMAL[2]
        rough=.0017*np.sin(18*u+6.4*v)*np.cos(23*v-.8*u)+.0007*np.sin(36*u-24*v)
        grade=h-gap-((u-x)*NORMAL[0]+(v-y)*NORMAL[1])/NORMAL[2]+rough
        grade+=(-.0004,-.0008,-.00065,.0004)[i]
        bed[:]+=ease((1.29-rr)/.76)*(grade-bed)
    # A wide undulation beneath the nozzle. When the legs take load
    # the root descends further than in the original insert.
    u,v,bed=patch(0.,0.,6.)
    bed[:]-=.028*np.exp(-(np.hypot(u,v)/1.64)**2)

def sensors(floor):
    """Drive each boom from its own tip's local patch of regolith.
    Use a small indentation on contact, then allow burial under the pad.
    The front strut, which carries the ladder, has no probe.
    """
    t=np.arange(236,354)
    path=[]
    SENSORS.clear()
    for k,side,sign in ((1,'Left',1),(2,'Aft',-1),(3,'Right',-1)):
        p=SHOE[t+4,k]
        mat=ROT[t+4]@AXES[k]
        hinge=p+mat[:,:,1]*.335+mat[:,:,2]*.014
        def tip(deg):
            a=np.radians(deg*sign)[:,None]
            return hinge+(np.sin(a)*mat[:,:,1]-np.cos(a)*mat[:,:,2])*1.70
        def distance(deg):
            a,b,h=tip(deg).T
            return h-floor(a,b)
        lo=np.full(len(t),5.)
        hi=np.full(len(t),90.)
        dist=distance(lo)
        start=int(t[np.flatnonzero(dist<.002)[0]])
        SENSORS[side]=start
        print('FEELER',side,'at',start,'J247 gap to surface',round(dist[11],4),
              'm',tip(lo)[start-236],flush=True)
        # Approach the surface from below so that the deployed boom
        # cannot oscillate at a shallow crossing with the terrain.
        for _ in range(18):
            mid=(lo+hi)*.5
            above=distance(mid)>(-.0018-.0092*ease((t-start)/16))
            hi=np.where(above,mid,hi)
            lo=np.where(above,lo,mid)
        a=(lo+hi)*.5
        a[t<start]=5.
        j=CONTACT[side]
        if side=='Right':
            # The loaded ram can lift the outer shoe past the dust as
            # the LM rocks back. Let the last degree follow the floor.
            a=np.maximum(a,np.maximum.accumulate(a)-1.65)
        else:
            a=np.maximum.accumulate(a)
            a+=(90.-a)*ease((t-j+2.)/6.)
        print('FEELER shape',side,np.round(a[[12,20,30,45,69,79,81,87,93,101]],1),
              'inner reach',round(np.linalg.norm(tip(a)[t>=start,:2],axis=1).min(),3),flush=True)
        path.append(sign*a)
    PROBES[:]=[(int(j),*angles) for j,angles in zip(t,np.stack(path,axis=-1).tolist())]

def surface(xs,ys,z):
    import attitude
    relief(xs,ys,z)
    def floor(x,y):return height(x,y,xs,ys,z)
    sensors(floor)
    take=J<=355
    src,tilt=attitude.footprint(XYZ[take],ROT[take,:,2],floor)
    EMISSION[:]=[tuple(v) for v in src.tolist()]
    print('TOUCH base',START,'settled',END,'emitter',EMISSION[-1],flush=True)

def dust(samples):
    j=np.arange(0,354)
    d=np.interp(j,[row[0] for row in samples],[row[2] for row in samples])
    return [(int(f),EMISSION[f+4],float(v)) for f,v in zip(j,d)]
