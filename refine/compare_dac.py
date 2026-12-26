"""Independent sight lines from the 16 mm descent transfer.

This is entirely offline. Read the ALSJ 720x720 diamond transfer at 30
frames/s. Redundant fields are ignored. Neither the DAC frames nor the
LRO radiance appear in the render.
"""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy.optimize import least_squares

from solve_descent import PathFit
from sunrise import Sunrise,peak

EYE=np.array([-.5253,-1.637,5.30])
INITIAL=np.array([11.56,60.7,-8.5,560.,.321,.37])
CLEAR=np.array([[251,188],[324,109],[619,359],[431,544],[329,428]],np.int32)


def cam(angles):
    a,b,w=np.radians(angles)
    s,c=np.sin,np.cos
    z=np.array([-s(a)*c(b),-c(a)*c(b),-s(b)])
    x=np.array([-c(a),s(a),0.])
    y=np.cross(z,x)
    return np.stack([x*c(w)+y*s(w),y*c(w)-x*s(w),z],axis=-1)


def time(t,p):
    return 2440.+t+p[4]+(t-210.)*p[5]/100.


def pose(t,p,path):
    g=time(t,p)
    R=path.q(g)
    return path.position(g)+R.apply(EYE),R.as_matrix()@cam(p[:3])


def project(xyz,t,p,path):
    o,r=pose(t,p,path)
    q=np.einsum('...ij,...i->...j',r,xyz-o)
    return 360.+p[3]*q[...,:2]/q[...,2:]


def hit(uv,t,p,path,area=None,iterations=5):
    o,r=pose(t,p,path)
    xy=(uv-360.)/p[3]
    vec=np.einsum('...ij,...j->...i',r,np.concatenate([xy,np.ones_like(xy[...,:1])],-1))
    z=0.
    for j in range(iterations):
        scale=(z-o[...,2])/np.minimum(-.05,vec[...,2])
        v=o+scale[...,None]*vec
        if area:
            z=area.height(v[...,0],v[...,1])
        else:
            z=path.terrain(v[...,[1,0]])
    return np.concatenate([v[...,:2],z[...,None]],-1)


def norm(a,s):
    b=np.float32(a)
    avg=cv2.GaussianBlur(b,(0,0),s)
    h=b-avg
    return h/np.sqrt(cv2.GaussianBlur(h*h,(0,0),s*1.15)+9.)


def pairs(frame,t,p,path,area):
    # Sample the local map on the film plane, including range relief.
    grid=np.mgrid[20:650:2,133:719:2][::-1].transpose(1,2,0)
    xyz=hit(grid,t,p,path,area)
    metric=area.sample(*np.moveaxis(xyz,-1,0))
    # Use a common two-pixel raster and band limit both images.
    b=norm(cv2.GaussianBlur(metric,(0,0),.87),5.)
    a=norm(cv2.GaussianBlur(frame,(0,0),1.65)[20:650:2,133:719:2],5.)
    mask=np.zeros_like(frame)
    cv2.fillConvexPoly(mask,CLEAR,1)
    mask=mask[20:650:2,133:719:2]
    result=[]
    for j in range(48,265,22):
        for i in range(55,233,22):
            h=20
            if mask[j-h:j+h,i-h:i+h].mean()<.966:continue
            u,v=i-h,j-h
            dx,dy=max(0,u-55),max(0,v-55)
            b0=b[dy:v+2*h+55,dx:u+2*h+55]
            corr=cv2.matchTemplate(b0,a[v:v+2*h,u:u+2*h],cv2.TM_CCOEFF_NORMED)
            k=peak(corr)
            if k is None or k[2]<.31:continue
            result.append([i,j,dx+k[0]+h,dy+k[1]+h,k[2]])
    if len(result)<5:return []
    a=np.asarray(result)
    xy=a[:,:2]*2+[133,20]
    coords=a[:,2:4]*2+[133,20]
    transform,inliers=cv2.estimateAffinePartial2D(xy,coords,ransacReprojThreshold=6.,
                                                    maxIters=200,confidence=.995)
    if transform is None or inliers.sum()<5:return []
    scale=np.linalg.norm(transform[0,:2])
    if abs(scale-1)>.18 or abs(transform[0,1])>.15:return []
    use=inliers.ravel().astype(bool)
    terrain=hit(coords[use],t,p,path,area)
    return np.column_stack([np.full(use.sum(),t),xy[use],terrain,a[use,4]])


def landmarks(source,folder,path,area):
    stream=cv2.VideoCapture(str(Path(source)/'land5.avi'))
    assert stream.get(cv2.CAP_PROP_FPS)==30.
    assert stream.get(cv2.CAP_PROP_FRAME_COUNT)==9000
    stream.set(cv2.CAP_PROP_POS_FRAMES,138*30)
    matches=[]
    for f in range(138*30,291*30):
        if not stream.grab():break
        if f%30:continue
        ok,img=stream.retrieve()
        assert ok
        r=pairs(img[:,:,1],f/30.,INITIAL,path,area)
        if len(r):matches.append(r)
    stream.release()
    m=np.concatenate(matches)
    np.savetxt(folder/'landmarks.csv',m,delimiter=',',comments='',fmt='%.6f',
               header='transfer_second,u,v,east,north,height,ncc')
    print(len(m),'pairs',len(matches),'fields',np.min(m[:,0]),np.max(m[:,0]),flush=True)
    return m


def unpack(m):
    return m[:,0],m[:,1:3],m[:,3:6],m[:,6]


def load_map(opt):
    area=Sunrise(opt.sources,json.loads((opt.folder/'sunrise.json').read_text())['transform'])
    path=PathFit().solve()
    name=opt.folder/'landmarks.csv'
    if opt.new or not name.exists():
        m=landmarks(opt.sources,opt.folder,path,area)
    else:
        m=np.loadtxt(name,delimiter=',',skiprows=1)
    return area,path,m


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('sources',type=Path)
    parser.add_argument('--folder',type=Path,default=Path('out/refine/qa/nav'))
    parser.add_argument('--new',action='store_true')
    args=parser.parse_args()
    cv2.setNumThreads(2)
    cv2.setRNGSeed(2307)
    area,path,m=load_map(args)
