"""Tie NAC M131494509LC to the LM-5 ENU grid using the stereo orthophoto.

Offline, input files optional for rendering. As the spacecraft was flying
south-to-north the first ~7k lines include West, Little West and the LM.
Use the first 78,000,001 bytes of the PDS3 CDR. A grid of local control
patches measures the residual terrain displacement in both instruments.
The image of the *modern* site is a control, never projected on the set.
"""
from pathlib import Path
import argparse
import hashlib
import json

import cv2
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import least_squares

from extract_site import read, NAC
from solve_descent import DATA

CDR='8804e8491fd18d653b978be7413b0cda1d1da6876d66bc74f0d49c9ebb03fadc'
OFF=5064
LIMIT=78000001
# First-order registration from large crater centres. Pixels per metre.
# Signs refer to CDR after 180 degree rotation of first 7600 rows.
SEED=np.array([[2182.8,5331.6],[2.36133,.0048],[.01956,-1.81036]])
HEIGHT_X=.132
HEIGHT_Y=.001


def clr(a,size):
    z=a-gaussian_filter(a,size)
    return z/(9.+np.sqrt(gaussian_filter(z*z,size*1.9)))


def img(a,x,y):
    return map_coordinates(a,[y,x],order=1)


def peak(r):
    j,i=np.unravel_index(np.argmax(r),r.shape)
    if min(i,j,r.shape[0]-j,r.shape[1]-i)<=1:return None
    def axis(a,b,c):return .5*(a-c)/(a-2*b+c-1.e-8)
    return i+axis(*r[j,i-1:i+2]),j+axis(*r[j-1:j+2,i]),r[j,i]


def fit_basis(e,n):
    x,y=e/750.,n/600.
    return np.stack([np.ones_like(x),x,y,x*x,x*y,y*y,x**3,x*x*y,x*y*y,y**3],-1)


class Sunrise:
    def __init__(self,folder,model=None):
        self.folder=Path(folder)
        raw=self.folder/'sun.img'
        with open(raw,'rb') as fp:
            if hashlib.sha256(fp.read(LIMIT)).hexdigest()!=CDR:
                raise ValueError('Unexpected June 18, 2010 NAC prefix')
        a=np.memmap(raw,mode='r',offset=OFF,dtype='<i2',shape=(7600,5064))
        self.a=np.clip(np.float32(a[::-1,::-1])*.535,0,266.)
        self.transform=None if model is None else np.asarray(model)
        with np.load(DATA/'tranquility.npz') as tile:
            self.h=tile['height_mm'].astype('f')*.001
            self.e0,self.n0=float(tile['east'][0]),float(tile['north'][0])

    def height(self,e,n):
        return img(self.h,(e-self.e0)*.5,(self.n0-n)*.5)

    def uv(self,e,n,h):
        u=SEED[0,0]+SEED[1,0]*(e+h*HEIGHT_X)+SEED[2,0]*(n+h*HEIGHT_Y)
        v=SEED[0,1]+SEED[1,1]*(e+h*HEIGHT_X)+SEED[2,1]*(n+h*HEIGHT_Y)
        if self.transform is not None:
            t=fit_basis(e,n)@self.transform
            u=u+t[...,0]
            v=v+t[...,1]
        return u,v

    def sample(self,e,n,h=None):
        return img(self.a,*self.uv(e,n,self.height(e,n) if h is None else h))

    def stereo(self):
        self.ortho,self.x0,self.y0,self.step=read(self.folder/'ortho.tif',NAC)
        def view(e,n):
            return np.float32(img(self.ortho,self.x0+e/self.step,self.y0-n/self.step))
        return view

    def measurements(self):
        # Opposite solar directions. Use high-pass contrast, invert the
        # afternoon signal. Screen out invalid terrain and self-shadow.
        ortho=self.stereo()
        for row,y in enumerate(range(-337,352,53)):
            for col,x in enumerate(range(-671,871,53)):
                n,e=np.mgrid[y+52:y-52:-.5,x-52:x+52:.5]
                a,b=clr(-ortho(e,n),7.),clr(self.sample(e,n),7.)
                r=cv2.matchTemplate(b,a[28:-28,28:-28],cv2.TM_CCOEFF_NORMED)
                t=peak(r)
                if t is None or t[2]<.29:continue
                yield (x,y,.5*(t[0]-28.),.5*(28.-t[1]),t[2],(col+2*row)%5)

    def solve(self,path):
        self.transform=None
        m=np.asarray(list(self.measurements()))
        xy=m[:,:2]
        held=m[:,-1]==0
        A=fit_basis(*xy.T)
        jac=SEED[1:]
        pri=m[:,2:4]
        fit=[]
        for k in [0,1]:
            def err(x):return ((A@x-pri[:,k])*m[:,4])[~held]
            fit.append(least_squares(err,np.zeros(A.shape[1]),loss='cauchy',f_scale=.164).x)
        self.transform=np.asarray(fit).T@jac
        residual=np.linalg.norm(pri-A@np.asarray(fit).T,axis=1)
        assert held.sum()>50 and np.median(residual[held])<.48
        data=dict(accepted=len(m),held_out=int(held.sum()),transform=self.transform.tolist(),
                  cdr=CDR,reference=NAC,median_ncc=float(np.median(m[:,4])),
                  held_out_m=np.percentile(residual[held],[50,90,95]).tolist(),
                  measured_residual_m=round(float(np.median(np.linalg.norm(pri,axis=1))),4))
        dest=Path(path)
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_text(json.dumps(data,indent=2)+'\n')
        np.savetxt(dest.with_name('controls.csv'),np.c_[m,residual],delimiter=',',
                   header='east,north,de,dn,ncc,partition,error_m',comments='',fmt='%.6f')
        print('Matched',len(m),'ncc',round(data['median_ncc'],3),
              'holdout 50,90,95',np.round(data['held_out_m'],3),flush=True)


if __name__=='__main__':
    opt=argparse.ArgumentParser()
    opt.add_argument('sources',type=Path)
    opt.add_argument('--fit',default='out/refine/qa/nav/sunrise.json')
    args=opt.parse_args()
    Sunrise(args.sources).solve(args.fit)
