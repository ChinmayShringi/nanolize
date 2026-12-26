"""Trace the frusta of the flight cameras into the same selenographic frame."""
from pathlib import Path
import sys
import json
import bpy
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from shot import revise
import mare,formation
from aliases import ALIASES


def collect(scene,key):
    origin,n=formation.CUTS[key]
    cameras=[]
    cam=scene.camera
    x,y=np.mgrid[-1.:1.:251j,-1.:1.:145j]
    rays=np.column_stack((x.ravel(),y.ravel(),-np.ones(x.size)))
    ll=[]
    for f in sorted({1,n,*range(4,n,8)}):
        scene.frame_set(f)
        t=origin+(f-1.)/24.
        m=np.asarray(cam.matrix_world,dtype=float)
        d=cam.data
        w=36./d.lens
        assert d.sensor_width==36.
        mul=.5*w*np.array([1.,9/16])
        shift=w*np.array([d.shift_x,d.shift_y])
        uv=np.eye(3)
        uv[:2,:2]=np.diag(mul)
        uv[:2,2]=-shift
        screen=mare.rotation(t).T@m[:3,:3]@uv
        eye=mare.rotation(t).T@(m[:3,3]-mare.center(t))
        cameras.append([f,*eye,*np.linalg.inv(screen).ravel()])
        v=rays@screen.T
        v/=np.linalg.norm(v,axis=1)[:,None]
        h=-v@eye
        det=h**2-(eye@eye-(mare.R0+500.)**2)
        ok=(det>0)&(h>0)
        p=eye+v[ok]*(h[ok]-np.sqrt(det[ok]))[:,None]
        if len(p)>0:
            ll.append(np.degrees(np.stack([np.arctan2(p[:,1],p[:,0]),np.arctan2(p[:,2],np.hypot(p[:,0],p[:,1]))],axis=1)))
    if ll:
        points=np.vstack(ll)
        print(key,'en',points.min(0).round(3),points.max(0).round(3),flush=True)
    else:print(key,'EN',None,flush=True)
    return np.asarray(cameras)


if __name__=='__main__':
    args=sys.argv[sys.argv.index('--')+1:]
    src,dest=map(Path,args[:2])
    dest.mkdir(parents=True,exist_ok=True)
    mare.attach=lambda *args:None
    for key in args[2:] or formation.CUTS:
        file=next((src/ALIASES.get(key,key)).glob('*.blend'))
        bpy.ops.wm.open_mainfile(filepath=str(file.resolve()),use_scripts=False)
        revise(key,bpy.context.scene)
        np.save(dest/(key+'.npy'),collect(bpy.context.scene,key))
