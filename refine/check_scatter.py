"""Measure compact bright moving features in the KSC E-8 scan.

Neither a material classifier nor a 3-D velocimeter. Flakes, liquid sheets
and bright specular edges can all contribute. Pixel speeds assume an object
lies in the plane of the nearest bell and that the transfer contains every
exposure of a 500/s original. Reprojection uncertainty grows away from it.
"""
import json,sys
from pathlib import Path
from collections import deque

import cv2
import numpy as np
from scipy.spatial import cKDTree

from check_e8 import register


def detections(a,b,c):
    g=cv2.GaussianBlur(b,(3,3),.75)
    # Compact sharp features, brighter than both adjacent time samples.
    bg=cv2.GaussianBlur(g,(19,19),4.5)
    local=g.astype(np.int16)-bg
    peak=g.astype(np.int16)-np.maximum(a,c)
    ok=((local>17)&(peak>16)&(g>78)).astype('uint8')
    n,label,stats,centers=cv2.connectedComponentsWithStats(ok)
    keep=(stats[:,4]>=4)&(stats[:,4]<190)&(stats[:,2]<20)&(stats[:,3]<20)
    keep[0]=False
    return centers[keep],stats[keep,4]


def vectors(dets):
    # Select nearly uniform tracks with support in at least five
    # different exposures. A 1.25 px residual rejects most film grain.
    if any(len(p)==0 for p,_ in dets):return []
    mid,area=dets[2]
    one=dets[3][0]
    f,i=np.where(np.linalg.norm(mid[:,None]-one[None],axis=2)<10.)
    v=one[i]-mid[f]
    keep=np.linalg.norm(v,axis=1)>.57
    v,f=v[keep],f[keep]
    o=mid[f]
    err=np.zeros(len(f))
    xx=[]
    for k,(data,_) in enumerate(dets):
        a,j=cKDTree(data).query(o+(k-2)*v)
        xx.append(data[j])
        err+=a*a
    arr=np.asarray(xx)
    speed=np.tensordot(np.arange(-2,3)/10,arr,axes=1)
    midline=arr.mean(axis=0)
    rmse=np.sqrt(np.mean(np.sum((arr-midline-(np.arange(-2,3)[:,None,None]*speed))**2,-1),axis=0))
    best={}
    for k in err.argsort():
        if f[k] in best or err[k]>20 or rmse[k]>.87 or np.linalg.norm(speed[k])<.57:continue
        best[f[k]]=[*midline[k],*speed[k],float(rmse[k]),int(area[f[k]])]
    return list(best.values())


def main(src,meta,out):
    cv2.setNumThreads(2)
    ref=json.loads(meta.read_text())
    cal=ref['six_inch']
    cap=cv2.VideoCapture(str(src))
    def get(t):return round(ref['E8']['fps']*(cal['transfer_at_release_s']+(t-.30)/cal['ratio']))
    start,stop=get(1.56),get(3.02)
    cap.set(cv2.CAP_PROP_POS_FRAMES,start)
    mem=deque(maxlen=11)
    dets=deque(maxlen=5)
    data=[]
    for i in range(start,stop):
        ok,img=cap.read()
        assert ok
        if i==start:template=img[422:527,818:887,1].copy()
        dx,dy,q=register(img,template)
        im=cv2.warpAffine(img[48:625,247:977,1],np.float32([[1,0,-dx],[0,1,-dy]]),(730,577))
        mem.append(im)
        if len(mem)<11:continue
        dets.append(detections(mem[0],mem[5],mem[-1]))
        if len(dets)<5:continue
        t=.3+((i-7)/ref['E8']['fps']-cal['transfer_at_release_s'])*cal['ratio']
        tracks=vectors(dets)
        data.append(dict(index=i-7,t=t,features=len(dets[2][0]),tracks=tracks))
    cap.release()
    scale=500./cal['equivalent_px_m']
    summary=[]
    for t in (1.61,1.86,2.11,2.36,2.61,2.86):
        rows=[r for r in data if t<=r['t']<t+.25]
        pts=[v for r in rows for v in r['tracks']]
        if not pts:continue
        x,y,u,v,err,a=np.array(pts).T
        speed=scale*np.hypot(u,v)
        q=lambda x:np.percentile(x,[10,50,90]).round(2).tolist()
        row=dict(t=t,count=len(pts),features=q([r['features'] for r in rows]),area_px=q(a),up_fraction=round(float(np.mean(v<0)),4),
                 projected_speed=q(speed),up_m_s=q(-scale*v),right_m_s=q(scale*u))
        print(t,len(pts),row['features'],q(speed),row['up_m_s'],round(row['up_fraction'],2))
        summary.append(row)
    out.write_text(json.dumps(dict(src=ref['E8']['source'],m_per_s_per_px_frame=scale,summary=summary,tracks=data))+'\n')


if __name__=='__main__':main(*map(Path,sys.argv[1:]))
