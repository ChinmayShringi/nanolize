"""Register NASA KSC_69-71212-sRGB ~medium 70 mm transfer by the S-IC
forward skirt roll pattern. Transfer timestamps are NOT mission times.
Usage: python3 refine/check_footage.py sources/launch.mp4 out/refine/qa/launch.json
"""
import ast
import hashlib
import json
from pathlib import Path
import sys

import cv2
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import least_squares

def rise():
    path=Path(__file__).resolve().parents[1]/'kit/pad/shared.py'
    tree=ast.parse(path.read_text())
    keys=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign)
              and getattr(n.targets[0],'id',None)=='RISE')
    x,y,m=np.asarray(keys).T
    return CubicHermiteSpline(x,y,m)

def register(path):
    video=cv2.VideoCapture(str(path))
    fps=int(video.get(cv2.CAP_PROP_FPS))
    assert fps==30
    # At t=14, y=395 is the top of the upper roll pattern on axis,
    # y=535 is the top of the lower one. Stations are 50.07 and 18.77.
    # A few pixels may be lost to cropping, distortion and white clipping.
    scale=(535-395)/(50.07-18.77)
    video.set(cv2.CAP_PROP_POS_FRAMES,14*fps)
    data=[]
    for i in range(14*fps,45*fps):
        if i%5:
            assert video.grab()
            continue
        ok,im=video.read()
        assert ok and im.shape==(720,720,3)
        # Match both edges against flanking patches of white. Favor Blue
        # where the much brighter yellow-orange plume clips red first.
        line=im[:,326:340,0].mean(axis=1)
        box=np.convolve(line,np.ones(44)/44,'valid')
        response=(box[88:]+box[:-88])*.5-box[44:-44]
        y=response[12:476].argmax()+12
        if response[y]>35:
            data.append((i/fps,y+44,response[y]))
    data=np.array(data)
    model=rise()
    y0=np.median(data[data[:,0]<23,1])
    time,y,score=data[(data[:,0]>=26)&(data[:,0]<=44)].T
    def cost(q):
        clock,speed=q
        return y-y0+scale*model(np.maximum(.30,.30+(time-clock)*speed))
    final=least_squares(cost,[26.,.394],loss='soft_l1',f_scale=1.8)
    clock,speed=final.x
    err=cost(final.x)
    print('launch film',len(time),'transfer release',clock,'time ratio',speed,
          'median px',np.median(abs(err)),'p95 px',np.quantile(abs(err),.95))
    print('matched t; height (inferred, m); error (px)',[(round(a,2),round(b,2),round(e,1))
          for a,b,e in zip(time[::11],(y0-y[::11])/scale,err[::11])])
    samples=[]
    for f in (1,10,44,56,77,94,115,151,175,211,218):
        t=.3+(f-1)/24
        mt=clock+(t-.3)/speed
        j=np.argmin(np.abs(time-mt))
        obs=None if abs(time[j]-mt)>.15 else float((y0-y[j])/scale)
        samples.append(dict(frame=f,range_s=t,transfer_s=float(mt),model_rise_m=float(model(t)),matched_rise_m=obs))
    return dict(source='https://images-assets.nasa.gov/video/KSC_69-71212-sRGB/KSC_69-71212-sRGB~medium.mp4',
         sha256=hashlib.sha256(path.read_bytes()).hexdigest(),axis_px_per_m=float(scale),baseline_px=float(y0),
         calibration='Fixed scale from estimated paint edges. Robust fit to original pad Hermite curve. Not independent timing telemetry.',
         matched=int(len(time)),release_s=float(clock),seconds_per_transfer_second=float(speed),
         median_px=float(np.median(abs(err))),p95_px=float(np.quantile(abs(err),.95)),
         sample=samples,peak_score=float(score.max()))
if __name__=='__main__':
    result=register(Path(sys.argv[1]))
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
