"""Registration of the public KSC E-8 transfer against release and lift.

Run with e8.ogv launch.mp4 out/refine/qa/cameras.json. Exposures are
identified by zero-based source indices and transfer seconds. The two
cameras have different azimuth, optics, base fog and colour response.
The dark area proxy in E-8 and the lit area proxy in the 70 mm shot are
only for changes within each roll. Neither is a temperature or opacity.
"""
import hashlib
import sys,json
from pathlib import Path

import cv2
import numpy as np
from scipy.optimize import least_squares
from check_footage import rise

EIGHT='https://commons.wikimedia.org/wiki/File:Apollo_11_launch,_video_of_engines_at_500_fps_(camera_E-8).ogv'
WIDE='https://images-assets.nasa.gov/video/KSC_69-71212-sRGB/KSC_69-71212-sRGB~medium.mp4'


def register(im,template):
    # Short-baseline translation using the stationary starboard mast base.
    src=im[401:555,796:910,1]
    v=cv2.matchTemplate(src,template,cv2.TM_CCOEFF_NORMED)
    _,score,_,(x,y)=cv2.minMaxLoc(v)
    if score<.55:return 0.,0.,float(score)
    dx,dy=x-22,y-21
    if 0<y<v.shape[0]-1:
        a,b,c=map(float,v[y-1:y+2,x])
        if b>a and b>c:dy+=(c-a)*.5/(2*b-a-c)
    return dx,dy,float(score)


def brink(im,dx,dy):
    # The lip of the nearest outboard extension rises against a bright
    # background. Exclude the lower-contrast central stripe, and retain
    # agreement on both outer edges as a confidence check.
    h=281
    line=im[h:568,:,1].astype('f')
    hits=[]
    for x,offset in [(511,3.),(548,1.),(572,.2),(678,.6),(706,2.3)]:
        profile=np.mean(line[:,x+dx:x+dx+37],axis=1)
        v=np.convolve(profile,np.ones(7)/7,'valid')
        p=v[8:]-v[:-8]
        i=int(p.argmax())
        if 0<i<len(p)-1 and p[i]>20:
            subpixel=(p[i+1]-p[i-1])*.5/max(1.e-3,2*p[i]-p[i-1]-p[i+1])
            hits.append(h+i+7.+subpixel+offset-dy)
    if len(hits)<2:return None
    y=float(np.median(hits))
    a=[x for x in hits if abs(x-y)<4.]
    if len(a)<2:return None
    return float(np.mean(a)),len(a),float(np.std(a))


def rolls(path,wide):
    cap=cv2.VideoCapture(str(path))
    fps=cap.get(cv2.CAP_PROP_FPS)
    a,b,step=(14.,24.,1) if wide else (2.,113.,3)
    start=int(a*fps)
    cap.set(cv2.CAP_PROP_POS_FRAMES,start)
    samples=[]
    for i in range(start,int(b*fps)):
        if i%step:
            assert cap.grab()
            continue
        ok,im=cap.read()
        assert ok,i
        sec=i/fps
        if wide:
            front=im[522:606,235:440]
            core=front[24:79]
        else:
            front=im
            core=im[93:613,110:1200]
        B,G,R=core.astype('f').transpose(2,0,1)
        flame=(R>133)&(G>39)&(R>G*1.095)&(R>B*1.48)
        if wide:
            # Suppress tower, red lettering and the amber pad. Connected
            # components smaller than a 2 m patch are not called a roll.
            flame&=(R>156)&(R>G*1.146)&(R>B*1.619)
            n,labels,stats,_=cv2.connectedComponentsWithStats(flame.astype('uint8'))
            keep=np.where(stats[:,4]>23)[0]
            flame=np.isin(labels,keep[keep>0])
        sides=flame[:,:flame.shape[1]*49//100],flame[:,flame.shape[1]*49//100:]
        row=dict(index=i,transfer_s=sec,flame=float(flame.mean()),
                 left=int(sides[0].sum()),right=int(sides[1].sum()),
                 dark=float((G<(86 if wide else 24)).mean()))
        if wide and np.any(flame):
            y,x=np.where(flame)
            row.update(width_m=float((np.percentile(x,99.7)-np.percentile(x,.3)+1)*31.30/140),
                       height_m=float((603.-546.-np.percentile(y,.3))*31.30/140))
        if not wide and sec>=66:
            if 'template' not in locals():template=im[422:527,818:887,1].copy()
            dx,dy,score=register(im,template)
            lip=brink(im,dx,dy)
            if lip and score>.55:
                row.update(y=lip[0],n=lip[1],sd=lip[2],dx=dx,dy=dy,rho=score)
        samples.append(row)
    cap.release()
    with path.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(fps=fps,sha256=sha,source=WIDE if wide else EIGHT,samples=samples)


def fit(raw,model):
    data=[row for row in raw['samples'] if row.get('n',0)>=3 and row['rho']>.64 and row['sd']<2.4]
    t,y=np.array([(a['transfer_s'],a['y']) for a in data]).T
    base=np.median(y[(t>67)&(t<76)])
    r=raw['fps']/500.
    def cost(q):
        release,k=q
        return y-base+k*model(.3+np.maximum(0.,(t-release)*r))
    sol=least_squares(cost,[80.,70.],bounds=([74.,47.],[86.,94.]),loss='soft_l1',f_scale=1.35)
    residual=cost(sol.x)
    summary=dict(anchor_px=float(base),count=len(t),transfer_at_release_s=float(sol.x[0]),
                 equivalent_px_m=float(sol.x[1]),ratio=r,median_px=float(np.median(abs(residual))),
                 p95_px=float(np.percentile(abs(residual),95)))
    print({k:round(v,4) for k,v in summary.items()})
    for a in np.arange(76.,111.1,2.):
        sel=np.where(abs(t-a)<.45)[0]
        if len(sel)<2:continue
        print('%.1f %d %.2f %.2f %.2f'%(a,len(sel),np.median(y[sel]),np.median(residual[sel]),np.std(residual[sel])))
    return summary


if __name__=='__main__':
    near,wide,dest=map(Path,sys.argv[1:])
    cache=dest.with_suffix('.track')
    if cache.exists():rolls_data=json.loads(cache.read_text())
    else:
        rolls_data=[rolls(near,False),rolls(wide,True)]
        cache.write_text(json.dumps(rolls_data))
    close,far=rolls_data
    result=dict(E8=close,wide=far,baseline=fit(close,rise()))
    import rise as motion
    result['six_inch']=fit(close,np.vectorize(motion.height))
    for r in rolls_data:
        f=max(r['samples'],key=lambda v:v['flame'])
        print('max',f)
    long_lens=json.loads((dest.parent/'launch.json').read_text())
    for roll,q in ((close,result['six_inch']),(far,dict(transfer_at_release_s=long_lens['release_s'],
                                                ratio=long_lens['seconds_per_transfer_second']))):
        for point in roll['samples']:
            point['range_s']=.3+(point['transfer_s']-q['transfer_at_release_s'])*q['ratio']
        roll['peak']=max(roll['samples'],key=lambda v:v['flame'])
    dest.write_text(json.dumps(result,indent=1)+'\n')
