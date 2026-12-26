"""Check the location and tilt of the descent radar against four views.

Coordinates were read by hand on the 2340 x 2327-pixel ALSJ/NASA scans.
Crop (cx,cy,w,h) as fractions, lying within [0,1]. Rotate by 180 degrees,
then resize to W. No lens data, no bundle adjustment with real fiducials.
"""
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.optimize import least_squares
from fit_lm5 import points,project,size

# Front (ladder), left, aft, right, exit bell. Bounding-box center and width.
SCANS={
 '6574':((.5,.60,.75,.45,876), (90,14,4,18,76,447,451),
         [[459,348,86],[773,420,77],[443,512,65],[123,470,74],[448,419,114]],
         [[529,390],[562,386],[563,403],[531,407]]),
 '6580':((.46,.466,.66,.31,701), (3,6,15,23,63,393,222),
         [[141,296,59],[378,193,70],[662,154,64],[414,248,50],[394,192,92]],
         [[420,153],[455,143],[461,171],[427,179]]),
 '6582':((.43,.425,.56,.33,818), (-47,8,3,23,81,390,305),
         [[146,335,76],[124,295,89],[705,262,98],[607,313,71],[397,270,126]],
         [[381,219],[434,217],[435,248],[384,253]]),
 '6583':((.43,.473,.63,.31,701), (-58,8,5,22,60,374,223),
         [[258,248,50],[122,235,70],[540,200,70],[595,219,51],[378,198,95]],
         [[342,164],[376,163],[381,189],[345,192]])}


def camera(key):
    (cx,cy,w,h,W),p,truth,lr=SCANS[key]
    rings=points([2.78,4.242,2.874,0.,.375,.48,.75,.47])[-1]
    initial=np.r_[p,[(cx-.5+w/2.)*W/w,(cy-.5+h/2.)*W/w*2327/2340]]
    def residual(x):
        obs=np.array([size(x,r) for r in rings])[:,:3]
        return np.r_[((obs-truth)/[3,3,6]).ravel(),(x[-2:]-initial[-2:])/22.,
                     (x[3]*x[4]*w/W-1.43)/.23]
    x=least_squares(residual,initial,x_scale='jac').x
    return x,np.array(lr),np.sqrt(np.mean((residual(x)[:15].reshape(-1,3)[:,:2]*3)**2))


# The silver slotted array. Marks are approximate bounds on the luminous
# rectangle. The front view sees the back of the plate nearly edge-on.
ANTENNA=np.array([
 [[529,390],[561,386],[564,403],[531,407]],
 [[484,108],[493,119],[468,141],[457,132]],
 [[409,187],[436,189],[413,213],[386,212]],
 [[333,145],[350,147],[341,165],[321,163]]])


def fit():
    cams=[camera(k) for k in SCANS]
    def array_residual(x):
        return np.stack([project(c,x)-q.mean(axis=0) for (c,_,_),q in zip(cams,ANTENNA)])
    x=least_squares(lambda p:array_residual(p).ravel(),[1.,1.,1.]).x
    # The dark quadrilateral alongside the engine bell is a *separate*
    # suspended shield (also visible on the surface, AS11-40-5927).
    # The front shot is occluded by the nozzle. Fit the three rear views.
    def panel(p):
        a,b,roll,w,h=p[3:]
        rt=Rotation.from_euler('xyz',[a,b,roll],degrees=True)
        return rt.apply(np.array([[-.5,.5,0],[.5,.5,0],[.5,-.5,0],[-.5,-.5,0]])*[w,h,1])+p[:3]

    def shield_residual(p):
        return np.stack([project(c,panel(p))-o for c,o,_ in cams[1:]])

    y=least_squares(lambda p:shield_residual(p).ravel(),[.75,.885,.76,90,0,115,.61,.42]).x
    deployed=np.r_[1.467,1.493,1.110]+Rotation.from_euler(
        'xyz',[23.9503,0,-5.8814],degrees=True).apply([0.,0.,-.08255])
    folded=np.r_[.752,.886,.760,96.2,.54,117.25,.604,.390]
    rms=lambda a:round(float(np.sqrt(np.mean(a**2))),3)
    info={'camera_order':list(SCANS),'camera':[p.tolist() for p,_,_ in cams],
          'camera_xy_rms_px':[round(float(e),2) for c,o,e in cams],
          'antenna_fit':x.tolist(),'antenna_model':deployed.tolist(),
          'antenna_new_rms_px':rms(array_residual(deployed)),
          'antenna_original_rms_px':rms(array_residual([.77,.992,1.135])),
          'shield_fit':y.tolist(),'shield_corner_rms_px':rms(shield_residual(folded))}
    assert info['antenna_new_rms_px']<2.5 and info['shield_corner_rms_px']<2.
    return info


if __name__=='__main__':
    import json
    print(json.dumps(fit(),indent=2))
