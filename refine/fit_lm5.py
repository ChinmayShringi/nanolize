"""Two-view sanity check for the stowed landing gear, LM-5, 4 April 1969.

Observations marked by hand in the photographs. Coordinates in the
first view are relative to [426,2952,5212,7650) rescaled to width 1260;
in the second they are relative to the entire image resized to 540x715.
No scan calibration, EXIF, or common camera geometry is assumed.
The resulting geometry is an estimate with engineering priors. Never
use the small reprojection residuals as absolute measurement errors.
"""
import argparse
from pathlib import Path
import json
import numpy as np
from scipy.optimize import least_squares

PHOTO=['https://images-assets.nasa.gov/image/S69-32396/S69-32396~orig.jpg',
       'https://apollojournals.org/alsj/a11/ap11-KSC-69P-0245.jpg']
# azimuth, elevation, roll (degrees), optical depth, pixels per metre at
# the origin, projection of the origin, principal point of each scan.
P=np.array([[22,26,-6,14,212,706,937,751,311],
            [-90,-28,13*0,14,60,247,537,270,357.5]])
# Mark the centre, long and short diameters of each foot and the exit bell.
# Thin bowls foreshorten to a wider silhouette than a circle seen edge-on.
A=np.array([[305,902,226,54],[917,746,227,55],
            [1071,987,196,139],[545,1116,187,169],[702,847,335,165]])
B=np.array([[np.nan]*4,[137,535,49,18],[254,591,65,59],[357,522,52,20],[np.nan]*4])
# Inner ends of the trunnions and the secondary attachments, approximate.
A1=np.array([[112,333],[917,77],[np.nan,np.nan],[np.nan,np.nan]])
A2=np.array([[245,658],[909,488],[1088,805],[510,943]])
B1=np.array([[np.nan,np.nan],[69,369],[254,441],[420,365]])


def project(m,p):
    a,e,b=np.deg2rad(m[:3])
    d,f,x,y,u,v=m[3:]
    s,c=np.sin,np.cos
    R=np.array([[c(b),s(b),0],[-s(b),c(b),0],[0,0,1]])@np.array([
        [s(a),c(a),0],[-c(a)*s(e),s(a)*s(e),-c(e)],[-c(a)*c(e),s(a)*c(e),s(e)]])
    q=p@R.T
    return (f*q[...,:2]+np.array((x-u,y-v)))/(1.+q[...,2:]/d)+(u,v)


def points(shape):
    hinge,spread,h,angle,yoke,tip,bell,pad=shape
    c,s=np.cos,np.sin
    u=np.deg2rad(angle)
    axes=np.pi/2*np.arange(4)
    n=np.stack((s(axes),-c(axes),np.zeros(4)),axis=1)
    z=np.array([0.,0.,1.])
    top=hinge*n+h*z
    toe=top+(spread-hinge)*(c(u)*n-s(u)*z)+(.10-h)*(s(u)*n+c(u)*z)
    joint=toe+yoke*(top-toe)
    a=np.linspace(0.,2.*np.pi,200,endpoint=False).reshape(-1,1)
    rings=[]
    for t,r in zip(toe,n):
        lateral=np.cross(z,r)
        # Profile of the stamped dish, incl. rim and lower surface.
        rings.append(np.concatenate([t+dh*(s(u)*r+c(u)*z)+
                  k*pad*(c(a)*(c(u)*r-s(u)*z)+s(a)*lateral)
                  for k,dh in [(1.,.04),(.92,-.036),(.73,-.09)]]))
    rings.append(tip*z+bell*np.hstack((c(a),s(a),0*a)))
    return top,toe,joint,rings


def size(camera,ring):
    p=project(camera,ring)
    lo,hi=p.min(0),p.max(0)
    q=p@np.linalg.eigh(np.cov(p.T))[1]
    return [*(.5*(lo+hi)),*(np.ptp(q,0)[::-1])]


def result(shape,camera):
    top,toe,joint,rings=points(shape)
    return np.array([size(camera,r) for r in rings]),project(camera,top),project(camera,joint)


def residual(values,both=True):
    shape=values[:8]
    views=values[8:].reshape(-1,9)
    r=[(shape[1]-4.25)/.015,(shape[2]-2.874)/.036,
       (shape[5]-.48)/.045,(shape[6]-.75)/.013,(shape[7]-.47)/.007]
    for i,(cam,truth,pivot) in enumerate(zip(views,[A,B],[A1,B1])):
        obs,high,low=result(shape,cam)
        if i==1 and not both:
            r.extend(.01*(cam-P[i]))
            continue
        diff=(obs-truth)/np.array([7,7,12,21] if not i else [5,5,4,6])
        r.extend(diff[np.isfinite(diff)])
        diff=(high-pivot)/(17 if not i else 7)
        r.extend(diff[np.isfinite(diff)])
        if not i:r.extend(((low-A2)/19).ravel())
        r.extend(((cam[-2:]-P[i,-2:])/(84 if not i else 25)).ravel())
    return np.asarray(r)


def fit(both):
    shape=np.array([2.785,4.25,2.874,47.5,.37,.48,.75,.47])
    initial=np.r_[shape,P.ravel()]
    v=least_squares(residual,initial,args=(both,),x_scale='jac',
        bounds=(np.r_[[2.25,4.,2.55,25.,.25,.25,.64,.42],np.tile([-180,-80,-60,4,20,-200,-200,-600,-600],2)],
                np.r_[[3.20,4.5,3.15,64.,.5,.72,.9,.53],np.tile([180,80,60,60,440,1600,1400,1400,1000],2)]))
    geo=v.x[:8]
    top,toe,joint,rings=points(geo)
    print('INVERSE',both,'cost',round(v.cost,2),'geometry',geo.round(4),'toe',toe[0].round(4))
    out={'engineering_parameters':geo.tolist(),'toe_m':toe[0].tolist(),'cameras':[]}
    for j,m in enumerate(v.x[8:].reshape(-1,9)):
        if not both and j:break
        obs,high,low=result(geo,m)
        print('CAM',m.round(2),'RIM',obs.round(1),'HINGES',high.round(1),'YOKE',low.round(1))
        out['cameras'].append(dict(source=PHOTO[j],pose=m.tolist(),rims=obs.tolist(),
                              trunnion=high.tolist(),secondary=low.tolist()))
    return out


def constrained():
    import lmrig as rig
    # Re-fit the photographic nuisance variables after the support
    # has been brought inboard for clearance. Keep the size of each
    # flight component fixed. Report raw residuals, including the
    # harder-to-localise secondary fittings separately.
    def params(r):
        return np.array([r,rig.SPAN,rig.H[2],44.3,.375,.48,.75,.47])
    rows=[]
    for r in (rig.R,2.82,2.86,2.89):
        geo=params(r)
        f=lambda p:residual(np.r_[geo[:3],p[:2],geo[5:],p[2:]])
        v=least_squares(f,np.r_[geo[3:5],P.ravel()],x_scale='jac',max_nfev=700)
        fixed=least_squares(lambda p:residual(np.r_[geo,p]),v.x[2:],x_scale='jac')
        row=dict(radius_m=r,swing_deg=v.x[0],fraction=v.x[1],cost=v.cost,adopted_cost=fixed.cost,cameras=[])
        for i,cam in enumerate(fixed.x.reshape(-1,9)):
            obs,high,low=result(geo,cam)
            rms=lambda d:float(np.sqrt(np.nanmean(d*d)))
            row['cameras'].append(dict(pose=cam.tolist(),source=PHOTO[i],
                 centre_rms_px=rms((obs-[A,B][i])[:,:2]),secondary_rms_px=None if i else rms(low-A2),
                 trunnion_rms_px=rms(high-[A1,B1][i])))
        print('CLEVIS',round(r,3),*v.x[:2],row['cameras'][0]['centre_rms_px'],flush=True)
        rows.append(row)
    return rows


if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('qa',type=Path)
    opt=args.parse_args()
    data={'one':fit(False),'two':fit(True),'fixed':constrained()}
    opt.qa.write_text(json.dumps(data,indent=2)+'\n')
