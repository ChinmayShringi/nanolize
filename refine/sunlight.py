"""Geometric illumination of the near side, independent of Blender.

Approximate apparent Sun of date (USNO low order formula), solar parallax
from lunar longitude, J2000 precession and the analytical IAU Moon pole
series in NAIF pck00011.tpc. Mean Earth orientation, never a claim to
the precision of a DE440 SPICE solution. Inputs are mission elapsed seconds.
"""
from datetime import datetime,timedelta
from math import atan2,asin,sin,cos,pi,radians as rad,degrees as deg
import numpy as np
from navigation import EPOCH


def R(a,axis=2):
    c,s=cos(a),sin(a)
    return np.roll(np.array([[c,-s,0],[s,c,0],[0,0,1]]),axis-2,axis=(0,1))


def moon(d):
    t=d/36525.
    # BODY3_NUT_PREC_ANGLES and BODY301_*; degrees and centuries.
    e=np.radians(np.array([125.045,250.089,260.008,176.625,357.529,311.589,
                            134.963,276.617,34.226,15.134,119.743,239.961,25.053])+
                 t*np.array([-1935.5364525,-3871.072905,475263.3328725,487269.629985,
                             35999.0509575,964468.49931,477198.869325,12006.300765,
                             63863.5132425,-5806.6093575,131.84064,6003.1503825,473327.79642]))
    ra=269.9949+.0031*t+np.sin(e)@[-3.8787,-.1204,.0700,-.0172,0,.0072,0,0,0,-.0052,0,0,.0043]
    dec=66.5392+.013*t+np.cos(e)@[1.5419,.0239,-.0278,.0068,0,-.0029,.0009,0,0,.0008,0,0,-.0009]
    pm=38.3213+13.17635815*d-1.4e-12*d*d+np.sin(e)@[
        3.561,.1208,-.0642,.0158,.0252,-.0066,-.0047,-.0046,.0028,.0052,.004,.0019,-.0044]
    return R(-rad(pm))@R(rad(dec-90),0)@R(-rad(90+ra))


def terrestrial(t):
    a=rad((2306.2181*t+.30188*t*t+.017998*t**3)/3600)
    b=rad((2306.2181*t+1.09468*t*t+.018203*t**3)/3600)
    c=rad((2004.3109*t-.42665*t*t-.041833*t**3)/3600)
    return R(b)@R(-c,1)@R(a)


def angular(l,b=0.):
    return np.array([cos(b)*cos(l),cos(b)*sin(l),sin(b)])


def local(lon,lat):
    east=angular(rad(90+lon))
    up=angular(rad(lon),rad(lat))
    return np.array([east,np.cross(up,east),up])


def sun(get):
    # TT-UT ~40 s in July 1969. The difference has little effect on
    # apparent Sun longitude, but contributes to lunar rotation.
    d=(EPOCH+timedelta(seconds=get+40.)-datetime(2000,1,1,12)).total_seconds()/86400.
    g=rad(357.529+.98560028*d)
    q=rad(280.459+.98564736*d)
    l=q+rad(1.915*sin(g)+.020*sin(2*g))
    e=rad(23.439-.00000036*d)
    distance=1.00014-.01671*cos(g)-.00014*cos(2*g)
    D,m,f=[rad(a+b*d) for a,b in [(297.8502,12.19074912),(134.9634,13.06499295),
                                  (93.2721,13.22935024)]]
    ml=rad(218.3164+13.17639648*d+6.289*sin(m)+1.274*sin(2*D-m)+.658*sin(2*D)+.214*sin(2*m))
    mv=angular(ml,rad(5.128*sin(f)))*(385001.-20905*cos(m))/149597870.7
    p=moon(d)@terrestrial(d/36525.).T@R(e,0)@(distance*angular(l)-mv)
    return p/np.linalg.norm(p)


def lighting(get,lon,lat):
    s=sun(get)
    v=local(lon,lat)@s
    az=deg(atan2(v[0],v[1]))%360
    elev=deg(asin(v[2]))
    return dict(subsolar=[deg(atan2(s[1],s[0])),deg(asin(s[2]))],east_north_up=v.tolist(),
                east_of_north_deg=az,elevation_deg=elev)


if __name__=='__main__':
    for site in [(360720.,116.21,1.11),(362392.9,31.86,.99),(365774.,-140.20,-1.12),
                 (369185.,39.39,1.02),(369939.9,23.47314,.67416)]:
        print(site,lighting(*site))
