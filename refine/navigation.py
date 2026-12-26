"""S-IVB geometry in shadow and daylight. SI, seconds, 16 July 1969.

NASA CR-61291 (19690026499). Table 2.2, PDF pp.67, 71, 86, 88, 92, 96.
The plumbline tables are an operational trajectory, not telemetry.
SP-4029 supplies the event times for the film.
"""
from datetime import datetime,timedelta
from math import acos,asin,atan2,cos,degrees,pi,radians,sin,sqrt
import numpy as np

# Nominal time from first motion, r, v in the inertial plumbline frame at
# guidance reference release, commanded pitch (from vertical), yaw.
KNOTS=np.array([
    [721,5813425.2,93504.7,3045049.8,-3616.970,74.368,6902.556,-117.653,.544],
    [726,5795237.7,93875.1,3079508.7,-3657.906,73.772,6880.984,-117.993,.539],
    [731,5776845.9,94242.4,3113859.1,-3698.713,73.174,6859.169,-118.333,.534],
    [736,5758250.4,94606.8,3148099.8,-3739.389,72.573,6837.122,-118.674,.530],
    [9847,2032568.8,-126276.1,-6252907.8,7408.088,81.111,2404.035,-18.296,.717],
    [9855,2091741.8,-125621.6,-6233394.7,7385.051,82.498,2474.184,-18.840,.723],
    [9857,2106507.7,-125456.3,-6228428.2,7382.598,82.782,2492.892,-18.840,.723],
    [9857.5,2110199.3,-125414.9,-6227180.4,7383.636,82.840,2498.142,-18.840,.723],
    [9867,2180456.6,-124618.7,-6202970.9,7407.693,84.652,2598.824,-22.840,-.405],
    [10087,3868355.7,-96509.1,-5350894.6,7980.883,210.102,5213.496,-32.462,6.464],
    [10097,3948327.5,-94347.7,-5298117.5,8013.593,222.297,5342.095,-32.890,6.744],
    [10107,4028629.9,-92060.7,-5244048.9,8047.011,235.239,5471.808,-33.353,7.023],
    [10117,4109270.3,-89640.3,-5188677.3,8081.189,248.966,5602.755,-33.856,7.303],
    [10127,4190256.3,-87078.5,-5131989.1,8116.161,263.529,5735.098,-34.391,7.574],
    [10197,4767474.2,-64398.9,-4696763.9,8380.184,393.725,6723.494,-40.250,9.320],
    [10203.8,4824569.,-61669.9,-4650686.4,8409.215,408.768,6826.019,-40.145,9.285],
    [10207,4851441.9,-60360.4,-4628814.6,8391.402,409.576,6847.923,-40.145,9.285],
    [10213.8,4908366.2,-57572.8,-4582098.1,8347.547,410.131,6889.289,-40.145,9.285],
],float)
EPOCH=datetime(1969,7,16,13,32,0)
FIRST_MOTION=.30
GRR=-16.98
RATE=7.2921150e-5
SEA=6378137.
POLAR=6356752.314


def spin(a):
    return np.array([[cos(a),-sin(a),0.],[sin(a),cos(a),0.],[0.,0.,1.]])


def launch():
    # PL +X along the vertical, +Z along launch azimuth, +Y starboard.
    phi,l,a=map(radians,(28.608,-80.604,72.06))
    up=np.array([cos(phi)*cos(l),cos(phi)*sin(l),sin(phi)])
    east=np.array([-sin(l),cos(l),0.])
    north=np.cross(up,east)
    return np.stack([up,east*cos(a)-north*sin(a),east*sin(a)+north*cos(a)])


PL=launch()


def solar(t):
    # USNO Computing Approximate Solar Coordinates. Equation of time
    # gives the subsolar longitude east of Greenwich.
    epoch=EPOCH+timedelta(seconds=t)
    d=(epoch-datetime(2000,1,1,12)).total_seconds()/86400.
    g=radians(357.529+.98560028*d)
    q=radians(280.459+.98564736*d)
    l=q+radians(1.915*sin(g)+.020*sin(2*g))
    e=radians(23.439-.00000036*d)
    ra=atan2(cos(e)*sin(l),cos(l))
    de=asin(sin(e)*sin(l))
    lon=-((d%1)*2*pi+q-ra)
    v=np.array([cos(lon)*cos(de),sin(lon)*cos(de),sin(de)])
    distance=1.00014-.01671*cos(g)-.00014*cos(2*g)
    return v,radians(.2666/distance)


def sample(t,x,knots):
    j=np.searchsorted(knots[:,0],x)
    if j<len(knots) and x==knots[j,0] and (j==0 or x-knots[j-1,0]>11):
        j+=1
    if not 0<j<len(knots):raise ValueError(x)
    a,b=knots[j-1:j+1]
    dt=b[0]-a[0]
    if dt>11:raise ValueError('Do not bridge a gap in the table')
    u=(x-a[0])/dt
    h=u*u*(3.-2.*u)
    pos=(1-h)*a[1:4]+h*b[1:4]+dt*u*(1-u)*((1-u)*a[4:7]-u*b[4:7])
    pitch,yaw=np.deg2rad((1.-u)*a[7:]+u*b[7:])
    z=np.array([cos(pitch)*cos(yaw),sin(yaw),-sin(pitch)*cos(yaw)])
    x=np.array([sin(pitch),0.,cos(pitch)])
    # The 3D vehicle uses +X at position I, +Y at II and +Z forward.
    # Nominal zero relative roll, excluding gimbal errors and jitter.
    vehicle=np.stack([x,np.cross(z,x),z])
    globe=PL@spin(RATE*(t-GRR))
    light,radius=solar(t)
    return pos,vehicle,globe,globe@light,radius


def state(t):
    return sample(t,t-FIRST_MOTION,KNOTS)


def unit(v):return v/np.linalg.norm(v)


def tangent(r,s,pole):
    # Height above the oblate tangent surface for an incoming ray.
    z=np.dot(r,pole)
    dz=np.dot(s,pole)
    k=(SEA/POLAR)**2-1.
    along=max(0.,-(np.dot(r,s)+k*z*dz)/(1.+k*dz*dz))
    d=r+along*s
    return sqrt(np.dot(d,d)+k*np.dot(d,pole)**2)-SEA


def transmission(heights):
    # Chapman limit for a tangent ray. Representative RGB optical depths,
    # exponential scale heights. No clouds or atmospheric refraction in
    # this direct-sun estimate. Forward scatter uses the scene LUT.
    h=np.asarray(heights)
    tau=np.array([.048,.102,.218])*np.expand_dims(sqrt(2*pi*SEA/8000)*np.exp(-np.clip(h,0,1e6)/8000),-1)
    tau+=np.array([.026,.033,.039])*np.expand_dims(sqrt(2*pi*SEA/1650)*np.exp(-np.clip(h,0,1e6)/1650),-1)
    return np.where(np.expand_dims(h>=0.,-1),np.exp(-tau),0.)


def disc(t):
    r,b,g,s,sd=state(t)
    up=unit(r-s*np.dot(s,r))
    ordinates=np.linspace(-1.,1.,65)
    hei=np.array([tangent(r,s*cos(a)+up*sin(a),g[:,2]) for a in ordinates*sd])
    rgb=np.average(transmission(hei),axis=0,weights=np.sqrt(1-ordinates**2))
    return hei,rgb


def trace(t):
    r,b,g,s,sd=state(t)
    v=g.T@r
    h,rgb=disc(t)
    rxy=np.linalg.norm(v[:2])
    ecc2=1-(POLAR/SEA)**2
    phi=atan2(v[2],rxy)
    for _ in range(4):
        N=SEA/sqrt(1.-ecc2*sin(phi)**2)
        phi=atan2(v[2]+ecc2*N*sin(phi),rxy)
    return dict(GET=t,lat=degrees(phi),altitude_m=float(rxy/cos(phi)-N),
                lon=degrees(atan2(v[1],v[0])),radius_m=float(np.linalg.norm(r)),
                sun_elevation_deg=degrees(asin(np.dot(s,unit(r)))),
                solar_tangent_km=(h[[0,32,-1]]*.001).round(4).tolist(),direct=rgb.round(7).tolist(),
                axis_from_horizontal_deg=degrees(asin(np.dot(b[2],unit(r)))),
                sun_off_axis_deg=degrees(acos(np.dot(b[2],s))),
                solar_axis=(b@s).round(5).tolist(),nadir=(b@(-unit(r))).round(5).tolist())


if __name__=='__main__':
    import json
    for t in [726.30,9855.30,9856.20,10097.30,10103,10106,10107,10108,10109,10111,10114,10116,10117.30,10203.03,10204.10]:
        print(json.dumps(trace(t)))
