"""100:12:00 - 100:40:02 GET. Relative translation in m, s and kg.

Mission Report §4.9 gives the LM's PGNS measurement, not a two-body
opening speed. Use conservation of momentum in the free phase. The
acceleration of the short spring stroke, the valve pattern, the angles
and precise times of the two trims are a reconstruction, not telemetry.
See check_formation for an independent impulse and range integration.
"""
from math import cos,sin,pi,hypot

LM_MASS=33683.5*.45359237
CM_MASS=(70760.3-33683.5)*.45359237
LM_DV=.4*.3048
CM_DV=LM_DV*LM_MASS/CM_MASS
REL=LM_DV+CM_DV
STROKE=.254
OMEGA=REL/STROKE
FREE=.5*pi/OMEGA
LM_N=445.
SM_N=445./hypot(1.,.15)
FPS=24.
R=1737400.+116500.
N=1626./R
SEP_TIME=27*60+52.9
SEP_WINDOW=9.
SEP_V=2.6*.3048


def check(t0,force,total):
    """Three pulses. Widths match the impulse to a fraction of a frame."""
    tail=FPS*total/force-18.
    assert 6.<tail<9.
    return [(t0+f/FPS,count/FPS,force) for f,count in ((15,9),(29,9),(44,tail))]


EAGLE=check(46.,4*LM_N/LM_MASS,LM_DV)
COLUMBIA=check(99.,4*SM_N/CM_MASS,CM_DV)


def slip(t):
    if t<=0:return 0.
    if t>=FREE:return STROKE+REL*(t-FREE)
    return STROKE*(1.-cos(t*OMEGA))


def offset(t,ratio,pulses):
    # distance(t) for the ship alone (unsigned, away from the common plane)
    s=slip(t)*ratio
    for t0,width,a in pulses:
        dt=max(0.,t-t0)
        on=min(width,dt)
        s-=on*a*(dt-.5*on)
    return s


def planes(t):
    return offset(t,LM_DV/REL,EAGLE),offset(t,CM_DV/REL,COLUMBIA)


def down(t):
    return sin(t*N),0.,-cos(t*N)


def radial(t):
    """Hill approximation, x radial out, y prograde. Boxcar impulse.

    Closed integrals of the radial-impulse response between the two
    endpoints. Tiny CSM-LM offset accumulated on station added by caller.
    """
    a=max(0.,t-SEP_TIME)
    b=max(0.,a-SEP_WINDOW)
    scale=-SEP_V/SEP_WINDOW/N**2
    return (scale*(cos(N*b)-cos(N*a)),
            2*scale*(sin(N*a)-sin(N*b)-N*(a-b)))
