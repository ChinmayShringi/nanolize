"""Late-boost launch events, SI, mission elapsed seconds.

CR-61291 Table 2.2 pp.25-36, 49-54 (operational, Earth-centred PL).
Align its event epochs with the *flown* commands from SP-4029.
S-II staging lasts under eleven seconds in the edit. Treat gravity as common
to both bodies on separation, with no torques on the spent second stage.
"""
import math
from math import sin,cos,radians
import numpy as np
from navigation import sample

LET=197.90
START=552.20
SEPARATE=549.
ULLAGE=548.90
DATA=np.array([
    [190.,6459970.3,42293.6,236388.2,658.093,112.815,2802.041,-68.873,0],
    [195.,6463179.1,42856.6,250490.1,625.462,112.378,2838.816,-68.873,0],
    [197.02,6464428.6,43083.3,256236.7,612.356,112.202,2853.777,-68.873,0],
    [200.,6466225.4,43417.3,264777.1,593.132,111.936,2876.111,-68.873,0],
    [201.42,6467060.6,43576.1,268865.9,584.008,111.808,2886.782,-68.873,0],
    [205.,6469110.6,43975.9,279251.9,561.007,111.483,2913.841,-65.373,.134],
    [210.,6471841.2,44532.4,293913.7,532.027,111.144,2950.591,-62.021,.158],
    [215.,6474435.3,45087.3,308756.2,505.490,110.798,2986.539,-62.808,.221],
    [220.,6476894.4,45640.5,323780.7,478.135,110.503,3023.349,-63.468,.269],
    [545.,6295192.8,78905.6,1842320.8,-1851.885,91.269,6594.610,-95.633,.565],
    [550.,6285805.1,79360.3,1875436.9,-1903.318,90.815,6652.002,-96.159,.565],
    [551.38,6283161.1,79485.9,1884654.3,-1917.675,90.689,6668.011,-96.134,.565],
    [552.08,6281816.3,79549.4,1889323.,-1924.211,90.621,6669.191,-96.134,.565],
    [552.26,6281479.4,79565.3,1890490.,-1925.773,90.604,6668.816,-96.134,.565],
    [552.38,6281238.6,79576.6,1891323.6,-1926.884,90.591,6668.503,-96.134,.565],
    [555.,6276167.4,79813.2,1908759.8,-1950.126,90.331,6661.919,-96.134,.565],
    [557.88,6270506.,80073.3,1927965.1,-1976.308,90.027,6659.382,-96.134,.565],
    [560.,6266303.1,80263.6,1942061.5,-1996.193,89.828,6664.361,-96.134,.565],
    [564.18,6257869.2,80638.8,1969967.7,-2035.487,89.450,6675.249,-99.509,.101],
],float)

# Short intervals straddling the pyro event are rounded in the time column.
# Do not use them to infer physical acceleration or interpolate over 120 ms.
SMOOTH=DATA[[i for i,row in enumerate(DATA) if row[0] not in (552.08,552.26,552.38)]]


def orbit(t):
    x=t+(197.2-LET if t<400. else 552.2-SEPARATE)
    return sample(t,x,SMOOTH)


def ease(x):
    x=max(0.,min(1.,x))
    return x*x*(3.-2.*x)


# Saturn V flight evaluation AS-506, sections 7.2, 7.3, tables 7-I, II.
# Anchor the optical drive to the first 2.5 s impulse measurement and
# the representative steady thrust on each burn. The two knots within
# the ramp are estimated. Brightness itself is not proportional to thrust.
SIVB=[(START,857243.,901223.),(9856.20,794114.,894364.)]


def ramp(t,burn=0):
    start,impulse,reference=SIVB[burn]
    d=t-start
    # integral[0,2.5] ease((x-a)/(2.5-a)) dx == (2.5-a)/2
    delay=2.5-2*(impulse/reference-.02*(2.5-.18))/.88
    return .02*ease(d/.36)+.88*ease((d-delay)/(2.5-delay))+.10*ease((d-2.50)/.72)


def solid(t,length,rise,fall):
    # Unit mean trapezoid with continuous first derivative at both ends.
    return ease(t/rise)*ease((length-t)/fall)*length/(length-(rise+fall)*.5)


def motor(t):return solid(t-LET,1.25,.125,.113)
def ullage(t):return solid(t-ULLAGE,3.87,.063,.154)
def retro(t):return solid(t-SEPARATE,1.52,.039,.137)


LBF=4.44822161526
TJM_MASS=8910*.45359237
TJM_CHARGE=205*.45359237
# TN D-7083 table I, midpoint of sea-level impulse at 70 F. Effective
# impulse aloft is uncertain. Resultant tilted 4 degrees toward CSM +Z.
TJM_IS=36700.*LBF
CANT=radians(4.)
# Approximate transverse inertia from a component distribution. Omit
# flexibility. These latter mass splits are estimates, not telemetry.
MASS_GROUPS=np.array([
    (2200.,106.08,3.95), (239.,108.52,1.41), (202.,109.6,1.10),
    (642.,103.45,2.65), (304.,101.5,2.35), (TJM_MASS-3587.,99.94,2.98)])
CG=float(np.average(MASS_GROUPS[:,1],weights=MASS_GROUPS[:,0]))
IYY=float(np.sum(MASS_GROUPS[:,0]*((MASS_GROUPS[:,1]-CG)**2+MASS_GROUPS[:,2]**2/12+.21)))
# Axis of the intersecting angled nozzle centrelines, roughly 0.6 m
# forward of the 108.25 m exits.
ARM=108.85-CG
GRAIN=268.2*.45359237
SII=212943.-166493. # table pp.26 and 49, just across the cut
SIVB0=166493.
HZ=960


def separation(t):
    # Relative spacing from the joint plane. Include a short tail after
    # cutoff. No arbitrary gap for the camera or forced downward free fall.
    s=v=0.
    for i in range(max(0,round((t-SEPARATE)*HZ))):
        h=1./HZ
        tt=SEPARATE+(i+.5)*h
        age=tt-SEPARATE
        aft=SII-4*GRAIN*min(age/1.52,1.)
        north=2*3390*LBF*math.cos(radians(24.))*ullage(tt)+SIVB[0][2]*ramp(tt)
        back=4*34810*LBF*math.cos(radians(9.))*retro(tt)-74000.*math.exp(-age/.089)
        a=north/SIVB0+back/aft
        s+=(v+.5*a*h)*h
        v+=a*h
        if s<0.:s=v=0.
    return s,v


def tower(t):
    # In vehicle coordinates +X is Position I, +Z along the vehicle.
    # The CSM hatch faces I so CSM +Z is -X. The two unequal TJM nozzle
    # forces pitch the assembly clear. Nominal S-II acceleration ~8.4 m/s².
    # Initial thrust builds against preloads. Begin relative motion at
    # positive lift, never let the cover sink through its seat.
    x,z,q,vx,vz,w,m=0.,0.,0.,0.,0.,0.,TJM_MASS
    for i in range(max(0,round((t-LET)*HZ))):
        h=1./HZ
        tt=LET+(i+.5)*h
        strength=motor(tt)/1.25
        force=TJM_IS*strength
        theta=q-CANT
        ax=force/m*sin(theta)
        az=force/m*cos(theta)-8.40
        a=-force*ARM*sin(CANT)/IYY
        m-=h*strength*TJM_CHARGE
        if z<=0. and az<0.:continue
        x+=(vx+.5*ax*h)*h
        z+=(vz+.5*az*h)*h
        q+=(w+.5*a*h)*h
        vx+=h*ax
        vz+=h*az
        w+=h*a
    return x,z,q,vx,vz,w
