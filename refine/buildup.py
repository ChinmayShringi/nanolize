"""AS-506 ignition. Range seconds and millions of newtons per engine.

Control-solenoid times (Table 2-2) do not specify first visible light.
The optical clocks of the turbine sheet and its igniters are separate.
Middle portions digitized by eye from Fig. 5-2, MPR-SAT-FE-69-9 pp 5-2/3.
The plotted curves overlap. Treat their crossing times as estimates.
The chamber oscillations at ~80 Hz cannot be resolved at these frame rates.
"""
import math
from bisect import bisect_left

START={5:-6.4,1:-6.1,3:-6.1,4:-6.,2:-5.9}
GLOW={i:t+1.5 for i,t in START.items()}  # artist estimate, retained clock
RANGE={'LB.S1':(-8.90,144),'LB.S2':(-6.45,35),'LB.S3':(-3.8625,64),
       'LB.S4':(-2.22,40),'LB.S5':(-.46,180),'LB.S6':(-.06,50)}
# The slight knees of the outboard traces come from ingestion of helium
# from the four LOX prevalves. The centre did not have this accumulator.
MN={
5:[(-3.35,0.),(-3.20,.057),(-3.08,.112),(-3.015,.36),(-2.96,.92),
   (-2.912,1.84),(-2.86,2.57),(-2.795,3.34),(-2.735,3.86),(-2.66,4.53),
   (-2.59,4.82),(-2.52,5.38),(-2.41,5.64),(-2.24,6.101),(-2.10,6.54),
   (-1.94,6.82),(-1.75,6.919),(-1.5,6.94),(-1.,6.99),(-.6,7.07),(0.,6.99)],
1:[(-3.09,0.),(-2.94,.04),(-2.79,.096),(-2.724,.325),(-2.687,.665),
   (-2.631,1.58),(-2.524,2.53),(-2.445,3.287),(-2.36,4.12),(-2.30,4.59),
   (-2.206,5.03),(-2.144,5.251),(-2.081,5.125),(-1.925,5.511),(-1.767,6.236),
   (-1.68,6.458),(-1.52,6.67),(-1.32,6.79),(-1.10,6.78),(-.65,6.879),(0.,6.958)],
3:[(-3.19,0.),(-2.85,.092),(-2.775,.194),(-2.695,.573),(-2.621,1.78),
   (-2.563,2.296),(-2.462,3.326),(-2.42,3.614),(-2.36,4.119),(-2.30,4.57),
   (-2.179,5.113),(-2.114,5.027),(-2.047,5.216),(-1.933,5.449),(-1.84,6.017),
   (-1.694,6.44),(-1.544,6.636),(-1.246,6.716),(-.68,6.813),(0.,6.827)],
4:[(-2.842,0.),(-2.548,.055),(-2.479,.23),(-2.438,.705),(-2.383,1.735),
   (-2.33,2.429),(-2.259,3.171),(-2.127,4.319),(-2.019,5.124),
   (-1.948,5.384),(-1.895,5.32),(-1.84,5.395),(-1.695,5.939),
   (-1.555,6.624),(-1.388,6.839),(-1.23,6.98),(-.755,6.987),(0.,6.977)],
2:[(-2.765,0.),(-2.509,.038),(-2.425,.147),(-2.39,.271),(-2.333,1.025),
   (-2.253,2.459),(-2.172,3.52),(-2.11,3.998),(-2.033,4.564),(-1.924,5.046),
   (-1.838,5.368),(-1.799,5.272),(-1.693,5.621),(-1.568,6.116),(-1.46,6.414),
   (-1.33,6.672),(-1.019,6.781),(-.557,6.796),(0.,6.872)]}


def time(key,f):
    a,r=RANGE[key]
    return a+(f-1)/r


def thrust(i,t):
    curve=MN[i]
    if t<=curve[0][0]:return 0.
    if t>=curve[-1][0]:return curve[-1][1]
    j=bisect_left(curve,(t,))
    a,x=curve[j-1]
    b,y=curve[j]
    return x+(y-x)*(t-a)/(b-a)


def level(i,t):
    # Proxy for opacity and the luminous pressure jet. Do not multiply
    # the early turbine plume by this factor: it precedes appreciable thrust.
    return thrust(i,t)/MN[i][-1][1]


def combined(t):
    return sum(thrust(i,t) for i in MN)/sum(row[-1][1] for row in MN.values())


def smooth(t,a,b):
    u=max(0.,min(1.,(t-a)/(b-a)))
    return u*u*(3.-2.*u)


def cross(i,y):
    for (a,x),(b,z) in zip(MN[i],MN[i][1:]):
        if x<y<=z:return a+(y-x)*(b-a)/(z-x)
    raise ValueError(y)


def check():
    for i in MN:
        assert all(t<u for (t,_),(u,_) in zip(MN[i],MN[i][1:]))
        assert cross(i,1.)-GLOW[i]>.8
    assert cross(5,1.)<min(cross(i,1.) for i in (1,3))
    assert max(cross(i,1.) for i in (1,3))<min(cross(i,1.) for i in (2,4))
    assert abs(cross(2,1.)-cross(4,1.))<.1
    assert abs(cross(1,1.)-cross(3,1.))<.1
    return dict(order=list(MN),command=START,turbine_estimate=GLOW,one_MN_s={i:cross(i,1.) for i in MN},
                approximation='Coarse readings from MPR-SAT-FE-69-9 Fig. 5-2. Crossing 1 MN is an engineering check only. It is not Thrust OK.',
                thrust_OK_all_s=-1.6,range_zero_MN=sum(thrust(i,0.) for i in MN),
                samples=[dict(key=k,source_frame=f,range_s=time(k,f),
                              thrust_MN={i:thrust(i,time(k,f)) for i in MN})
                    for k,n in [('LB.S2',90),('LB.S3',105),('LB.S4',70)] for f in range(1,n+1)])

if __name__=='__main__':
    import json,sys
    from pathlib import Path
    result=check()
    print('AS-506',result['one_MN_s'],'range zero',result['range_zero_MN'])
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+'\n')
