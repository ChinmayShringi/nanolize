"""Low mixture-ratio S-II start after AS-506 first plane separation.

The flight report (§6.2, Table 20-9) gives ESC, STDV, mainstage, mass
and the envelope of thrust per engine before the high EMR switch. The
intervening shape is estimated from heat environment report Table 5-I
(earlier vehicles). Use this for the incremental J-2 displacement only.
"""
from math import exp

T0=162.30
J2=[(164.04,0.),(164.39,.007),(164.93,.10),(165.25,.32),
    (165.65,.665),(166.06,.905),(166.2,.986),(166.42,1.),(168.5,1.)]
LOW=5*(861496+895080.)*.5/658547.


def ramp(t):
    if t<=J2[0][0]:return 0.
    for (a,y),(b,z) in zip(J2,J2[1:]):
        if t<=b:return y+(z-y)*(t-a)/(b-a)
    return 1.


def span(t):
    """J-2 impulse and convolution with free time, m/s and m."""
    assert t<=168.5
    v=s=0.
    for (a,y),(b,z) in zip(J2,J2[1:]):
        if t<=a:break
        h=min(b,t)-a
        j=LOW*(z-y)/(b-a)
        s+=h*(v+h*(LOW*y/2+h*j/6))
        v+=h*(LOW*y+h*j/2)
    return v,s


def shift(t):
    # Existing S-IC motion already contains the solid motors and
    # their coast, plus an instantaneous 8 m/s² beginning at T+166.2.
    return span(t)[1]-4.*max(0.,t-166.20)**2


def arc(d):
    return 3.645+.166*d*exp(-.068*d)+124.*(1.-exp(-.00318*d))


if __name__=='__main__':
    for f in (1,16,30,40,49,55,60,70):
        t=T0+(f+51)/24
        print(f,round(t,4),round(ramp(t),4),'estimated gap',
              round(3.4+10.5*(t-T0-.72)+span(t)[1],3),round(shift(t),3))
    for d in (55,113,172,211):print(d,round(arc(d),2))
    for j in range(240):
        t=163.+.021*j
        dv=(span(t+.0001)[1]-span(t-.0001)[1])/.0002
        assert abs(dv-span(t)[0])<1.e-6
