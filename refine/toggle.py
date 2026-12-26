"""Planar HDA mechanism reconstructed from NASA 19760012107, figs 10-13.

Coordinates in the x,z plane in metres, x radially outward. A and D
are fixed in the casting. B is the upper-center hinge and C the common
knee of the two short links. +theta is clockwise viewed from -Y.
Pneumatic release documented. Pivot coordinates, stroke and time law
estimated here. No actuator pressures or hold capacities are inferred.
"""
from math import sqrt,atan2,sin,cos,pi,radians,hypot,dist
from functools import lru_cache

A=(5.838,5.974)
B=(7.344,6.091)
C=(7.291,5.198)
D=(7.351,4.017)
AB=dist(A,B)
BC=dist(B,C)
CD=dist(C,D)
END=radians(78.)
ON=.30
STOP=.535


def point(a,p,angle):
    c,s=cos(angle),sin(angle)
    x=p[0]-a[0]
    y=p[1]-a[1]
    return a[0]+x*c+y*s,a[1]+y*c-x*s


def angle(a,b):
    return atan2(b[1]-a[1],b[0]-a[0])


def smooth(t,a,b):
    x=min(1.,max(0.,(t-a)/(b-a)))
    return x*x*(3.-2.*x)


@lru_cache(maxsize=8192)
def links(t):
    # Fast fall ending against a wooden bumper. Allow the bumper to
    # absorb the last ~20 mm of travel smoothly over the last 30 ms.
    q=min(1.,max(0.,(t-ON)/(STOP-ON)))
    theta=END*(q*q*(2.-q*q))
    b=point(A,B,theta)
    r=dist(b,D)
    dx,dz=((D[j]-b[j])/r for j in (0,1))
    u=(BC**2-CD**2+r*r)/(2*r)
    h=sqrt(BC*BC-u*u)
    c=b[0]+u*dx+h*dz,b[1]+u*dz-h*dx
    beta=angle(B,C)-angle(b,c)
    gamma=(angle(D,C)-angle(D,c)+pi)%(2*pi)-pi
    return theta,b,c,beta,gamma


def evaluate():
    maximum=jump=0.
    last=None
    pads=[]
    for i in range(1001):
        t=ON+(STOP-ON)*i/1000
        a,b,c,k,l=links(t)
        maximum=max(maximum,abs(dist(A,b)-AB),abs(dist(b,c)-BC),
                    abs(dist(c,D)-CD),dist(point(D,C,l),c))
        if last:jump=max(jump,max(abs(l-x) for l,x in zip((a,k,l),last)))
        last=a,k,l
        if i%100==0:pads.append(dict(t=t,angle=a,B=b,C=c,beta=k,gamma=l))
    assert maximum<1e-10 and jump<.02
    return dict(max_error_m=maximum,max_change_rad=jump,samples=pads)


if __name__=='__main__':
    info=evaluate()
    print(info['max_error_m'],info['max_change_rad'])
    for line in info['samples'][::2]:
        print(*(round(v,4) for v in [line['t'],line['angle']*180/pi,*line['B'],*line['C'],
                                        line['beta']*180/pi,line['gamma']*180/pi]))
