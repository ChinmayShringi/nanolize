"""Rigid descent leg model in a single local frame. SI units.

The top hinge and swing are fitted values constrained by both LM-5
assembly photographs and the space inside the adapter. Positive y is
inboard here. The two deployment links share a knee. The secondary strut
attaches to the primary, not directly to the spacecraft.
"""
from math import radians,sin,cos,hypot,dist,asin,sqrt,atan2,degrees

R=2.780
SPAN=4.242
H=(0.,-R,2.874)
B=(0.,-SPAN,.100)
K=(1.1195,-2.996,1.190)
P=(.830,-2.054,1.610)
PORTION=.375
ANGLE=radians(44.3)
LENGTH=dist(H,B)
SILL=.280
LM=84.944


def rotate(p,t):
    x,y,z=p
    return x,y*cos(t)-z*sin(t),y*sin(t)+z*cos(t)


def add(p,q):
    return tuple(a+b for a,b in zip(p,q))


def rel(p,q):
    return tuple(a-b for a,b in zip(p,q))


def foot(t):
    return add(H,rotate(rel(B,H),t))


def yoke(t):
    return tuple((1.-PORTION)*a+PORTION*b for a,b in zip(foot(t),H))


def options(t):
    # Side elevation with the projection of each link onto the y,z
    # plane held constant (the x separation is known and constant).
    r=dist(P[1:],K[1:])
    l=dist(K[1:],yoke(0.)[1:])
    e=yoke(t)
    d=dist(P[1:],e[1:])
    u=(r*r+d*d-l*l)/(2.*d)
    h=sqrt(r*r-u*u)
    y,z=(e[1]-P[1])/d,(e[2]-P[2])/d
    return tuple((K[0],P[1]+y*u+s*z*h,P[2]+z*u-s*y*h) for s in (-1,1))


STOWED=foot(ANGLE)
KNEE=options(ANGLE)[0]
FOLD=add(STOWED,rotate((0.,.335,-.086),ANGLE))
PROBE=180.-degrees(ANGLE)+degrees(asin((FOLD[1]+2.201)/1.599))
CLIP=add(FOLD,rotate((0.,0.,-1.599),radians(PROBE)+ANGLE))


if __name__=='__main__':
    print('LM-5',STOWED,'hinge',H,'knee',KNEE,'clevis',PROBE,'clip',CLIP)
    for t,k in ((0.,K),(ANGLE,KNEE)):
        print(degrees(t),dist(P,k),dist(k,yoke(t)),dist(foot(t),H))
    for j in range(6):
        print(j,options(ANGLE*(j/5)))
