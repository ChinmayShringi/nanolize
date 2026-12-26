"""AS-506 release. Times are range seconds, positions relative to the mobile launcher.

The AS-506 evaluation (tables 2-2, 4-1, 11-1, 20-1 and fig 9-1) records
first motion at +.30, 10.47 m/s² specific acceleration then, and release
force falling to zero ~.60 s after that. The trace has a data dropout.
Integrate a family of accelerations with a constrained 6-inch draw.
The effective acceleration between these endpoints is inferred. This
does not presume all draw pins have the same measured load history.
"""
START=.30
END=.90
TRAVEL=6*.0254
MASS=2899008.
G=9.79
A0=10.47-G
AF=34.624e6/(MASS-13200.*(END-START))-G


def draw(t,m):
    # Piecewise linear acceleration, with the last two knots chosen at
    # changes in slope of the force envelope. State is (height,speed).
    v=y=0.
    a=A0
    x=START
    for stop,b in ((.35,m),(.49,m-.05),(.64,.86),(.76,1.18),(END,AF)):
        h=max(0.,min(t,stop)-x)
        slope=(b-a)/(stop-x)
        y+=h*(v+h*(a*.5+h*slope/6.))
        v+=h*(a+h*slope*.5)
        x=stop
        a=b
    return y,v


LEVEL=(TRAVEL-draw(END,0.)[0])/(draw(END,1.)[0]-draw(END,0.)[0])
SPEED=draw(END,LEVEL)[1]
# Meet the existing 34 m / 12.6 m/s photo-registration anchor at T+6.
D=6.-END
U=34.-TRAVEL-D*(SPEED+.5*D*AF)
V=D*(12.6-SPEED-D*AF)
B=4*U-V
C=V-3*U


def height(t):
    if t<=START:return 0.
    if t<END:return draw(t,LEVEL)[0]
    assert t<=6.00000001,t
    dt=t-END
    u=dt/D
    return TRAVEL+dt*(SPEED+.5*dt*AF)+u**3*(B+u*C)


def trip():
    lo,hi=START,END
    for i in range(48):
        m=.5*(lo+hi)
        if height(m)<.019:lo=m
        else:hi=m
    return .5*(lo+hi)


TRIP=trip()


def carrier(t):
    """Local travel of the TSM carriage, m. Follow with the boom, rad."""
    x=max(0.,min(1.,(t-TRIP)/.085))
    return .215*x*x*(3.-2.*x)


if __name__=='__main__':
    print('a at release, knee, free',A0,LEVEL,AF,'m/s²')
    print('trip',TRIP,'s','draw end',height(END),'m speed',SPEED,'m/s')
    for t in (.30,.45,.6,.73,.8,.90,1.,1.7,2.,3.,4.,5.,6.):
        h=.0001
        x=min(t,6.-2*h)
        p,q,r=height(x-h),height(x),height(x+h)
        print('%.2f %.5f %.4f %.4f'%(t,height(t),(r-p)/(2*h),(p+r-2*q)/(h*h)))
