"""Rigid-body tower clearance estimate for the 24 fps launch insert.

At T+1.7 … +9.7 s apply the film's programmed yaw. Integrate the
horizontal component of specific thrust, not the apparent tilt times
the height climbed. Recover the moving nozzle datum from the mass
centre. Neglect wind, pad misalignment, flexibility and lateral drag.
"""
from functools import lru_cache
from math import cos, radians, sin, tan


def pitch(t):
    def rise(u):
        u=max(0.,min(1.,u))
        return u*u*(3.-2.*u)
    return radians(1.5*rise((t-1.7)/4.)*(1.-rise((t-5.7)/4.)))


@lru_cache(maxsize=2048)
def shift(t):
    if t<=1.7:
        return 0.
    dt = (min(9.7,t)-1.7)/192.
    s = 0.
    for i in range(192):
        u=1.7+(i+.5)*dt
        # Fit the vertical component to the velocity keys of pad/shared.RISE.
        a=2.12+.042*u
        s+=(t-u)*(9.80665+a)*tan(pitch(u))*dt
    return -s + (38.+.16*t)*sin(pitch(t))


def prepare(src,patch):
    import json
    from pathlib import Path
    c=src/'scenes/LC'
    (src/'kit/pad/tower.py').write_bytes(Path(__file__).read_bytes())
    n=218
    con=json.loads((c/'contracts.json').read_text())
    next(x for x in con['shots'] if x['id']=='S4')['frames']=n
    (c/'contracts.json').write_text(json.dumps(con))
    pad=src/'kit/pad/shared.py'
    patch(pad,"    root.location=Vector(root['origin']) + base @ Vector((0.,0.,0. if flight else rise(T)))",
          """    import tower
    root.location=Vector(root['origin']) + base @ Vector((0.,0. if flight else tower.shift(T),0. if flight else rise(T)))""")
    patch(pad,'            lamp.location.z=z','''            import tower
            lamp.location.y=tower.shift(T)
            if frame is not None: lamp.keyframe_insert('location',index=1,frame=frame)
            lamp.location.z=z''')
    patch(c/'base.py',"'S4': (186, 61, 6.8375, 24.)","'S4': (186,218,.30,24.)")
    patch(c/'base.py','    return Vector((0.,0.,s.rise(t)))','    import tower\n    return Vector((0.,tower.shift(t),s.rise(t)))')
    # Each outlet has its own ramp and pre-roll. Start the flame column
    # early enough for the kerosene wake to exist on the release frame.
    patch(c/'region_fire.py','100.68, 150, 31','100.68, 168, 102')
    patch(c/'region_spray.py','WARM_S4 = 58','WARM_S4 = 96')
    sh=c/'shot_s4.py'
    patch(sh,'frames=77, first_frame=-7','frames=234, first_frame=-7')
    patch(sh,'lambda f: .76 + .0028*f','lambda f: .18+.79*min(1.,max(0.,(f-8)/43.))')
    patch(sh,'for f in range(-8,71):','for f in range(-8,base.N+10):')
    patch(sh,'h = s.rise(base.time_at(f)) - 3.9 - base.DECK_Z',
          'h = max(.01,s.rise(base.time_at(f)) - 3.9 - base.DECK_Z)')
    # The original negative and positive handles repeated f1 and f61 and
    # continued the trajectory outside the edit. This cut uses just 1..N.
    patch(sh,"elif name.endswith('_0061'):","elif name.endswith('_0218'):")
    patch(sh,'edge, end = 61, 70','edge, end = 218, 227')
    patch(sh,'0 if edge == 1 else 62','0 if edge == 1 else 219')
    patch(sh,'co.x != 62:', 'co.x != 219:')
    patch(sh,'range(63,71)','range(220,228)',2)
    patch(sh,'range(64,71)','range(221,228)')
    # The S4 look was set near the end of this interval. Use a tighter
    # field of view at release. The pull is keyed in the rendering pass.
    print('CLEARANCE',[(t,round(shift(t),3)) for t in [1.7,3,5,7,9.7,10.8]],flush=True)
