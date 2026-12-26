"""Private build-tree changes for the moving mast, vehicle, wind and deluge.

Model the plate trip at 19 mm vehicle travel. Estimate the following
boom motion from E-8, comparing like phases of the two visible booms.
Water flow from twenty-nine deck nozzles and a separate well curtain
per Apollo 11 Press Kit, pp. 168/171 of the digital copy. The lag to
atomization and the shape of the pressure ramp remain interpretations.
"""
from pathlib import Path


def patchpad(src,patch,keys):
    c=src/'scenes/LC'
    b=src/'scenes/LB'
    pad=src/'kit/pad/shared.py'
    (src/'kit/pad/pad_rise.py').write_bytes(Path(__file__).with_name('rise.py').read_bytes())
    patch(pad,'    return _interp(RISE,T,True)','''    if T<=6.:
        from pad_rise import height
        return height(T)
    return _interp(RISE,T,True)''')
    # Rise of 19 mm arms the retracting carrier. The counterweight
    # turns later. Stow the cover only once the boom enters the hood.
    patch(pad,'ML_TAIL_T=(.45,1.05)','from pad_rise import TRIP as ML_TRIP\nML_TAIL_T=(ML_TRIP,2.135)')
    patch(pad,'(ML_TAIL_T[0],.535)','(ML_TAIL_T[0],ML_TRIP+.085)')
    patch(pad,'(.49,ML_TAIL_T[1])','(.790,ML_TAIL_T[1])')
    patch(pad,'progress((1.05,1.36))','progress((2.135,2.48))')
    if any(k.startswith('LB.') for k in keys):
        patch(b/'base.py','WATER = .30,.45,.60,2.','WATER = .30,s.ML_TRIP,.60,2.30')
        patch(b/'base.py','VISOR_CLOSE = .49,1.05,1.36','VISOR_CLOSE = .790,2.135,2.48')
        patch(b/'base.py','MAST_LIFT,.53,.535,MAST_PARK','MAST_LIFT,THROW+.08,THROW+.085,MAST_PARK')
        patch(b/'base.py','TRIP_RISE = .15,.019','TRIP_RISE = .1524,.019')
        m=b/'region_masts.py'
        patch(m,'TRAVEL_END = .535','TRAVEL_END = base.THROW+.085')
        patch(m,'base.samples(18,26)','base.samples(18,30)')
        patch(m,'(.467,.0202),(.526,-.002)','(base.THROW+.017,.0202),(base.THROW+.076,-.002)')
        patch(m,'(.562,.00053),(.616,0.)','(base.THROW+.112,.00053),(base.THROW+.166,0.)')
    if not any(k.startswith('LC.') for k in keys):return
    # Quench sprays start on release. Delay the white phase until a
    # sufficient discharge reaches the hot deck. Keep the curtain at +2 s.
    patch(c/'base.py','WATER_T=s.ML_NOZZLES,s.ML_CURTAIN_Z,2.',
          'WATER_T=s.ML_NOZZLES,s.ML_CURTAIN_Z,2.30')
    patch(pad,'z+.41),(1.37,1.),26.,(-x,-y,2.75),smoke=.58',
          'z+.255),(1.37,1.),19.,(-x,-y,1.23),smoke=.39')
    patch(pad,'heat=1.3,spread=.29,start=cue(2.),ramp=.265*slow',
          'heat=1.3,spread=.235,start=cue(1.57),ramp=.925*slow')
    patch(pad,'start=cue(2.),ramp=.31*slow','start=cue(2.30),ramp=.31*slow')
    patch(pad,'start=cue(2.094),ramp=.46*slow','start=cue(2.394),ramp=.58*slow')
    patch(pad,'max(2,math.floor(T-.72))','max(0,math.floor(T-.72))')
    patch(pad,'if t<2.012: continue','if t<.312: continue')
    patch(pad,'r.uniform(14.,27.)*_ease((t-2.)/.28)','r.uniform(14.,20.)*_ease((t-.3)/1.95)')
    patch(pad,'r.uniform(.06,.42))))*speed','r.uniform(.035,.148))))*speed')
    s=c/'region_spray.py'
    patch(s,'centre.z+=.93','centre.z+=.61')
    patch(s,'2.22*len(chunk),2.94),26.','2.22*len(chunk),1.89),19.')
    patch(s,'(-centre.x,-centre.y,2.75),smoke=.48,heat=1.30,spread=.29',
          '(-centre.x,-centre.y,1.23),smoke=.34,heat=1.30,spread=.235')
    patch(s,'start=b.frame_at(ON),ramp=.265*b.SLOW','start=b.frame_at(1.57),ramp=.925*b.SLOW')
    patch(s,'start=b.frame_at(ON+.094),ramp=.46*b.SLOW','start=b.frame_at(ON+.094),ramp=.58*b.SLOW')
    # Keep the existing projected area per head. Jet particles and
    # necks begin before f=1, returning mist follows the hot impact.
    w=c/'region_spray_water.py'
    patch(w,'FAN_SPEED = (19.0, 24.0)','FAN_SPEED = (16.4, 20.3)')
    patch(w,'a=U(.193,.333)','a=U(.065,.128)')
    patch(w,'    liner=rim(rng)','''    for j in primary+tufts:
        j.start+=.30-T
        j.rise+=1.73
    liner=rim(rng)''')
    patch(w,'        if t<0: return np.broadcast_to(p,coords.shape).reshape(-1,3).copy()',
          '        if t<0 and slots: return np.broadcast_to(p,coords.shape).reshape(-1,3).copy()')
    patch(w,'f0=math.floor(b.frame_at(T))','f0=-2 if name.endswith("Ligaments") else math.floor(b.frame_at(T))')
    patch(w,'((b.frame_at(T),0.),(f0+1,10.)','((min(b.frame_at(T),f0+.999),0.),(f0+1,10.)')
    patch(w,'t=U(.018,T_MAX)\n            a=min(1.,t/j.rise)',
          't=U(j.start+.018,T_MAX)\n            a=min(1.,(t-j.start)/j.rise)')
    patch(w,'z0=j.pitch+N(-.011,.081)','z0=j.pitch+N(-.011,.046)')
    patch(w,'N(0.,.039,n0))+scatter*N(0,1,n)+.022','N(0.,.027,n0))+scatter*N(0,1,n)+.014')
    # Two additional adjacent shots use the same steam clocks even
    # though their actual fields of view are above the launch deck.
    patch(s,'VALVE_COMMAND = 13.','VALVE_COMMAND = b.frame_at(.30)')
    print('AS-506 deck timings',keys,flush=True)
