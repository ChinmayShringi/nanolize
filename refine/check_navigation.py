"""Independent regressions against CR-61291 Table 2.2 and the cabin transcript."""
import json
from math import degrees
from pathlib import Path
import numpy as np
from navigation import KNOTS, FIRST_MOTION, state, trace, disc

# Columns on PDF p.63 (parking), 88 (TLI), independently printed from
# the vector states on pp.71, 96. Compare like quantities, including
# spherical radius and *geodetic* latitude, not geocentric latitude.
SUBPOINTS=[
    (721,6563305.81,32.6956,-51.77),
    (726,6563304.44,32.6987,-51.39),
    (731,6563303.13,32.7006,-51.01),
    (736,6563301.81,32.7011,-50.62),
    (9847,6576179.44,-5.3769,172.05),
    (9855,6576197.44,-5.0857,172.48),
    (9857,6576201.81,-5.0129,172.58),
    (9857.5,6576202.94,-4.9947,172.61),
    (9867,6576227.56,-4.6469,173.12),
    (10087,6603450.75,4.2464,-173.85),
    (10097,6608194.94,4.6876,-173.19),
    (10107,6613500.00,5.1315,-172.52),
    (10117,6619403.94,5.5780,-171.83),
    (10127,6625944.63,6.0270,-171.15),
    (10197,6692723.50,9.2263,-166.07),
    (10203.8,6701429.13,9.5412,-165.55),
    (10207,6705673.38,9.6893,-165.31),
    (10213.8,6714982.94,10.0028,-164.78),
]


def crossing(index):
    lo,hi=10100.,10116.
    for i in range(31):
        mid=(lo+hi)*.5
        if disc(mid)[0][index]>0.:hi=mid
        else:lo=mid
    return round((lo+hi)*.5,4)


def main():
    assert list(KNOTS[:,0])==[s[0] for s in SUBPOINTS]
    residuals=[]
    for (t0,r,phi,l),knot in zip(SUBPOINTS,KNOTS):
        t=t0+FIRST_MOTION
        d=trace(t)
        pos,b,g,s,alpha=state(t)
        assert np.linalg.norm(pos-knot[1:4])<1e-6
        for basis in (b,g):
            assert np.linalg.norm(basis.T@basis-np.eye(3))<1e-9
            assert abs(np.linalg.det(basis)-1.)<1e-9
        residuals.append([t0, d['radius_m']-r, d['lat']-phi, d['lon']-l])
        assert .26<degrees(alpha)<.264
    maximum=np.max(np.abs(residuals),axis=0)[1:]
    # Positions printed to 0.1 m. GRR, azimuth and pad lat/lon are
    # rounded in the transform. Longitude is printed to only 0.01 deg.
    assert np.all(maximum<[.22,.001,.0055]),maximum
    risetimes=[crossing(i) for i in (-1,32,0)]
    assert 10106.<risetimes[0]<10107.<risetimes[1]<risetimes[2]<10114.
    assert max(disc(9856.2)[1])==0. and min(disc(10203.03)[1])>.99999
    strength=np.stack([disc(10107.+(f-49)/24.)[1] for f in range(1,215)])
    assert np.all(np.diff(strength,axis=0)>=-1e-12)
    assert strength[-1,0]>strength[-1,1]>strength[-1,2]>0.
    print('Max errors (m, deg, deg)',maximum,'rises at GET (s)',risetimes)
    qa=Path(__file__).resolve().parents[1]/'out/refine/qa'
    qa.mkdir(parents=True,exist_ok=True)
    (qa/'navigation-check.json').write_text(json.dumps(dict(
        columns=['from_first_motion_s','r_error_m','lat_error_deg','lon_error_deg'],
        residuals=residuals,abs_max=maximum.tolist(),first_center_last_s=risetimes,
        onboard_call_s=10107.,last_frame_RGB=strength[-1].tolist(),
        reference_states=[trace(t) for t in (726.,9856.20,10107.,10203.03)]),indent=2)+'\n')


if __name__=='__main__':main()
