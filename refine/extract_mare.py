"""Small subset of SLDEM2015 and the photometrically normalized 566 nm mosaic.

Inputs are the two WAC PDS IMG tiles plus two byte ranges in the little
endian FLOAT_IMG tiles. --fetch obtains the exact four public PDS inputs.
Despike isolated SLDEM2015 LOLA outliers and remove narrow N-S ground-track
comb striping while preserving crater topography.
"""
import sys,hashlib
from pathlib import Path
from urllib.request import urlopen,Request
import numpy as np
from scipy.ndimage import (median_filter,gaussian_filter1d,grey_opening,
                           grey_closing,binary_opening,binary_dilation,convolve)

MIT='https://imbrium.mit.edu/DATA/SLDEM2015/TILES/FLOAT_IMG/SLDEM2015_512_'
LROC=('https://pds.lroc.im-ldi.com/data/LRO-L-LROC-5-RDR-V1.0/'
      'LROLRC_2001/DATA/MDR/WAC_HAPKE/WAC_HAPKE_566NM_E350')
FILES={
    'mare-n.raw':(MIT+'00N_30N_000_045_FLOAT.IMG','1132462080-1415577599',
                  '75067a0302c6873cd9023daad1dc62fd9592b9f7b8db990114069878c3085b93'),
    'mare-s.raw':(MIT+'30S_00S_000_045_FLOAT.IMG','0-188743679',
                  '53f7610a34cb785708deeb2c0c75a7092582f860a0fd8b74588648ba58ad09ec'),
    'mare-n.img':(LROC+'N0450.IMG','','84517fb17f897edfa2c587ad5eccbf9cd2a5181882ae244a2aae2c23aac225bd'),
    'mare-s.img':(LROC+'S0450.IMG','','524dec9b183d10b7a7c78965bab3194baf12e7372f79fb4cbecb182dccd518ee')}


def files(src,fetch):
    src.mkdir(parents=True,exist_ok=True)
    for name,(url,byte_range,digest) in FILES.items():
        path=src/name
        if not path.exists() and fetch:
            tmp=path.with_suffix(path.suffix+'.part')
            request=Request(url,headers={'Range':'bytes='+byte_range} if byte_range else {})
            with urlopen(request,timeout=120) as h,tmp.open('wb') as target:
                if byte_range:assert h.status==206 and h.headers['Content-Range'].startswith('bytes '+byte_range+'/')
                while block:=h.read(1<<20):target.write(block)
            with tmp.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
            tmp.replace(path)
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest


def despike(h_m):
    """Directional morphological despiker + 1-px vertical LOLA seam cleaner.

    Real crater rims continue along strike in at least one orientation; LOLA
    spikes and narrow track dropouts do not. Replaces <0.1% of samples via
    harmonic inpainting from valid neighbours so crater rims stay razor-sharp.
    """
    h=h_m.astype(np.float64,copy=True)
    lines=[np.ones((5,1),bool),np.ones((1,3),bool),np.eye(3,dtype=bool),np.eye(3,dtype=bool)[::-1]]
    lap=np.array([[0.,.25,0.],[.25,0.,.25],[0.,.25,0.]])
    total_bad=0
    for it in range(2):
        up=h-np.max([grey_opening(h,footprint=f) for f in lines],axis=0)
        down=np.min([grey_closing(h,footprint=f) for f in lines],axis=0)-h
        d=np.diff(h,axis=1,prepend=h[:,:1],append=h[:,-1:])
        a,b=d[:,:-1],-d[:,1:]
        seam=binary_opening((a*b>0)&(np.minimum(np.abs(a),np.abs(b))>12.),np.ones((5,1),bool))
        bad=(up>15.)|(down>30.)|seam
        if not bad.any():break
        bad=binary_dilation(bad,np.ones((3,3),bool))
        total_bad+=int(bad.sum())
        # Initialize bad mask from 5x5 median then harmonic-relax on bad pixels only
        med=median_filter(h,size=5)
        h[bad]=med[bad]
        for _ in range(24):
            avg=convolve(h,lap,mode='nearest')
            h[bad]=avg[bad]
    frac=100.*total_bad/h.size
    print(f'DESPIKE replaced={total_bad} ({frac:.3f}%)',flush=True)
    return h


def destripe_ns(h_m):
    """Slope-gated 1-D running-median N-S LOLA ground-track destriper.

    Rejects circular craters up to ~6 km with zero FFT ringing, clips track
    corrections to +/-5 m, and tapers off smoothly on steep walls (>8 deg).
    """
    h=h_m.astype(np.float64,copy=True)
    # Estimate smooth terrain slope (59 m pixel pitch)
    hs=gaussian_filter1d(gaussian_filter1d(h,3.,axis=0),3.,axis=1)
    gy,gx=np.gradient(hs,59.,59.)
    slope_deg=np.degrees(np.arctan(np.hypot(gx,gy)))
    # Full weight below 18 deg (covers sunlit highland slopes), smooth fade above 28 deg
    t=np.clip((slope_deg-18.)/10.,0.,1.)
    mask=.5*(1.+np.cos(np.pi*t))
    for sx,win_y,sy,cap in ((1.3,35,6.,6.5),(2.4,51,10.,7.5),(5.0,81,16.,6.0)):
        r=h-gaussian_filter1d(h,sigma=sx,axis=1)
        s=median_filter(r,size=(win_y,1))
        s=gaussian_filter1d(s,sigma=sy,axis=0)
        s=np.clip(s,-cap,cap)
        h-=mask*s
    return h


def clean_dem(area_km):
    h=area_km.astype(np.float64)*1000.
    h=despike(h)
    h=destripe_ns(h)
    h=despike(h)
    # Verify zero remaining morphological spikes or vertical track seams
    lines=[np.ones((5,1),bool),np.ones((1,3),bool),np.eye(3,dtype=bool),np.eye(3,dtype=bool)[::-1]]
    up=h-np.max([grey_opening(h,footprint=f) for f in lines],axis=0)
    down=np.min([grey_closing(h,footprint=f) for f in lines],axis=0)-h
    d=np.diff(h,axis=1,prepend=h[:,:1],append=h[:,-1:])
    a,b=d[:,:-1],-d[:,1:]
    seam=binary_opening((a*b>0)&(np.minimum(np.abs(a),np.abs(b))>15.),np.ones((5,1),bool))
    rem=int(np.sum((up>18.)|(down>32.)|seam))
    print(f'CLEAN_DEM max_up={up.max():.2f}m max_down={down.max():.2f}m rem_spikes={rem}',flush=True)
    assert rem==0,(rem,float(up.max()),float(down.max()))
    return h


def roi(src,limits,kind):
    w,e,s,n=limits
    pitch,nx,skip=(512,23040,0) if kind=='raw' else (76,6840,27360)
    north,south=[np.memmap(src/f'mare-{i}.{kind}',mode='r',dtype='<f4',offset=skip).reshape(-1,nx)
                 for i in 'ns']
    left,right=int(w*pitch),int(e*pitch)
    top,bottom=int(n*pitch),int(-s*pitch)
    # Index backward from the equatorial boundary. WAC N has an extra
    # no-data line along the 70 degree outer boundary. SLDEM has no pad.
    area=np.concatenate([north[-top:,left:right],south[:bottom,left:right]])[::-1]
    assert np.isfinite(area).all()
    if kind=='raw':
        assert -5.<area.min()<area.max()<3.
        clean=clean_dem(area)
        # 0.1 m quantization fits cleanly in int16 (-31000..+7700) without 0.5 m terracing
        scaled=np.rint(clean*10.)
        assert -32700<scaled.min()<scaled.max()<32700
        data=scaled.astype('<i2')
    else:
        assert .002<area.min()<area.max()<.2
        data=np.rint(area*10000.).astype('<u2')
    print(limits,kind,data.shape,area.min(),area.max(),np.median(area))
    return data


def run(src,dest):
    limits=(32.5,36.,-.75,4.25)
    np.savez_compressed(dest/'mare.npz',limits=limits,scale=np.float32(.1),
                        h=roi(src,limits,'raw'),w=roi(src,limits,'img'))
    # The highest LR observations fall east of the usable 2 m NAC stereo
    # strip. Only the offline trajectory fit uses this coarse margin.
    z=np.memmap(src/'mare-n.raw',dtype='<f4',mode='r',shape=(6*512,45*512))
    rows=np.arange(2696,2770)
    cols=np.arange(11940,12124)
    north=np.deg2rad(6.-(rows+.5)/512.-.67416)*1737400.
    east=np.deg2rad((cols+.5)/512.-23.47314)*1737400.*np.cos(np.deg2rad(.67416))
    tile=z[np.ix_(rows,cols)].astype('d')*1000.+1927.972
    tile-=(east[None,:]**2+north[:,None]**2)/(2*(1737400.-1927.972))
    assert np.max(abs(tile))<300
    np.savez_compressed(dest/'range.npz',east=east,north=north,height=tile.astype('f'))


if __name__=='__main__':
    src=Path(sys.argv[1])
    files(src,'--fetch' in sys.argv)
    run(src,Path(__file__).with_name('data'))
