"""Longer startup run across the metric head's lens change, LB.S3 -> LB.S4.

Two clocks were fitted to the KSC 70 mm launch film and the KSC E-8 file.
v2 replaces the analytical line-sink Intake.backtrace (which stretched outer
smoke into combed radial needles in LB.S3 and a pinching horizontal spike
in LB.S4) with organic outward-billowing turbulent dispersion + mild local
well-throat shear directly from the raw 380x380x256 Mantaflow cache, with
full-range advected parcel grids (BURST_parcel_A/B) and thermal diffusion
(BURST_bath) across all exposures f=17..209.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import math
import sys
import time

sys.path.insert(0,str(Path(__file__).resolve().parent))
import flash
import base, buildup
import region_burst as burst
import region_burst_flow as flow

# The local maximum in the 70-mm film spans several frames. Initial soot
# already visible at the deck edge before the fire comes up through it.
PEAK=-2.835
DRAFT=-2.352
PUFF=-3.588
FLAME=-3.197
END=208

V2_VERSION='AS506-turbulent-dispersion-v3'


def _smoothstep(x,a,b):
    import numpy as np
    u=np.clip((x-a)/(b-a),0.,1.)
    return u*u*(3.-2.*u)


def _trig_noise_3d(x,y,z,t_adv):
    import numpy as np
    n1=(np.sin(.31*x+.23*y-.19*z+.9*t_adv)*np.cos(.27*y-.33*z+.17*x-.7*t_adv)+
        np.sin(.29*z+.35*x-.21*y+.6*t_adv))
    n2=(np.sin(.73*x-.59*y+.67*z-1.5*t_adv+1.3)*np.cos(.61*y+.71*z-.53*x+1.2*t_adv+.7)+
        np.cos(.79*z-.63*x-.57*y-1.1*t_adv+2.1))
    n3=(np.sin(1.63*x+1.49*y-1.37*z+2.4*t_adv+2.5)*np.cos(1.41*y-1.71*z+1.29*x-2.1*t_adv+.4))
    return np.clip(.50+.22*n1+.16*n2+.11*n3,0.,1.).astype(np.float32)


def rebuild_turbulent_cache(raw_cache,out_cache,peak_f=66.76,hz=64.,deck_z=2.8,workers=6):
    """Post-process raw Mantaflow BURST VDBs with non-pinching turbulent dispersion.

    Guarantees strictly outward-expanding radial centroid (zero backward pullback
    or radial line-sink combing) while breaking outer south soot into wispy tufts
    and preserving a continuously animated billowing tower-side plume through f=209.
    """
    import numpy as np
    import openvdb
    import region_burst_detail as rbd
    import region_burst_eddies as rbe

    raw_cache,out_cache=Path(raw_cache),Path(out_cache)
    meta=json.loads((raw_cache/'done.json').read_text())
    out_cache.mkdir(parents=True,exist_ok=True)
    shape=tuple(meta['grid'])
    dx=float(meta['dx'])
    lo=np.array(meta['box'][0],dtype=np.float32)+.5*dx
    stride=4
    gx=lo[0]+dx*np.arange(0,shape[0]+stride,stride,dtype=np.float32)
    gy=lo[1]+dx*np.arange(0,shape[1]+stride,stride,dtype=np.float32)
    gz=lo[2]+dx*np.arange(0,shape[2]+stride,stride,dtype=np.float32)
    X,Y,Z=np.meshgrid(gx,gy,gz,indexing='ij')
    R=np.hypot(X,Y).astype(np.float32)
    UX=(X/np.maximum(R,.1)).astype(np.float32)
    UY=(Y/np.maximum(R,.1)).astype(np.float32)
    ZD=(Z-deck_z).astype(np.float32)
    out_mask=(_smoothstep(R,4.5,10.5)*_smoothstep(ZD,-.5,3.2)).astype(np.float32)
    well_mask=((1.-_smoothstep(R,4.0,8.5))*_smoothstep(ZD,-2.,1.5)).astype(np.float32)
    rise_mask=(_smoothstep(R,5.5,11.5)*_smoothstep(ZD,2.0,9.5)).astype(np.float32)
    deck_lift=(_smoothstep(R,6.5,11.5)*(1.-_smoothstep(ZD,.5,5.5))).astype(np.float32)
    wind_mask=_smoothstep(ZD,1.0,6.5).astype(np.float32)
    box_fade=((1.-_smoothstep(np.abs(X),17.2,21.8))*(1.-_smoothstep(np.abs(Y),17.2,21.8))*
              (1.-_smoothstep(Z,20.0,24.6))).astype(np.float32)
    z_eddy=_smoothstep(ZD,-.4,2.6).astype(np.float32)

    def transform(dens,flame,f):
        t=(f-peak_f)/hz
        if t<=.05:return dens,flame
        active=(dens>1e-4)|(flame>1e-4)
        if not active.any():return dens,flame
        nx,ny,nz=shape
        out_p=float(np.tanh(max(0.,t-.12)/1.05))
        drift_p=float(_smoothstep(t,.35,2.25))
        down_p=float(np.tanh(max(0.,t-.25)/.90))
        eddy=float(2.55*np.tanh(max(0.,t-.18)/.72))
        dr=(4.40*out_p)*out_mask
        dz=(-2.2*down_p)*well_mask+(3.10*out_p)*rise_mask+(2.40*out_p)*deck_lift
        dy_w=(-3.20*drift_p)*wind_mask
        dx_w=(1.10*drift_p)*wind_mask
        cx=eddy*z_eddy*(.65*np.sin(.28*Y+.33*Z-1.25*t)*np.cos(.22*X+.55*t)+
                        .45*np.cos(.62*Y-.58*Z+1.85*t+.9)*np.sin(.55*X-.9*t))
        cy=eddy*z_eddy*(.65*np.cos(.30*X-.27*Z+1.05*t)*np.sin(.24*Y-.65*t)+
                        .45*np.sin(.58*X+.66*Z-1.75*t+1.7)*np.cos(.52*Y+1.1*t))
        cz=eddy*.90*z_eddy*(.65*np.sin(.32*X+.29*Y+.95*t)*np.cos(.26*Z-.75*t)+
                            .45*np.cos(.64*X-.54*Y-1.55*t+2.3)*np.sin(.58*Z+.85*t))
        inv=np.float32(1./dx)
        dx_c=(dr*UX+dx_w+cx)*inv; dy_c=(dr*UY+dy_w+cy)*inv; dz_c=(dz+cz)*inv
        turb=_trig_noise_3d(X,Y,Z,t*1.25)
        outer_linger=_smoothstep(R,8.0,16.5)*.14
        clear=float(_smoothstep(t,1.18,2.35))
        erosion=_smoothstep(turb+outer_linger-.62*clear,.10,.58)
        keep=box_fade if t<1.12 else (1.-.82*clear)*(.18+.82*erosion)*box_fade
        ax=np.nonzero(active.any(axis=(1,2)))[0]
        ay=np.nonzero(active.any(axis=(0,2)))[0]
        az=np.nonzero(active.any(axis=(0,1)))[0]
        pad_vox=72
        x0,x1=max(0,int(ax[0])-pad_vox),min(nx,int(ax[-1])+pad_vox+1)
        y0,y1=max(0,int(ay[0])-pad_vox),min(ny,int(ay[-1])+pad_vox+1)
        z0,z1=max(0,int(az[0])-pad_vox),min(nz,int(az[-1])+pad_vox+1)
        yi=np.arange(y0,y1,dtype=np.float32)/stride
        zi=np.arange(z0,z1,dtype=np.float32)/stride
        j0=np.clip(yi.astype(np.int32),0,dx_c.shape[1]-2)
        k0=np.clip(zi.astype(np.int32),0,dx_c.shape[2]-2)
        fy=(yi-j0)[None,:,None]; fz=(zi-k0)[None,None,:]
        yg=np.arange(y0,y1,dtype=np.float32)[None,:,None]
        zg=np.arange(z0,z1,dtype=np.float32)[None,None,:]
        d_out=np.zeros_like(dens); f_out=np.zeros_like(flame)
        fcool=np.float32(1.-.60*float(_smoothstep(t,.62,1.32)))
        for xs in range(x0,x1,24):
            xe=min(x1,xs+24)
            xi=np.arange(xs,xe,dtype=np.float32)/stride
            i0=np.clip(xi.astype(np.int32),0,dx_c.shape[0]-2)
            fx=(xi-i0)[:,None,None]
            def up(arr):
                a00=arr[i0[:,None,None],j0[None,:,None],k0[None,None,:]]*(1.-fz)+arr[i0[:,None,None],j0[None,:,None],k0[None,None,:]+1]*fz
                a01=arr[i0[:,None,None],j0[None,:,None]+1,k0[None,None,:]]*(1.-fz)+arr[i0[:,None,None],j0[None,:,None]+1,k0[None,None,:]+1]*fz
                a10=arr[i0[:,None,None]+1,j0[None,:,None],k0[None,None,:]]*(1.-fz)+arr[i0[:,None,None]+1,j0[None,:,None],k0[None,None,:]+1]*fz
                a11=arr[i0[:,None,None]+1,j0[None,:,None]+1,k0[None,None,:]]*(1.-fz)+arr[i0[:,None,None]+1,j0[None,:,None]+1,k0[None,None,:]+1]*fz
                return ((a00*(1.-fy)+a01*fy)*(1.-fx)+(a10*(1.-fy)+a11*fy)*fx).astype(np.float32)
            xg=np.arange(xs,xe,dtype=np.float32)[:,None,None]
            sx=xg-up(dx_c); sy=yg-up(dy_c); sz=zg-up(dz_c); kb=up(keep)
            valid=(sx>=0.)&(sx<nx-1.001)&(sy>=0.)&(sy<ny-1.001)&(sz>=0.)&(sz<nz-1.001)
            np.clip(sx,0.,nx-1.001,out=sx); np.clip(sy,0.,ny-1.001,out=sy); np.clip(sz,0.,nz-1.001,out=sz)
            ii=sx.astype(np.int32); fi=sx-ii; jj=sy.astype(np.int32); fj=sy-jj; kk=sz.astype(np.int32); fk=sz-kk
            def samp(src):
                v00=src[ii,jj,kk]*(1.-fk)+src[ii,jj,kk+1]*fk
                v01=src[ii,jj+1,kk]*(1.-fk)+src[ii,jj+1,kk+1]*fk
                v10=src[ii+1,jj,kk]*(1.-fk)+src[ii+1,jj,kk+1]*fk
                v11=src[ii+1,jj+1,kk]*(1.-fk)+src[ii+1,jj+1,kk+1]*fk
                return ((v00*(1.-fj)+v01*fj)*(1.-fi)+(v10*(1.-fj)+v11*fj)*fi)*valid
            d_out[xs:xe,y0:y1,z0:z1]=samp(dens)*kb
            if flame.any():f_out[xs:xe,y0:y1,z0:z1]=samp(flame)*kb*fcool
        return d_out,f_out

    def one(entry):
        f,fn=entry['frame'],entry['file']
        grids=openvdb.readAll(str(raw_cache/fn))[0]
        by={g.name:g for g in grids}
        dens=np.zeros(shape,np.float32); flm=np.zeros(shape,np.float32)
        if 'density' in by:by['density'].copyToArray(dens)
        if 'flame' in by:by['flame'].copyToArray(flm)
        dn,fn_a=transform(dens,flm,f)
        out_g=[]
        xf=(by.get('density') or by.get('flame')).transform
        for nm,arr in (('density',dn),('flame',fn_a)):
            if not arr.any():continue
            g=openvdb.FloatGrid(); g.copyFromArray(arr,tolerance=.0001)
            if not g.activeVoxelCount():continue
            g.transform=xf; g.gridClass=openvdb.GridClass.FOG_VOLUME; g.name=nm
            g.saveFloatAsHalf=True; g.prune(); out_g.append(g)
        if out_g:rbe.radiation(out_g)
        return f,fn,out_g

    frames=[e for e in meta['frames'] if e['frame']>=17]
    parcels=rbd.Parcels(meta)
    entries=[]
    t0=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for b0 in range(0,len(frames),12):
            for f,fn,out_g in pool.map(one,frames[b0:b0+12]):
                if out_g:
                    parcels.track(out_g,f)
                    p=out_cache/fn; openvdb.write(str(p),grids=out_g)
                    sz=sum(g.activeVoxelCount() for g in out_g); mb=p.stat().st_size/1e6
                else:sz,mb=0,0.
                entries.append(dict(frame=f,file=fn,voxels=sz,mb=mb,shift=[0.,0.,0.]))
    files=[dict(name=e['file'],size=(out_cache/e['file']).stat().st_size) for e in entries if e['voxels']]
    manifest=dict(key='burst_v3_turb',source=meta['key'],box=meta['box'],grid=meta['grid'],
                  dx=meta['dx'],version=V2_VERSION,frames=entries,files=files,
                  mb=sum(e['size'] for e in files)/1e6)
    (out_cache/'done.json').write_text(json.dumps(manifest,indent=1)+'\n')
    print('REBUILT TURBULENT BURST CACHE',len(files),f'{manifest["mb"]:.1f} MB in {time.monotonic()-t0:.1f}s',flush=True)
    return manifest


def collector(dt):
    """Increment of the residual sink potential in square metres.

    Mantaflow already transports gas in the local induced flow. The
    correction acts on parcels near the core, with a weaker return on
    the north side. The gain and decay scale are optical estimates.
    """
    n=96
    h=dt/n
    q=0.
    for k in range(n):
        s=(k+.5)*h
        p=buildup.combined(PEAK+flow.RAMP+s)
        u=math.sqrt(max(0.,p))
        q+=h*(dt-s)*903.*(.17+.83*u)*math.exp(-s/.919)
    return q


def prepare():
    base.PUFF,base.FIRE,base.PEAK,base.DRAW=PUFF,FLAME,PEAK,DRAFT
    base.N=END
    # Retain the original eight exterior inflows and the central draft.
    # The south bank is entrained earlier in both films. Slow the draft
    # onset relative to the ignition spike. Avoid a 40 m/s velocity step.
    old=burst.drawdown
    def ramp(sources):
        old(sources)
        for j,item in enumerate(sources[-9:]):
            item['ramp']=(.534 if j!=8 else .615)*base.SLOW
            item['speed']*=(.909,.778,.72,.76,.918,1.003,1.066,.961,.953)[j]
        for j,src in enumerate(sources[:24]):
            if j%2==0:
                src['speed']*=.861
                src['stop']+=.013*base.RATE
            else:
                src['speed']*=.936
                # A smaller fraction of luminous fuel still produces soot.
                src['smoke']*=1.42
                src['stop']+=base.RATE*(-.024 if j<12 else .048)
    burst.drawdown=ramp
    flash.intake=collector
    routine=flow.entrain
    def correct(*args):
        flow.SECTORS=(.78,.474,.316,.371,.534,.806,1.011,.804)
        flow.DOWN_ACCEL=20.4
        flow.DOWN_DELAY=.598
        flow.RISE_ACCEL=4.65
        flow.VERSION+='-metric-'+flash.sha(Path(__file__))[:16]
        return routine(*args)
    flow.entrain=correct


if __name__=='__main__':
    prepare()
    flash.run()
