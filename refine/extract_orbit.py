"""Select only measured terrain visible to the F cameras.

Sampled camera matrices: view_sectors.py. Assets: PDS SLDEM2015 float
images, and WAC Hapke-normalized single-band 566 nm reflectance. Native
grid 256 ppd. Coarsen in the distance and weld the level boundaries.
"""
import sys,hashlib
from pathlib import Path
import numpy as np
from scipy.ndimage import minimum_filter,map_coordinates
from sectors import TILE,PPD,grid,locations,W,MID

SHOTS=('F.S1','F.Clear','F.S2','F.S3','F.S4','F.Depart')
RM=1737400.


def tiles(cam):
    # Project the centre of each patch. A 9.4 km safety margin includes
    # its half diagonal, relief and the eight frame camera sampling step.
    east=range(1,145*8)
    north=range(-29*8,31*8-1)
    x,y=np.meshgrid(east,north)
    lon,lat=np.radians((np.array([x,y],float)+.5)/8)
    pos=RM*np.stack([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)],axis=-1)
    level=np.full(x.shape,64,dtype='i')
    for row in cam:
        eye=row[1:4]
        p=row[4:].reshape(3,3)
        h=p[2]
        axes=np.array([p[0]-h,-p[0]-h,p[1]-h,-p[1]-h,-h])
        axes/=np.linalg.norm(axes,axis=1)[:,None]
        visible=pos@eye>np.cos(np.radians(28.))*RM*np.linalg.norm(eye)
        for axis in axes:visible&=(pos@axis>eye@axis-9400.)
        distance=np.linalg.norm(pos[visible]-eye,axis=-1)
        step=np.select([distance<190000.,distance<340000.,distance<515000.],[1,2,4],8)
        level[visible]=np.minimum(level[visible],step)
    # Enforce a maximum 2:1 ratio across every shared edge.
    for _ in range(4):np.minimum(level,minimum_filter(level,size=3)*2,out=level,where=level<64)
    good=level<64
    big=np.pad(level,1,constant_values=64)
    adj=[big[:-2,1:-1],big[1:-1,2:],big[2:,1:-1],big[1:-1,:-2]]
    mask=sum((a<level).astype('i')*(1<<j) for j,a in enumerate(adj))
    return np.column_stack((x[good]*TILE,y[good]*TILE,level[good],mask[good])).astype('i')


def stats(k,rows):
    count=sum((TILE//s)**2 for s in rows[:,2].astype(int))
    x,y,s,_=rows.T
    print(k,len(rows),count,'cells',np.round([x.min()/256,(x.max()+32)/256,
         y.min()/256,(y.max()+32)/256],3),'steps',np.unique(s,return_counts=True)[1].tolist(),flush=True)
    assert not np.any((x>=120*256-32)&(y>=11*256-32))



DIGEST={
 'n.img':'751cd015f0724641c68b9cc630b53dad33d9226841471423440e97f8e13f1b59',
 's.img':'e63b91e7d7575a59a928b64de9da9b7d6aab21a0bffb483e84d97611975967c5',
 'n.raw':'fae77b6f4124421f3394a8b494a5fdef136067baf8a5e7169db22969a3333701',
 's.raw':'e163ff1cd11e6a3a5ded40323638be2717db0a71ab0341a03365c18d195dd871',
 'far.raw':'a456a23d041a8663460fdaa23d045ec81aab311de0a885edb9fe3edb17aaeeb8',
 'far-edge.raw':'5967fb0ba3408510e11fe45b3a0897a817744daffbdf8d9680223db6246e4fc6',
 'n-edge.raw':'5a9aeb0001502cf2f82e6886b0acea488b3256d9a179ab8b99970f94ea6ebc04',
 's-edge.raw':'b7a802eb3e0a80e6a81ceffd0e8fcc8f00a810650f794bf499c9bbeddcabeffd',
 'ne.raw':'b17b8f8fd6dc1ddc1c966e9a86bb599b2813023912d0d1bbdb10cdf3677e274c'}
ZONES=[('n',0,0,24),('n-edge',0,24,31),('s',0,-22,0),('s-edge',0,-29,-22),
       ('ne',120,0,11),('far',120,-22,0),('far-edge',120,-29,-22)]


def verify(src,fetch=False):
    from extract_mare import FILES,files,MIT,LROC
    for name,lo,a,b in ZONES:
        if a>=0:stem,r='0N_60N_',60
        else:stem,r='60S_0S_',0
        url=MIT.replace('512_', '256_')+stem+('120_240' if lo else '000_120')+'_FLOAT.IMG'
        row=4*30720*PPD
        subset=f'{(r-b)*row}-{(r-a)*row-1}'
        FILES['orbit-'+name+'.raw']=(url,subset,DIGEST[name+'.raw'])
    for c in 'ns':
        FILES['orbit-'+c+'.img']=(LROC+c.upper()+'1350.IMG','',DIGEST[c+'.img'])
    files(src,fetch)


def sample_dem(src,keys):
    x,y=keys%W,keys//W-MID
    result=np.full(len(keys),np.nan,dtype='f')
    for tag,left,south,north in ZONES:
        mask=(y>=south*PPD)&(y<north*PPD)&(x>=left*PPD)&(x<(left+120)*PPD)
        if mask.any():
            mem=np.memmap(src/f'orbit-{tag}.raw','<f4',mode='r').reshape(-1,30720)
            assert len(mem)==(north-south)*PPD
            result[mask]=mem[north*PPD-1-y[mask],x[mask]-left*PPD]
    assert np.isfinite(result).all() and -12.<result.min()<result.max()<12.
    return np.rint(result*2000.).astype('<i2')


def sample_iof(src,keys):
    x,y=locations(keys)
    # Merge the visible quadrants, crossing the 0 degree and 90 E edges.
    x=x*76.-.5
    y=y*76.-.5
    lo,hi=int(x.min())-3,int(x.max())+5
    a,b=int(y.min())-4,int(y.max())+5
    chip=np.full((b-a,hi-lo),np.nan,dtype='f')
    for tile,left in [('mare',0),('orbit',6840)]:
        start,stop=max(lo,left),min(left+6840,hi)
        if stop<=start:continue
        for part,low,high in [('s',a,min(b,0)),('n',max(a,0),b)]:
            if low>=high:continue
            mem=np.memmap(src/f'{tile}-{part}.img','<f4',mode='r',offset=27360).reshape(-1,6840)
            ys=mem[::-1] if part=='n' else mem
            block=ys[low:high] if part=='n' else ys[-high:-low][::-1]
            chip[low-a:high-a,start-lo:stop-lo]=block[:,start-left:stop-left]
    assert np.isfinite(chip).all() and .0001<chip.min()<chip.max()<1.,(chip.min(),chip.max())
    field=map_coordinates(chip,[y-a,x-lo],order=1)
    return np.rint(field*10000).astype('<u2')


def run(inputs,src,dest,shots=SHOTS):
    for key in shots:
        rows=tiles(np.load(inputs/(key+'.npy')))
        stats(key,rows)
        if not src:continue
        keys=grid(rows)
        h=sample_dem(src,keys)
        gray=sample_iof(src,keys)
        np.savez_compressed(dest/(key+'.npz'),tiles=rows,h=h,w=gray)
        print('SAMPLES',key,len(h),int(h.min()),int(h.max()),np.percentile(gray,[1,50,99]),flush=True)


if __name__=='__main__':
    src=Path(sys.argv[2]) if len(sys.argv)>2 else None
    if src:verify(src,'--fetch' in sys.argv)
    run(Path(sys.argv[1]),src,Path(__file__).with_name('data'))
