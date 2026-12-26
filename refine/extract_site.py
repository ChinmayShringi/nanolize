"""Prepare the small local-coordinate LROC tile used by the approach.

Run with Python, scipy and tifffile, passing the ASU DTM and browse orthophoto.
No other part of the render depends on scipy or tifffile.
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter, map_coordinates

DTM = "920da622e3d7c3f047c67a970b5429aaadf00f886804e3fc6c72f6e5298043e9"
NAC = "9f8c20a161d89de0ba6a81113523f5d8273ea4aa7b8362639bbadc8dd8236724"
LAT, LON = .67416, 23.47314
RADIUS = 1737400.


def read(path, sha):
    with open(path, 'rb') as fp:
        if hashlib.file_digest(fp, 'sha256').hexdigest() != sha:
            raise ValueError(f'Unexpected LROC product {path}')
    with tifffile.TiffFile(path) as source:
        tags = source.geotiff_metadata
    assert tags['GTRasterTypeGeoKey'] == 1 and tags['ProjCenterLongGeoKey'] == 180.
    assert tags['GeogSemiMajorAxisGeoKey'] == RADIUS and tags['ProjStdParallel1GeoKey'] == 1.
    x0, y0 = tags['ModelTiepoint'][3:5]
    px, py = tags['ModelPixelScale'][:2]
    # The tiepoint denotes the NW corner. Grid samples are at cell centres.
    x = (np.radians(LON-180.)*RADIUS*np.cos(np.radians(1.))-x0)/px-.5
    y = (y0-np.radians(LAT)*RADIUS)/py-.5
    return tifffile.memmap(path), x, y, px


def extract(dtm, ortho):
    z, u0, v0, step = read(dtm, DTM)
    image, uc, vc, pixel = read(ortho, NAC)
    u = int(np.floor(u0)) + np.arange(-470, 491)
    v = int(np.floor(v0)) + np.arange(-303, 330)
    east, north = (u-u0)*step, (v0-v)*step
    heights = z[np.ix_(v,u)].astype(np.float64)
    assert np.isfinite(heights).all() and -2200 < heights.min() < heights.max() < -1650
    radius = np.hypot(east[None,:], north[:,None])
    datum = np.median(heights[(radius>6)&(radius<15)])
    # LROC measures radius. Our forward model uses a tangent plane at the LM.
    h = heights - datum - radius**2 / (2*(RADIUS+datum))
    # Pool the local high-frequency contrast, *not* absolute sunlit radiance.
    # Avoid imprinting the NAC image's opposite shadows or the modern LM.
    a = np.floor(uc+east[0]/pixel).astype(int)-26
    b = np.floor(vc-north[0]/pixel).astype(int)-26
    crop = image[b:b+len(north)*4+52,a:a+len(east)*4+52].astype('f')
    small = crop-gaussian_filter(crop, 1.75)
    high = np.sqrt(gaussian_filter(np.minimum(small**2, 48**2), 6.))
    y, x = np.broadcast_arrays(vc-b-north[:,None]/pixel, uc-a+east[None,:]/pixel)
    texture = map_coordinates(high, [y,x], order=1)
    valid = (radius>50)&(radius<780)
    texture = np.clip((texture/np.median(texture[valid])-1)*.33,-1,1)
    texture[radius<30] = 0.
    out = Path(__file__).parent/'data'/'tranquility.npz'
    np.savez_compressed(out, east=east.astype('<f4'), north=north.astype('<f4'),
                        height_mm=np.rint(h*1000).astype('<i4'), roughness=np.rint(texture*127).astype('i1'),
                        datum=datum)
    print('Datum (m)',datum, 'tile',h.shape, 'extrema',h.min(),h.max(), 'bytes',out.stat().st_size)
    # A second, filtered 6 m grid covers the western horizon. Keep clear
    # of the LROC stereo overlap boundary and check all heights explicitly.
    u = int(np.floor(u0))+np.arange(-1452,520,3)
    v = int(np.floor(v0))+np.arange(-1440,1441,3)
    tile = z[v[0]-2:v[-1]+3,u[0]-2:u[-1]+3].astype('f')
    assert tile.min()>-2200 and tile.max()<-1650
    west = gaussian_filter(tile, .93)[2:-2:3,2:-2:3].astype('d')
    e,n=(u-u0)*step,(v0-v)*step
    west -= datum + (e[None,:]**2+n[:,None]**2)/(2*(RADIUS+datum))
    np.savez_compressed(out.with_name('horizon.npz'),east=e.astype('<f4'),
                        north=n.astype('<f4'),height_cm=np.rint(west*100).astype('<i2'))
    for a,b,r in [(540,-105,95),(74,4,20)]:
        d = np.hypot(east[None,:]-a,north[:,None]-b)
        y,x = np.unravel_index(np.argmin(np.where(d<r,h,np.inf)),h.shape)
        print('Deepest sample E,N,Z',east[x],north[y],h[y,x])


if __name__ == '__main__':
    extract(*sys.argv[1:])
