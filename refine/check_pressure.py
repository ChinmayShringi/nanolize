"""Projected radiance widths in S69-39957 and Cycles LE.S2. Not telemetry.
This comparison intentionally leaves both perspectives in the measurements.
Usage: python3 refine/check_pressure.py S69-39957HR.jpg LE.S2/ out.json
"""
import sys
from pathlib import Path
import hashlib,json
import numpy as np
import cv2

# Metric labels denote equivalent distances in the same image plane.
Z=[-20,0,10,25,42,50,65,83,94]
LEN=110.64
# Local linearization of the second telephoto camera, evaluated at the
# main flash. These are the actual projection of stations 0 and 110.64
# above the exit in the unseparated vehicle reference, not a recrop.
FRAMES={36:[.522936,.504605,.679113,.479941],44:[.524740,.505195,.679810,.482760],
        75:[.559985,.467614,.710635,.453384]}


def sample(path,axis=None):
    im=cv2.imread(str(path),cv2.IMREAD_GRAYSCALE)
    H,W=im.shape
    if axis is None:
        assert (H,W)==(1610,2361)
        axis=[1272.,828.,1745.,774.]
        sky=0.
    else:
        axis=np.array(axis)*[W,H,W,H]
        sky=np.percentile(im[:,:int(W*.22)],50.)
    base,tip=np.asarray(axis).reshape(2,2)
    d=(tip-base)/LEN
    sigma=max(.65,.68*np.linalg.norm(d))
    im=cv2.GaussianBlur(im,(0,0),sigma)
    perp=np.array([-d[1],d[0]])
    r=np.arange(-96,97,dtype='f')
    widths={}
    for z in Z:
        uv=base+z*d+r[:,None]*perp
        f=cv2.remap(im,uv[:,0].astype('f'),uv[:,1].astype('f'),cv2.INTER_LINEAR).flatten()
        w=[]
        for n in (50,62,85):
            ix=r[f>sky+(255.-sky)*n/255.]
            w.append(None if not len(ix) else [int(ix.min()),int(ix.max())])
        widths[z]=dict(outer=w,half_span=None if w[1] is None else .5*(w[1][1]-w[1][0]))
    return dict(axis=list(map(float,axis)),sky=float(sky),widths=widths)


def inspect(source,folder):
    actual=sample(source)
    print('source', [w['half_span'] for w in actual['widths'].values()])
    frames={}
    for file in sorted(folder.glob('*.png')):
        f=int(file.stem)
        if not 37<=f<=59:continue
        axis=np.array([np.interp(f,list(FRAMES),v) for v in zip(*FRAMES.values())])
        result=sample(file,axis)
        print(f,[w['half_span'] for w in result['widths'].values()])
        frames[f]=result
    return dict(source='https://apollojournals.org/alsj/a11/ap11-S69-39957HR.jpg',
                sha256=hashlib.sha256(source.read_bytes()).hexdigest(),axis_length=LEN,
                note='Apparent radii expressed in 110.64ths of projected stack length. Unknown original focal geometry, exposure, exact epoch. Composite brightness includes the vehicle. Thresholds 50/62/85 on 0-255 sky-relative levels.',
                observed=actual,rendered=frames)

if __name__=='__main__':
    result=inspect(*map(Path,sys.argv[1:3]))
    Path(sys.argv[3]).write_text(json.dumps(result,indent=2)+'\n')
