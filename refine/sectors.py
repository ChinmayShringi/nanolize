"""Regular coarsening with shared vertices and conforming edges.

The sector extractor and Blender both run this topology builder. A cell
bordering a finer tile has a vertex inserted in the long edge, and a fan
of measured samples replaces the coarse quad. Never leave T-junctions.
"""
import numpy as np

W=65536
MID=32*256
TILE=32
PPD=256


def grid(tiles,faces=False):
    quad=[]
    tri=[]
    for s in (1,2,4,8,16):
        # [west, south, stride, mask of sides with a finer neighbour]
        rows=tiles[tiles[:,2]==s].astype('i',copy=False)
        if len(rows)==0:continue
        keys=rows[:,0]+(rows[:,1]+MID)*W
        offsets=np.arange(0,TILE,s,dtype='i')
        cell=keys[:,None,None]+(W*offsets[None,:,None]+offsets[None,None,:])
        cut=np.zeros(cell.shape,'u1')
        masks=rows[:,3]
        cut[:,0,:]|=(masks[:,None]&1).astype('u1')
        cut[:,:,-1]|=(masks[:,None]&2).astype('u1')
        cut[:,-1,:]|=(masks[:,None]&4).astype('u1')
        cut[:,:,0]|=(masks[:,None]&8).astype('u1')
        corners=np.array([0,s,s+W*s,W*s],dtype='i')
        quad.append(cell[cut==0,None]+corners[None,:])
        sel=cut!=0
        if sel.any():
            assert s>=2
            c=cell[sel]
            edge=cut[sel]
            middle=c+(s//2)*(W+1)
            for j,start in enumerate(corners):
                end=corners[(j+1)%4]
                split=(edge&(1<<j))!=0
                mid=c+(start+end)//2
                tri.append(np.stack([middle,c+start,np.where(split,mid,c+end)],axis=1))
                if split.any():
                    tri.append(np.stack([middle[split],mid[split],c[split]+end],axis=1))
    quad=np.concatenate(quad,axis=0)
    tri=np.concatenate(tri,axis=0) if tri else np.empty((0,3),'i')
    corners=np.concatenate((quad.ravel(),tri.ravel()))
    keys=np.unique(corners)
    if not faces:return keys
    area=quad.shape[0]*4
    loops=np.concatenate((np.arange(0,area,4,dtype='i'),
                          np.arange(area,len(corners),3,dtype='i')))
    return keys,np.searchsorted(keys,corners).astype('i'),loops


def locations(keys):
    return ((keys%W+.5)/PPD,(keys//W-MID+.5)/PPD)
