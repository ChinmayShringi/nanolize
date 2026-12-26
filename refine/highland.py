"""Extra mesh resolution on the visible flight corridor, tied to the
LROC grid. The source of the observed and inferred features is described
in sunrise.py, blocks.py and relief.py.
"""
from pathlib import Path
import bpy
import numpy as np

DATA=Path(__file__).parent/'data'


def axis(a,x):
    # Preserve all samples already in the dense touchdown patch.
    mid=(a[1:]+a[:-1])*.5
    width=np.diff(a)
    near=((mid>-45.)&(mid<162.)) if x else np.abs(mid)<85.
    broad=((mid>-125.)&(mid<745.)) if x else ((mid>-241.)&(mid<173.))
    count=np.where(near,np.ceil(width/.49),
                   np.where(broad,np.ceil(width/.95),1)).astype('i')
    keep=[a]
    for k in range(1,int(count.max())):
        ok=count>k
        keep.append(a[:-1][ok]+width[ok]*k/count[ok])
    b=np.sort(np.concatenate(keep)).astype('f')
    assert np.min(np.diff(b))>0.
    return b


def retessellate(ground):
    from lunar import xyz
    mesh=ground.data
    co=xyz(mesh)
    w=np.flatnonzero(co[:,1]!=co[0,1])[0]
    m=co.reshape(-1,w,3)
    x,y=m[0,:,0],m[:,0,1]
    u,v=axis(x,True),axis(y,False)
    assert len(mesh.materials)==1 and len(mesh.loops)==(len(x)-1)*(len(y)-1)*4
    assert not mesh.shape_keys and not ground.modifiers
    attr='MARE_G.Fresh fines'
    a=np.empty(len(co),'f')
    mesh.attributes[attr].data.foreach_get('value',a)
    def interp(b):
        # Two one-dimensional passes keep RAM bounded during a scene open.
        rows=np.asarray([np.interp(u,x,row) for row in b],dtype='f')
        return np.asarray([np.interp(v,y,col) for col in rows.T],dtype='f').T
    z=interp(m[:,:,2])
    age=interp(a.reshape(len(y),w))
    new=np.empty((len(v),len(u),3),'f')
    new[:,:,0]=u
    new[:,:,1]=v[:,None]
    new[:,:,2]=z
    k=len(u)
    count=len(u)*len(v)
    idx=np.arange(count,dtype='i').reshape(-1,k)[:-1,:-1].reshape(-1,1)
    corners=(idx+np.array([0,1,k+1,k],dtype='i')).ravel()
    mesh.clear_geometry()
    mesh.vertices.add(count)
    mesh.vertices.foreach_set('co',new.ravel())
    mesh.loops.add(len(corners))
    mesh.loops.foreach_set('vertex_index',corners)
    mesh.polygons.add(len(idx))
    mesh.polygons.foreach_set('loop_start',np.arange(0,len(corners),4,dtype='i'))
    mesh.polygons.foreach_set('use_smooth',np.ones(len(idx),dtype=bool))
    mesh.update(calc_edges=True)
    channel=mesh.attributes.get(attr) or mesh.attributes.new(attr,'FLOAT','POINT')
    channel.data.foreach_set('value',age.ravel())
    print('MARE GRID',w,len(y),'to',len(u),len(v),len(idx),'faces',flush=True)
    return new.reshape(-1,3)


def extra(x,y):
    from lunar import sample
    with np.load(DATA/'relief.npz') as d:
        return sample(x,y,d['e'],d['n'],d['mm'].astype('f')*.001)


def labels(mesh):
    """Connected components of the original individual rock meshes."""
    edge=np.empty((len(mesh.edges),2),'i')
    mesh.edges.foreach_get('vertices',edge.ravel())
    i,j=edge.T
    parents=np.arange(len(mesh.vertices),dtype='i')
    for _ in range(36):
        a,b=parents[i],parents[j]
        m=a!=b
        if not m.any():break
        i,j=i[m],j[m]
        a,b=a[m],b[m]
        np.minimum.at(parents,np.maximum(a,b),np.minimum(a,b))
        parents=parents[parents]
    else:raise AssertionError(mesh.name)
    return np.unique(parents,return_inverse=True)[1].ravel()


def bed(mesh,co,x,y,z):
    """Embed or reduce large procedural islands where mapped features
    take over. Small unresolvable spalls remain around both crater lips.
    """
    from lunar import sample,smooth
    i=labels(mesh)
    count=i.max()+1
    lo=np.full((count,3),np.inf,dtype='f')
    hi=-lo
    p=co.copy()
    p[:,2]-=sample(p[:,0],p[:,1],x,y,z)
    np.minimum.at(lo,i,p)
    np.maximum.at(hi,i,p)
    mid=(lo+hi)*.5
    e,n=mid[:,:2].T.copy()
    little=np.hypot(e-74.,n-4.)
    west=np.hypot(e-540.,n+105.)
    height=hi[:,2]
    width=np.maximum(*(hi-lo)[:,:2].T)
    # AS11-40-5954/56 show a clustered bed below the illuminated face.
    # Retain the angular rubble and keep larger clasts in the trough.
    cap=.092+.45*np.exp(-((e-76.)/4.7)**2-((n-3.)/5.1)**2)
    cap=np.where(little<25.,cap,.30)
    cap=np.where((west>92.)&(west<254.),.49,cap)
    factor=np.minimum(1.,cap/np.maximum(.03,height))
    factor=np.minimum(factor,2.22*cap/np.maximum(.12,width))
    factor=1.-(1.-factor)*smooth(3.2,6.2,np.hypot(e,n))
    # Subsurface dressing is intentional in the baked kit. Never lift
    # those clasts into view. Preserve the contact patch verbatim.
    change=(factor<.996)&(height>.004)
    active=change[i]
    j=i[active]
    if len(j):
        u=mid[j,:2]
        co[active,:2]=u+(co[active,:2]-u)*factor[j,None]
        xx,yy=co[active,:2].T
        co[active,2]=sample(xx,yy,x,y,z)+p[active,2]*factor[j]
    if count>10000:
        print('CLASTS',count,'adjusted',int(change.sum()),'Little West',
              int(np.sum((little<17.)&(height>.6))),'->',
              int(np.sum((little<17.)&(height*factor>.6))),flush=True)


def blocks(ground,x,y,z):
    from lunar import sample
    with np.load(DATA/'blocks.npz') as data:
        origin,point,face,crown=[data[k] for k in ('origin','point','face','crown')]
    u,v=origin.T
    point[:,:2]+=origin
    # Keep each rock rigid. Seat to a weighted centre, including its
    # downhill flank. Faces keep their own normals and the old regolith.
    zz=sample(u,v,x,y,z)
    point[:,2]+=zz
    obj=bpy.data.meshes.new('Mirrored shadow candidates')
    obj.from_pydata(point.tolist(),[],face.tolist())
    obj.update()
    obj.materials.append(bpy.data.materials['MARE_G.Breccia'])
    obj.attributes.new('MARE_G.Exposed crown','FLOAT','POINT').data.foreach_set('value',crown)
    item=bpy.data.objects.new('Mapped boulders',obj)
    bpy.context.scene.collection.objects.link(item)
    item.parent=ground
    print('CANDIDATES',len(point)//23,'blocks',len(face),'triangles',flush=True)
