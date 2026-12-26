"""Bake close-range suspended spray and fine fragments alongside the locked fields.

Inside Blender: -- case_dir pickup/build/LC.S1/graded.blend out/refine/veil
Keep the pre-existing 29 deck heads, water curtains, five core domains,
cold-wall chips and their liquid/solid collisions. The additional condensed
fraction travels in the air just outside the jets. See return_flow.cpp.
"""
import sys,json,hashlib,math
from pathlib import Path
import numpy as np
import bpy,openvdb
DIR=Path(__file__).resolve().parent
sys.path[:0]=[str(DIR),str(DIR.parent/'kit')]
import gas

LABEL='ML · wet entrainment'
FLAKES='ML · reflected light'


def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def vdb(folder,n):
    vdb=folder/'volumes'
    vdb.mkdir(exist_ok=True)
    dx=18.75/n
    mass=[]
    files=[]
    for i in range(1,62):
        a=np.fromfile(folder/f'{i:04}.raw','f').reshape(round(.8*n),n,n)
        assert np.all(np.isfinite(a)) and a.min()>-.000001 and a.max()<4.
        a[a<.006]=0.
        mass.append(float(a.sum()*dx**3))
        g=openvdb.FloatGrid()
        g.copyFromArray(a.transpose(2,1,0).copy(),tolerance=0.)
        g.transform=openvdb.createLinearTransform(voxelSize=dx)
        g.gridClass=openvdb.GridClass.FOG_VOLUME
        g.name='density'
        g.saveFloatAsHalf=True
        g.prune()
        f=vdb/f'f_{i:04}.vdb'
        openvdb.write(str(f),grids=[g])
        files.append(f)
    s=hashlib.sha256(''.join(map(sha,files)).encode()).hexdigest()
    print('REFLUX',n,dx,min(mass),max(mass),sum(p.stat().st_size for p in files)/1.e6,flush=True)
    return files,dx,mass,s


def emit(sc,col,files,dx,digest):
    mat=bpy.data.materials.new(LABEL)
    mat.use_nodes=True
    mat.node_tree.nodes.clear()
    for i,f in enumerate(files,1):
        tag=f'Veil_{i:04d}'
        data=bpy.data.volumes.new(tag)
        data.filepath=str(f)
        data['gas_key']=digest[:20]
        data['gas_file']=f.name
        data.materials.append(mat)
        ob=bpy.data.objects.new(tag,data)
        col.objects.link(ob)
        ob.location=(-9.375+dx/2,-9.375+dx/2,1.25+dx/2)
        for prop in ('hide_render','hide_viewport'):
            for k in (-1,0,1):
                setattr(ob,prop,k!=0)
                ob.keyframe_insert(prop,frame=i+k)
        gas._constant(ob)
    sc.frame_set(14)


def shards(folder,col):
    # Inlet is a distribution of secondary fragments well above field of
    # view. Leave the named, large falling sheets from the original rig.
    # The small pieces inherit the solved air velocity via quadratic drag.
    a=np.loadtxt(folder/'fragments.csv',delimiter=',',skiprows=1)
    ids,which=np.unique(a[:,1].astype(int),return_inverse=True)
    count=len(ids)
    first=int(a[:,0].min())
    end=int(a[:,0].max())
    m=end-first+1
    coords=np.zeros((m,count,3),'f')
    live=np.zeros((m,count))
    index=a[:,0].astype(int)-first
    coords[index,which]=a[:,2:5]
    live[index,which]=a[:,8]
    # End each rigid track by collapsing it at the first intercepted
    # surface. No sweep from the origin at the beginning or end.
    for j in range(count):
        t=np.where(live[:,j]>0)[0]
        assert len(t)==1+t[-1]-t[0]
        coords[:t[0],j]=coords[t[0],j]
        coords[t[-1]+1:,j]=coords[t[-1],j]
        if t[0]>0:live[t[0],j]*=.2
        if t[-1]<m-1:live[t[-1],j]*=.34
    # The lower-speed half of the histogram is more strongly weighted
    # by time in shot. The image measurements likewise use each exposure.
    delta=a[:,:8]
    sel=(delta[:,4]<10.)&(delta[:,4]>3.)&(delta[:,2]<-1.)&(delta[:,3]>1.)
    rates=np.percentile(delta[sel,7],[10,50,90])
    rng=np.random.default_rng(19690716)
    radial=7
    rings=2*radial
    theta=np.arange(radial)*math.tau/radial
    angle=theta+rng.uniform(-.183,.183,(count,radial))
    rad=rng.uniform(.657,1.11,(count,radial))
    x=rad*np.cos(angle)*.652
    y=rad*np.sin(angle)*rng.uniform(.288,.534,(count,1))
    z=rng.normal(0.,.024,x.shape)
    dz=rng.uniform(.045,.139,(count,1))
    mesh=np.concatenate([np.stack([x,y,z+r*dz],axis=2) for r in (-.5,.5)],axis=1)
    normal=rng.normal(size=(count,3))
    normal/=np.linalg.norm(normal,axis=1,keepdims=True)
    e1=np.cross(normal,rng.normal(size=(count,3)))
    e1/=np.linalg.norm(e1,axis=1,keepdims=True)
    e2=np.cross(normal,e1)
    # Individual axes and initial angles. The angular speeds stay below
    # a quarter turn per 48 Hz frame to resolve them in the shutter.
    spin=rng.uniform(-27.,27.,count)[:,None,None]
    ax=rng.normal(size=(count,1,3))
    ax/=np.linalg.norm(ax,axis=2,keepdims=True)
    row=mesh@np.stack([e1,e2,normal],axis=1)
    parallel=ax*np.sum(row*ax,axis=2,keepdims=True)
    xpart=row-parallel
    ypart=np.cross(ax,row)
    def exposure(i):
        ang=spin*i/96.
        rot=parallel+xpart*np.cos(ang)+ypart*np.sin(ang)
        q=coords[i,:,None,:]+rot*live[i,:,None,None]
        return q.reshape(-1,3).astype('f')
    faces=[]
    for j in range(count):
        p=j*rings
        faces.extend((tuple(reversed(range(p,p+radial))),tuple(range(p+radial,p+rings))))
        for k in range(radial):
            r=p+(k+1)%radial
            faces.append((p+k,r,r+radial,p+k+radial))
    me=bpy.data.meshes.new(FLAKES)
    me.from_pydata(exposure(0).tolist(),[],faces)
    me.update()
    mat=bpy.data.materials.new(FLAKES)
    mat.use_nodes=True
    me.materials.append(mat)
    ob=bpy.data.objects.new(FLAKES,me)
    col.objects.link(ob)
    ob.shape_key_add(name='First',from_mix=False)
    keys=me.shape_keys
    keys.use_relative=False
    for i in range(1,m):
        k=ob.shape_key_add(name='Fragment%03d'%i,from_mix=False)
        k.data.foreach_set('co',exposure(i).ravel())
        k.interpolation='KEY_LINEAR'
    keys.key_blocks[0].interpolation='KEY_LINEAR'
    for f,i in ((first,0),(end,-1)):
        keys.eval_time=keys.key_blocks[i].frame
        keys.keyframe_insert('eval_time',frame=1+f/2)
    for fc in keys.animation_data.action.fcurves:
        for pt in fc.keyframe_points:pt.interpolation='LINEAR'
    print('FRAGMENTS',count,len(faces),rates,flush=True)
    return dict(paths=count,vertical_speed_percentiles=rates.tolist(),first=first,last=end)


def bake(folder,source,output):
    params=json.loads((folder/'case.json').read_text())
    files,dx,mass,s=vdb(folder,params['grid'])
    bpy.ops.wm.open_mainfile(filepath=str(source),use_scripts=False)
    sc=bpy.context.scene
    col=bpy.data.collections.new(LABEL)
    sc.collection.children.link(col)
    emit(sc,col,files,dx,s)
    info=shards(folder,col)
    from vapor import socket_mist
    socket_mist(sc)
    # Store both new and old VDBs, with no external file dependency.
    sc.frame_set(1)
    bpy.context.preferences.filepaths.save_version=0
    bpy.ops.file.pack_all()
    bad=[v.name for v in bpy.data.volumes if v.users and not v.packed_file]
    assert not bad,bad[:5]
    dest=output/'build/LC.S1'
    dest.mkdir(exist_ok=True,parents=True)
    p=dest/'graded.blend'
    assert 'FINISHED' in bpy.ops.wm.save_as_mainfile(filepath=str(p),compress=True)
    data=dict(key='LC.S1',sha256=sha(p),name=p.name,base_sha256=sha(source),parameters=params,
              vdb_count=len(files),vdb_digest=s,dx=dx,integrated_scalar=mass,fragments=info)
    (dest/'scene.json').write_text(json.dumps(data,indent=2)+'\n')
    print('BAKED',p,data['sha256'],flush=True)


if __name__=='__main__':
    bake(*(Path(p).resolve() for p in sys.argv[sys.argv.index('--')+1:]))
