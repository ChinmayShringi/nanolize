"""Right-hand window and the near-ground dust pass at physical GET."""
import json
from pathlib import Path
import numpy as np
import bpy
from fields import Field
from retime import curves,set_curve

J1=1015
LAST=1225


def join(fc,values,tol):
    assert np.isfinite(values).all()
    # F-curves hold the edge of the outgoing shutter guard (+0.46).
    # Predict the next sample from the slope to the guard, not a hold.
    f0=J1-1
    at=fc.evaluate(f0)+(fc.evaluate(f0+.46)-fc.evaluate(f0))/.46
    if abs(at-values[0])>tol:
        raise ValueError((fc.data_path,fc.array_index,at,values[0]))
    before=[(p.co.x,p.co.y) for p in fc.keyframe_points if p.co.x<J1-.55]
    set_curve(fc,before+[(J1+i,y) for i,y in enumerate(values)])


def continuation(scene):
    v=np.array(json.loads((Path(__file__).parent/'data'/'near.json').read_text()),dtype=float)
    site=scene.objects['BASE_SITE']
    mount=scene.objects['BASE_ATTITUDE']
    sheet=scene.objects['LIFE_D.Sheet']
    assert site.parent==mount
    # Only the original optical depth survives the editorial handover.
    # Position and rotation already extend to LAST on the solved clock.
    tree=sheet.active_material.node_tree
    density=next(fc for fc in curves(tree) if '.Density' in fc.data_path)
    join(density,v[:,10],.01)
    travel=next(fc for fc in curves(tree) if '.Travel' in fc.data_path)
    s=travel.evaluate(J1+1)-travel.evaluate(J1)
    assert abs(s*24-58.)<.01
    set_curve(travel,[(t,(t-J1)*58./24.) for t in (-2,LAST+4)])
    scene.frame_end=LAST
    scene.frame_set(J1)
    print('SEAM',-site.location,'travel',travel.evaluate(J1),flush=True)


def footprint(scene):
    """Follow the instantaneous DPS line to the actual dressed surface."""
    import attitude
    from lunar import sample,xyz
    sheet=scene.objects['LIFE_D.Sheet']
    material=xyz(scene.objects['MARE_G.Tranquility'].data)
    nx=np.flatnonzero(material[:,1]!=material[0,1])[0]
    co=material.reshape(-1,nx,3)
    def z(x,y):return sample(x,y,co[0,:,0],co[:,0,1],co[:,:,2])
    f=np.arange(-5,LAST+7)
    p,q=attitude.flight(attitude.START+(f-1)/24.)
    axis=attitude.up(q)
    pos,grade=attitude.footprint(p,axis,z)
    # With true LROC relief restored westward to touchdown (rising ~3.4 deg
    # WNW), align the dust ejection plane along the local western lunar grade
    # so radial ejecta streams tangent to the terrain rather than burying into
    # the western rise, while low rays still graze ridges and the Split Stone.
    x,y,z0=pos[:,0],pos[:,1],pos[:,2]
    rise18=sum(z(x-18.,y+dy) for dy in (-4.,0.,4.))/3.
    rise36=sum(z(x-36.,y+dy) for dy in (-6.,0.,6.))/3.
    slope=np.maximum((rise18-z0)/18.,(rise36-z0)/36.)
    k9=np.array([1,8,28,56,70,56,28,8,1])/256.
    grade_loc=np.convolve(np.pad(np.clip(slope*.80,0.,.058),(4,4),mode='edge'),k9,mode='valid')
    grade=np.maximum(grade,grade_loc)
    for fc in curves(sheet):
        if fc.data_path=='location':v=pos[:,fc.array_index]
        elif fc.data_path=='rotation_euler' and fc.array_index==1:v=grade
        else:raise ValueError(fc.data_path)
        set_curve(fc,list(zip(f,v)))
    print('IMPACT J1',pos[f==J1],grade[f==J1],flush=True)


def clearance(scene,g,radius,low):
    """Integrate a finite spread in launch angles where rays hit a rise.

    A zero-width layer can draw a hard line across the frame, particularly
    on the rising ground WNW of the LM. Read the actual post-DTM geometry,
    independent of the emitters. Pixels of the height field are 0.25 m.
    The dust is allowed to disappear into the bed, never follow its relief.
    """
    from lunar import sample,xyz
    co=xyz(scene.objects['MARE_G.Tranquility'].data)
    step=np.flatnonzero(co[:,1]!=co[0,1])[0]
    mesh=co.reshape(-1,step,3)
    n=1024
    p=(np.arange(n,dtype='f')+.5-n/2)*.25
    z=sample(p[None,:],p[:,None],mesh[0,:,0],mesh[:,0,1],mesh[:,:,2])
    pixels=np.empty((n,n,4),dtype='f')
    pixels[:,:,:3]=z[:,:,None]
    pixels[:,:,3]=1.
    tex=g.n['LIFE_D.TexImage']
    tex.image=bpy.data.images.new('Landing area heights',n,n,float_buffer=True)
    tex.image.colorspace_settings.name='Non-Color'
    tex.image.pixels.foreach_set(pixels.ravel())
    tex.image.update()
    uv=g.n['LIFE_D.VectorMath.042'].inputs['Scale']
    assert abs(uv.default_value-1/64)<1.e-6
    uv.default_value=1/256
    h=g.n['LIFE_D.Math.080']
    assert h.operation=='SUBTRACT' and h.inputs[1].links[0].from_node==tex
    width=g.mad(radius,g.mad(low,-.010,.017),.064)
    return g.remap(h.outputs[0],.006,width,0.,1.,'Spread in ejection elevation')


def stream(scene):
    # Sort ejecta by launch elevation. Both material populations have
    # finite sources. The ray through a real sheet integrates across a
    # range of azimuths and sees fewer hard stripes at grazing incidence.
    footprint(scene)
    sheet=scene.objects['LIFE_D.Sheet']
    g=Field(sheet.active_material)
    socket=g.n['LIFE_D.MixShader'].inputs[0]
    direction=g.n['LIFE_D.VectorMath.002'].outputs[0]
    radius=g.n['LIFE_D.VectorMath.001'].outputs['Value']
    distance=g.n['LIFE_D.Math.003'].outputs[0]
    short=g.n['LIFE_D.Attribute'].outputs['Fac']
    az=g.node('SeparateXYZ')
    g.set(az.inputs[0],direction)
    x,y,_=az.outputs
    # Modulate density *along* the ballistic arc. The wave phase is
    # physical displacement, in metres, independent of the edit's fps.
    def w(d,k,a):
        return g.noise(g.vec(g.mad(x,k,a),g.mad(y,k,g.mul(short,13.7)),g.mul(distance,d)))
    spray=g.mad(w(.069,5.0,5.),.75,g.mul(w(.142,12.,13.),.25))
    patch=g.remap(spray,.246,.709,.78,1.22,'Surges')
    # Average fine filaments across the finite apparent width of the
    # emitting patch so the sheet fans out radially without comb stripes.
    for n in g.n:
        if n.type=='VECT_MATH' and n.operation=='SCALE' and not n.inputs['Scale'].is_linked:
            v=n.inputs['Scale'].default_value
            if 90.<v<650.:
                n.inputs['Scale'].default_value=min(v*.12, 26.)
    # Neutralize warm/pink tint in the dust sheet to match grey lunar regolith.
    mix_col=g.n.get('LIFE_D.MixRGB')
    if mix_col and mix_col.type=='MIX_RGB':
        mix_col.inputs['Color1'].default_value=(.128,.124,.118,1.)
        mix_col.inputs['Color2'].default_value=(.196,.190,.182,1.)
    growth=g.envelope('Light through the last stream',[(1,0.),(170,.05),(360,.22),(600,.58),
                                                       (704,.78),(793,.92),(966,.95),(J1,.98),
                                                       (1074,1.12),(1173,1.23),(LAST+2,1.26)])
    gain=g.mul(g.mul(patch,growth),clearance(scene,g,radius,short))
    tau=g.mul(g.src(socket),gain)
    # Extinction along the path. Leaves some sight of the crater even
    # where exposed streams overlap. The LM itself casts the shadow.
    opaque=g.math('SUBTRACT',1.,g.math('EXPONENT',g.mul(-1.29,tau)))
    g.set(socket,opaque)
