"""Flight and cockpit changes, applied to a private copy of a packed shot."""
from math import sin, cos, radians as rad, atan2, pi
import bpy
import numpy as np
from mathutils import Quaternion as Q, Vector as V, Matrix

from retime import curves, sample_action, timeline, set_curve, scalar

X,Y,Z=V((1,0,0)),V((0,1,0)),V((0,0,1))


def write_vectors(obj,path,values):
    for fc in curves(obj):
        if fc.data_path==path:
            set_curve(fc,[(t,v[fc.array_index]) for t,v in values])


def read_vectors(obj,path):
    tracks=sorted([fc for fc in curves(obj) if fc.data_path==path],key=lambda fc:fc.array_index)
    assert len(tracks) in (3,4)
    return lambda t:tuple(fc.evaluate(t) for fc in tracks)


def powered_yaw(key,scene):
    """Use the actual baked ENU rotation as the lookup, not base.roll()
    alone. G.S3 has additional non-linear time warping in shot_s3.
    """
    rig=scene.objects['BASE_ENU']
    raw=read_vectors(rig,'rotation_quaternion')
    def angle(t):
        north=Q(raw(t)).normalized()@Y
        return np.degrees(atan2(north.y,north.x))%360.
    offset=71 if key=='G.S2' else 141
    domain=np.arange(124-offset,183-offset+.001,.0625)
    degrees=np.degrees(np.unwrap(np.radians([angle(t) for t in domain])))
    degrees-=360*round(degrees[0]/360.)
    assert np.all(np.diff(degrees)>=-.01) and degrees[-1]>179.98, (degrees[0],degrees[-1])
    def find(yaw):
        return float(np.interp(yaw,degrees,domain))
    def ramp(t):
        # 0.42 seconds of angular acceleration to a steady 4 deg/sec.
        t=max(t,0.)
        return (t*t/20 if t<=10 else t-5)/6.
    if key=='G.S2':
        # Keep the Maskelyne reference at local 40. Ground translation
        # continues at 1150 m/s as the first few degrees of yaw start.
        spans=[(1,70,lambda f:40.+(f-40)*.052 if f<53 else 40.676+(f-53)*.06)]
    else:
        spans=[(1,36,lambda f:find(73.+(f-1)/6.)),
               (37,94,lambda f:find(180.-ramp(88.-f)))]
        cam=timeline([(1,36,lambda t:1+(t-1)*21/35),
                      (37,94,lambda t:27.+(t-37)*43/57)])
        sample_action(scene.camera,cam)
        sample_action(scene.camera.data,cam)
        scalar(scene.camera.data,'lens',[(.5,51.),(36.46,51.),(36.54,64.),(95,64.)])
        scene.frame_end=94
    samples=timeline(spans)
    poses=[]
    for f,t in samples:
        q=Q(raw(t)).normalized()
        desired=ramp(f-53) if key=='G.S2' else (73.+(f-1)/6. if f<36.5 else 180.-ramp(88.-f))
        diff=(desired-angle(t)+180.)%360.-180.
        q=Q(Z,rad(diff))@q
        if poses and q.dot(poses[-1][1])<0:q.negate()
        poses.append((f,q))
    write_vectors(rig,'rotation_quaternion',poses)
    # Daylight, atmospheric scattering, lunar BRDF, altitude and bearing
    # follow the same attitude. Surface translation stays at flight speed.
    moon=scene.objects['MARE_Sea.Moon']
    for o in rig.children:
        sample_action(o,samples,lambda fc:o!=moon or fc.data_path!='rotation_euler')
    for m in bpy.data.materials:
        if m.name.startswith(('MARE_', 'HOME_', 'LOOK_Pane_')) and m.node_tree:
            sample_action(m.node_tree,samples)
    if key=='G.S3':
        # Correct surface phase across the time omitted in the cut. By
        # the second excerpt the Moon has passed the window frame.
        for fc in curves(moon):
            if fc.data_path=='rotation_euler' and fc.array_index==1:
                origin=fc.evaluate(21)
                set_curve(fc,[(f,origin+(f-21+(24*23.2 if f>36.5 else 0))*765/24/1737400.)
                              for f,_ in samples])
    for a,b,_ in spans:
        yaw=np.degrees(np.unwrap(np.radians([angle(t) for t in range(a,b+1)])))
        peak=float(max(abs(np.diff(yaw)))*24.)
        assert peak<4.01,peak
        print('YAW',key,a,b,round(yaw[0],3),round(yaw[-1],3),'peak deg/s',peak,flush=True)


def fix_n63_r1(scene):
    """Luminary 099 V06 N63 R1 displays |V| in tenths of ft/s (XXXX.X).
    The base G.S2 scene loaded whole ft/s (+05503 instead of +55030).
    Shift digits 1..4 <- 2..5 and set digit 5 to '0' during N63 (f <= 75).
    """
    if 'DSKY_LM.R1.1a' not in scene.objects:return
    # Snapshot original hide_render/hide_viewport values for f <= 75.
    snap={}
    for d in range(1,6):
        for s in 'abcdefg':
            ob=scene.objects[f'DSKY_LM.R1.{d}{s}']
            snap[(d,s)]={}
            for fc in curves(ob):
                if fc.data_path in ('hide_render','hide_viewport'):
                    snap[(d,s)][fc.data_path]={round(k.co.x,3):k.co.y for k in fc.keyframe_points if k.co.x<=75.}
    for d in range(1,6):
        for s in 'abcdefg':
            ob=scene.objects[f'DSKY_LM.R1.{d}{s}']
            for fc in curves(ob):
                if fc.data_path not in ('hide_render','hide_viewport'):continue
                for k in fc.keyframe_points:
                    if k.co.x<=75.:
                        if d<5:
                            k.co.y=snap[(d+1,s)][fc.data_path][round(k.co.x,3)]
                        else:
                            k.co.y=1.0 if s=='g' else 0.0
                fc.update()
    print('N63_R1 rescaled G.S2 R1 to XXXX.X tenths ft/s',flush=True)


def light_mission_timer(scene):
    """Apollo 11 Mission Report §5.5 & §9.12.1: the LM Mission Timer ran
    normally throughout powered descent and only froze after landing.
    Light the 7-digit GET readout locked to PDI (102:33:05) + EVENT TIMER,
    and replace the smoked glass with clear sight glass matching EVENT TIMER.
    """
    mt=scene.objects.get('DIALS_LM.MISSION TIMER')
    et=scene.objects.get('DIALS_LM.EVENT TIMER')
    mat=bpy.data.materials.get('DIALS_EMIT_LM.Counter segments')
    clear=bpy.data.materials.get('DIALS_LM.Sight glass')
    if not (mt and et and mat):return
    if clear:
        for ch in mt.children:
            if 'cover glass' in ch.name.lower() and ch.data.materials:
                ch.data.materials[0]=clear
    SEGS={'abcdef':'0','bc':'1','abdeg':'2','abcdg':'3','bcfg':'4',
          'acdfg':'5','acdefg':'6','abc':'7','abcdefg':'8','abcdfg':'9'}
    INV={v:k for k,v in SEGS.items()}
    # Decode EVENT TIMER (MMSS) at each frame 1..71 from its live segment fcurves.
    et_map={}
    for ch in et.children:
        if ch.name.startswith('DIALS_LM.EVENT TIMER '):
            tail=ch.name.split(' ')[-1]
            if len(tail)==2 and tail[0].isdigit() and tail[1] in 'abcdefg':
                fc=next((c for c in curves(ch) if c.data_path=='hide_render'),None)
                et_map[(int(tail[0]),tail[1])]=(fc,ch.hide_render)
    def et_digit(j,f):
        on=''
        for s in 'abcdefg':
            fc,val=et_map.get((j,s),(None,True))
            hid=fc.evaluate(f)>0.5 if fc else val
            if not hid:on+=s
        return SEGS.get(on,'0')
    pdi=102*3600+33*60+5
    reads={}
    for f in range(1,72):
        mm=int(et_digit(0,f)+et_digit(1,f))
        ss=int(et_digit(2,f)+et_digit(3,f))
        t=pdi+mm*60+ss
        reads[f]=f'{t//3600:03d}{(t%3600)//60:02d}{t%60:02d}'
    # Exact 7-segment geometry from scenes/G/region_dials.py:1035-1064.
    pos={'a':(0,.439,.529,0),'d':(0,-.439,.529,0),'g':(0,0,.529,0),
         'b':(.275,.22,.41,pi/2),'c':(.275,-.22,.41,pi/2),
         'e':(-.275,-.22,.41,pi/2),'f':(-.275,.22,.41,pi/2)}
    offsets=(-3.2,-2.2,-1.2,0,1,2.2,3.2)
    h=12.5
    for j,t in enumerate(offsets):
        cx=t*h*.931
        for letter in 'abcdefg':
            states=[]
            for f in range(1,72):
                on=letter in INV[reads[f][j]]
                if not states or states[-1][1]!=on:states.append((f,on))
            if not any(st[1] for st in states):continue
            x0,z0,l,a=pos[letter]
            u,v=l/2,.059
            pts=[]
            for a1,b1 in ((-u,0),(-u+v,-v),(u-v,-v),(u,0),(u-v,v),(-u+v,v)):
                uu=x0+a1*cos(a)-b1*sin(a)
                vv=z0+b1*cos(a)+a1*sin(a)
                pts.append(((cx+(uu+.145*vv)*h)*.001,-.00652,(vv*h)*.001))
            me=bpy.data.meshes.new(f'MT_{j}{letter}')
            me.from_pydata(pts,[],[(0,1,2,3,4,5)])
            me.materials.append(mat)
            me.update()
            ob=bpy.data.objects.new(f'DIALS_LM.MT {j}{letter}',me)
            scene.collection.objects.link(ob)
            ob.parent=mt
            ob.visible_shadow=False
            if len(states)>1:
                for f,on in states:
                    ob.hide_render=ob.hide_viewport=not on
                    ob.keyframe_insert('hide_render',frame=f)
                    ob.keyframe_insert('hide_viewport',frame=f)
                for fc in curves(ob):
                    for k in fc.keyframe_points:k.interpolation='CONSTANT'
                    fc.update()
    print('MISSION_TIMER lit:',reads[1],'->',reads[68],flush=True)


def fix_yaw_card(scene):
    """Apollo 11 PDI face-up manoeuvre was a 174 deg YAW RIGHT (around LM X),
    not ROLL RIGHT. Replace 'ROLL' with 'YAW' on Cue paper.003 in-place.
    """
    card=scene.objects.get('DIALS_LM.Cue paper.003')
    if not card:return
    tidx=next((i for i,m in enumerate(card.data.materials) if 'Typewriter' in m.name),None)
    if tidx is None:return
    vs=card.data.vertices
    moved=set()
    for p in card.data.polygons:
        if p.material_index!=tidx:continue
        cx=sum(vs[i].co.x for i in p.vertices)/len(p.vertices)
        cz=sum(vs[i].co.z for i in p.vertices)/len(p.vertices)
        if -.0312<cx<-.0195 and .0046<cz<.0089:
            for i in p.vertices:moved.add(i)
    for i in moved:
        vs[i].co.y+=.0008
        if card.data.shape_keys:
            for kb in card.data.shape_keys.key_blocks:
                kb.data[i].co.y+=.0008
    card.data.update()
    # Stamp crisp 'YAW' matching the exact 2.65 mm cap height & paper plane.
    glyphs={
        'Y':[[(0,1),(.5,.48),(1,1)],[(.5,.48),(.5,0)]],
        'A':[[(0,0),(.5,1),(1,0)],[(.18,.34),(.82,.34)]],
        'W':[[(0,1),(.22,0),(.5,.62),(.78,0),(1,1)]],
    }
    verts,faces=[],[]
    def seg(x0,z0,x1,z1,w=.16):
        dx,dz=x1-x0,z1-z0
        ln=(dx*dx+dz*dz)**.5
        if ln<1e-6:return
        nx,nz=-dz/ln*w*.5,dx/ln*w*.5
        k=len(verts)
        for px,pz in ((x0+nx,z0+nz),(x1+nx,z1+nz),(x1-nx,z1-nz),(x0-nx,z0-nz)):
            py=-.885+.0030*(px+30.58)
            verts.append((px*.001,py*.001,pz*.001))
        faces.append((k,k+1,k+2,k+3))
    z0,H=5.42,2.60
    for ch,x0,W in (('Y',-30.45,2.05),('A',-27.75,2.10),('W',-24.95,2.75)):
        for st in glyphs[ch]:
            for (a0,b0),(a1,b1) in zip(st,st[1:]):
                seg(x0+a0*W,z0+b0*H,x0+a1*W,z0+b1*H)
    me=bpy.data.meshes.new('DIALS_LM.YawPatch')
    me.from_pydata(verts,[],faces)
    me.materials.append(card.data.materials[tidx])
    me.update()
    ob=bpy.data.objects.new('DIALS_LM.YawPatch',me)
    scene.collection.objects.link(ob)
    ob.parent=card
    ob.visible_shadow=False
    print('YAW_CARD patched ROLL->YAW verts_moved',len(moved),flush=True)


def fix_comp_acty(scene,key='G.S2'):
    """Match authentic Block II DSKY COMP ACTY polarity (opaque dark text
    over glowing green EL square), matching I.S1 and I.S2.
    """
    panel=scene.objects.get('DSKY_LM.Guidance')
    acty=scene.objects.get('DSKY_Face.Activity')
    ff=scene.objects.get('DSKY_LM.Filter frame')
    ink=bpy.data.materials.get('DSKY_LM.Type')
    if not (panel and acty and ff and ink) or 'DSKY_LM.CompActyBox' in scene.objects:return
    wafer=ff.copy()
    wafer.name='DSKY_LM.CompActyBox'
    wafer.data=ff.data.copy()
    scene.collection.objects.link(wafer)
    wafer.parent=panel
    wafer.location=(.0229,-.0071,.0775)
    wafer.scale=(1.,ff.scale.y,18.0/6.92)
    wafer.visible_shadow=False
    if acty.data.materials:
        wafer.data.materials[0]=acty.data.materials[0]
    acty.data.materials.clear()
    acty.data.materials.append(ink)
    print(f'{key} COMP_ACTY inverted to dark-on-green',flush=True)


def apply(key,scene):

    if key in ('G.S2','G.S3'):
        powered_yaw(key,scene)
        if key=='G.S2':
            fix_n63_r1(scene)
            fix_comp_acty(scene,key)
            light_mission_timer(scene)
            fix_yaw_card(scene)
    elif key in ('G.S4','G.S5'):
        fix_comp_acty(scene,key)
    elif key=='E.Brake':
        import loi
        loi.apply(scene)
    elif key=='H.Card':
        import card
        card.apply(scene)
    elif key.startswith('I.'):
        import alarms
        alarms.apply(key,scene)
    else:raise ValueError(key)
