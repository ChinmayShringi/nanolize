"""LM-5 flight and stowage geometry in a private copy of the builders.

Original libraries are left byte-for-byte intact. Modify dimensions
before building so foil, brackets, silver film, restraints, braces,
antenna motions and articulated parts are generated in the same pose.
"""
from pathlib import Path
import re,math
import lmrig as r


def section(p,start,end,fn):
    s=p.read_text()
    begin=s.index(start)
    last=s.index(end,begin)
    p.write_text(s[:begin]+fn(s[begin:last])+s[last:])


def porch(s):
    # Slide the full 32 x 45 in. tread inboard. Keep the two handrails
    # and the bolts seated below the front hatch. Move only the tread
    # and its fittings, plus the braces connected to the upper hinge.
    values=['2.48','3.052','1.951','3.05','1.935','3.01','3.034','2.966',
            '3.031','3.02','3.043','3.061']
    for a in values:
        s=re.sub('-'+re.escape(a)+r'(?!\d)',str(round(-float(a)+r.SILL,5)),s)
    return s.replace('-3.06,2.89','-2.780,2.89')


def shared(src,patch):
    file=src/'kit/shared.py'
    (src/'kit/lm5rig.py').write_bytes(Path(__file__).with_name('lmrig.py').read_bytes())
    patch(file,'LM_HINGE = (0,-3.061,2.874)','import lm5rig\nLM_HINGE = lm5rig.H')
    patch(file,'LM_PROBE_STOW=175.0','LM_PROBE_STOW=lm5rig.PROBE')
    patch(file,'''        r=2.56 if folded else LM_PAD_R
        h=.10
        top=Vector(LM_HINGE)
        base=Vector((0,-r,h))''','''        top=Vector(LM_HINGE)
        base=Vector(lm5rig.STOWED if folded else lm5rig.B)
        swing=lm5rig.ANGLE if folded else 0.
        joint=Vector(lm5rig.yoke(swing))
        kinematics=lm5rig.KNEE if folded else lm5rig.K
        F['LM5_hinge']=lm5rig.R
        F['LM5_stow_angle_rad']=swing
        F['LM5_pivot_yz']=list(kinematics[1:])''')
    patch(file,'knee=(sign*(.8 if folded else 1.1195),-2.24 if folded else -2.996,1.19)',
          'knee=(sign*kinematics[0],*kinematics[1:])')
    patch(file,'base.lerp(top,.305)','joint',3)
    patch(file,'(offset,-3.061,2.972)','(offset,top.y,2.972)')
    patch(file,'-3.061,2.874','top.y,top.z',4)
    patch(file,'(0,-3.179,2.874),(.154,.136,.093)','(0,-2.839,2.874),(.154,.110,.093)')
    patch(file,'(0,0,-.673*L)','(0,0,-(1.-lm5rig.PORTION-.017)*L)')
    patch(file,'(0,0,-.69*L)','(0,0,-(1.-lm5rig.PORTION)*L)')
    patch(file,"pad=k.empty(label+' pad joint',base,parent=F)",
          "pad=k.empty(label+' pad joint',base,(swing,0,0),parent=F)")
    section(file,'    # The porch, stowage side strips','    # Aft electronics',porch)


def folded(src,patch):
    shared(src,patch)
    lib=src/'kit/shared.py'
    patch(lib,'SV_LM_Z = 84.68','SV_LM_Z = lm5rig.LM')
    patch(lib,'3.272,t,87.554','3.272,t,87.818')
    patch(lib,'3.264,t,87.656','3.264,t,87.920')
    # Main fittings and the four plungers. The shoulder of the carrier
    # is placed at 2.869 by adapter.collar at scene open.
    b=src/'scenes/D/base.py'
    patch(b,'TRUNNION_R=3.179','TRUNNION_R=2.839')
    patch(b,'87.656-pull','87.920-pull')
    mounts=src/'scenes/D/region_mounts.py'
    # Both sides of the cutter use the receiver's local frame. Its
    # origin subsequently moves by .353 m together with the carriage.
    # Keep the original throat position and route springback along
    # the liner, clear of the rising diagonal on the -X leg.
    patch(mounts,'T = base.TRUNNION_R','T = 3.179')
    patch(mounts,'axis=Vector((cos(.59),0,-sin(.59)))',
                 'axis=Vector((cos(.186),0,sin(.186)))')
    # Use the narrow, side-fed spring cartridges on all four stations.
    # The upper knees are much closer to the liner than in the old stack.
    patch(mounts,'compact=i==LADDER','compact=True',3)
    patch(mounts,'3.218 if i==LADDER else 3.186','3.218')
    patch(mounts,'3.223 if i==LADDER else 3.191','3.223')
    f=src/'scenes/D/region_foil.py' 
    patch(f,'import shared, base','import shared, base, lm5rig')
    patch(f,'LADDER_RELIEF=.031','LADDER_RELIEF=.041')
    patch(f,'PROBE_STOW = 177.95     # inclined inward by 2.05 degrees in its stow lock',
          'PROBE_STOW = lm5rig.PROBE')
    patch(f,'''tip=V((0,-2.225,.014))+V((0,sin(math.radians(PROBE_STOW)),
                                  -cos(math.radians(PROBE_STOW))))*1.599''',
          '''tip=V(lm5rig.CLIP)''')
    patch(f,'(s*.033,tip.y+.022','(s*.037,tip.y+.022')
    patch(f,'V((s*.80,-2.24,1.19))','V((s*lm5rig.KNEE[0],*lm5rig.KNEE[1:]))',2)
    patch(f,'V((.8*s,-2.24,1.19))','V((s*lm5rig.KNEE[0],*lm5rig.KNEE[1:]))')
    patch(f,'location.lerp(HINGE,.305)','location.lerp(HINGE,lm5rig.PORTION)',2)
    patch(f,'y,z=k.pads[i].location.y+0.32,1.19','y,z=lm5rig.KNEE[1:]')
    patch(f,'for j,(x,r) in enumerate(CROSS_PROFILE):','for j,(x,r) in enumerate(CROSS_PROFILE):\n        x*=lm5rig.KNEE[0]/.80')
    patch(f,'a.x=s*.64','a.x=s*.933')
    patch(f,'(0,0,-.69*L)','(0,0,-(1.-lm5rig.PORTION)*L)')
    for a in ('3.143','3.141','3.144'):
        patch(f,'-'+a+',',str(round(-float(a)+3.061-r.R,5))+',',2 if a=='3.141' else 1)
    section(f,'def porch(k):',"m.finish('Porch rivets')",porch)
    print('SLA • rigid mechanism',r.STOWED,r.KNEE,r.PROBE,flush=True)

def deployed(src,patch,regions,replace_shared=True):
    """The as-flown legs use the same hinge as the stowed vehicle.

    Keep each high-detail mesh, including rigged cloth and its camera-
    dependent fasteners. Modify its attachment datums before generation.
    """
    if replace_shared:shared(src,patch)
    if 'F' in regions:
        f=src/'scenes/F'
        patch(f/'base.py','PORCH=(0.,-2.48,3.415)','PORCH=(0.,-2.20,3.415)')
        patch(f/'region_legs.py','YOKE = .305','from lm5rig import PORTION as YOKE')
    if 'G' in regions:
        g=src/'scenes/G/region_skirt.py'
        patch(g,'HINGE = Vector(base.HINGE)','import lm5rig\nHINGE = Vector(base.HINGE)')
        patch(g,'FOOT.lerp(HINGE,.305)','FOOT.lerp(HINGE,lm5rig.PORTION)')
        patch(g,'yoke=Vector((0,0,-.69*L))','yoke=Vector((0,0,(lm5rig.PORTION-1.)*L))')
    if 'J' in regions:
        j=src/'scenes/J'
        patch(j/'base.py','LEG_TOP=(0,-3.061,2.874)','LEG_TOP=LM_HINGE')
        patch(j/'base.py','PORCH=(0,-2.48,3.415)','PORCH=(0,-2.20,3.415)')
        patch(j/'region_gear.py','YOKE_Z = -.69*LENGTH',
              'import lm5rig\nYOKE_Z = (lm5rig.PORTION-1.)*LENGTH')
        section(j/'region_gear.py','def porch(g):','def fitted_cover(g,',porch)
    print('LM-5 deployed',regions,'primary length',r.LENGTH,'yoke fraction',r.PORTION,flush=True)
