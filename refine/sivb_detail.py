"""Render-time Round 3 documentary overhaul for Saturn V S-IVB-506 & Rocketdyne J-2.

Injects high-resolution procedural hardware and PBR shaders onto packed Act D
scenes without duplicate .blend bakes:
  - Authentic Rocketdyne J-2 exterior: tapered 360 deg turbine exhaust scroll
    manifold, toroidal fuel inlet manifold, axial LH2 & centrifugal LOX
    turbopumps, 0.56 m spherical GH2 start tank, gas generator + hot-gas
    crossover duct, corrugated turbine exhaust duct, twin 90 deg hydraulic
    gimbal actuators, slimmer reinforcing hatbands, anisotropic Inconel X-750
    tube shading, and widened 27.5:1 throat contour.
  - Authentic J-2 vacuum LH2/LOX exhaust plume & localized throat glow:
    removes fake glowing metal wall & drawn-on interior seam, introduces
    optically thin 19 m Prandtl-Meyer violet-blue expansion fan + restrained
    warm amber-peach fuel-rich gas-generator boundary sheath.
  - Authentic open S-IVB-506 aft engine bay: replaces the sealed 12-spoke
    dark umbrella with a 24-stringer truncated aluminum thrust cone, visible
    ellipsoidal aft LOX bulkhead dome, 8 ambient helium pressurization spheres,
    O2/H2 burner, insulated LH2/LOX feed ducts, and crinkled Kapton/Inconel MLI.
  - S-IVB exterior & SLA bay polish: smooth continuous LH2 tank barrel with
    7 longitudinal weld seams & micro-waffle print-through, neutral satin-black
    IU with 24-connector bare-metal umbilical plate & 120 deg splices, sleek
    systems tunnels, 4-nozzle APS modules, exposed domed forward LH2 bulkhead,
    16 interior IU coldplates + avionics/looms, and realistic light-bouncing
    SLA honeycomb interior & charred separation edges.

Object naming invariants:
  - J-2 hardware: JET_506.* (parented to JET_J2.1)
  - J-2 plume shells: LIFE_Free.J2.* / material LIFE_EMIT_J2.* (parented to JET_J2.1)
  - S-IVB exterior & aft bay: STAGE_506.* (parented to STAGE_SIVB.Datum)
  - SLA / IU interior cavity: MOUNTS_506.* (parented to STAGE_SIVB.Datum, r >= 3.04 m)
"""
from math import cos, sin, pi, tau, radians, exp, sqrt, atan2, hypot
import random

import bpy
import numpy as np
from mathutils import Vector as V, Matrix, Quaternion as Q

from fields import Field
from saturn import Skin, role, name as base_name

Z_AXIS = V((0., 0., 1.))
R_STAGE = 3.300
TAIL_Z = 70.955   # J-2 mount plane in STAGE_SIVB.Datum coords
SKIRT_Z = 72.691  # Aft skirt lower rim in STAGE_SIVB.Datum coords
J2_Z0 = 67.180    # JET_J2.1 local Z=0 (exit plane) in STAGE_SIVB.Datum coords

# J-2 contour profile (z above exit plane, outer radius in m), matching region_jet.py
# with corrected 27.5:1 throat radius (~0.185 m inner / ~0.209 m outer at z=2.18).
J2_PROFILE = (
    (0.00, 0.968), (0.24, 0.943), (0.64, 0.853), (0.95, 0.759),
    (1.33, 0.610), (1.63, 0.464), (1.95, 0.285), (2.08, 0.222),
    (2.18, 0.209), (2.29, 0.236), (2.42, 0.264), (2.74, 0.268),
)


def j2_radius(z):
    """Smooth Hermite outside radius of the upgraded J-2 thrust chamber."""
    p = J2_PROFILE
    def slope(i):
        if i == 8 or i == len(p) - 1:
            return 0.0
        if i == 0:
            return -0.127
        return (p[i + 1][1] - p[i - 1][1]) / (p[i + 1][0] - p[i - 1][0])
    for i, ((a, r), (b, s)) in enumerate(zip(p, p[1:])):
        if z <= b:
            t = max(0.0, min(1.0, (z - a) / (b - a)))
            return (r + (s - r) * t * t * (3.0 - 2.0 * t)
                    + (b - a) * t * (1.0 - t) * ((1.0 - t) * slope(i) - t * slope(i + 1)))
    return p[-1][1]


def _link_mesh(parent, obj_name, verts, faces, mats, ids=None, smooth=True, uv=None):
    me = bpy.data.meshes.new(obj_name)
    me.from_pydata(verts, [], faces)
    for m in mats:
        me.materials.append(m)
    if ids is not None and len(faces):
        me.polygons.foreach_set('material_index', np.asarray(ids, dtype='i'))
    if smooth and len(faces):
        me.polygons.foreach_set('use_smooth', np.ones(len(faces), bool))
    if uv is not None:
        layer = me.uv_layers.new(name='UVMap')
        layer.data.foreach_set('uv', [c for f in me.polygons for vi in f.vertices for c in uv[vi]])
    me.update()
    ob = bpy.data.objects.new(obj_name, me)
    bpy.context.scene.collection.objects.link(ob)
    ob.parent = parent
    return ob


class Builder:
    """Batch smooth & hard-edged procedural hardware into a single clean mesh."""
    def __init__(self, mats):
        self.mats = list(mats)
        self.verts = []
        self.faces = []
        self.ids = []
        self.smooth = []

    def strip(self, rows, mat_ids=0, flip=False, closed=True, smooth=True):
        n = len(rows[0])
        start = len(self.verts)
        self.verts.extend(tuple(p) for row in rows for p in row)
        for j in range(len(rows) - 1):
            mid = mat_ids if isinstance(mat_ids, int) else mat_ids[j]
            sm = smooth if isinstance(smooth, bool) else smooth[j]
            for i in range(n if closed else n - 1):
                a = start + j * n + i
                b = start + j * n + (i + 1) % n
                self.faces.append((a, a + n, b + n, b) if flip else (a, b, b + n, a + n))
                self.ids.append(mid)
                self.smooth.append(sm)

    def cap(self, ring_indices, mat_id=0, flip=False):
        self.faces.append(tuple(reversed(ring_indices)) if flip else tuple(ring_indices))
        self.ids.append(mat_id)
        self.smooth.append(False)

    def lathe(self, center, axis, profile, mat_ids=0, n=32, cap_ends=False, phase=0.0, smooth=True):
        c = V(center)
        w = V(axis).normalized()
        u = w.orthogonal().normalized()
        v = w.cross(u)
        rows = []
        for z, r in profile:
            rows.append([c + w * z + (u * cos(tau * i / n + phase) + v * sin(tau * i / n + phase)) * r
                         for i in range(n)])
        start = len(self.verts)
        self.strip(rows, mat_ids, closed=True, smooth=smooth)
        if cap_ends:
            m0 = mat_ids if isinstance(mat_ids, int) else mat_ids[0]
            m1 = mat_ids if isinstance(mat_ids, int) else mat_ids[-1]
            self.cap(range(start, start + n), m0, flip=True)
            end = start + (len(rows) - 1) * n
            self.cap(range(end, end + n), m1, flip=False)

    def sphere(self, center, radius, mat_id=0, n_lon=32, n_lat=18, scale=(1., 1., 1.)):
        c = V(center)
        sx, sy, sz = scale
        rows = []
        for j in range(n_lat + 1):
            th = pi * j / n_lat
            r = max(1e-4, sin(th)) * radius
            z = cos(th) * radius * sz
            rows.append([c + V((r * sx * cos(tau * i / n_lon),
                                r * sy * sin(tau * i / n_lon), z))
                         for i in range(n_lon)])
        self.strip(rows, mat_id, flip=True, closed=True, smooth=True)

    def tube(self, pts, radii, mat_ids=0, n=20, bellows=0, bellow_amp=0.0):
        pts = [V(p) for p in pts]
        if isinstance(radii, (int, float)):
            radii = [float(radii)] * len(pts)
        # Parallel transport frames for twist-free sweeping
        t0 = (pts[1] - pts[0]).normalized()
        u = t0.orthogonal().normalized()
        rows = []
        for k, (p, rad) in enumerate(zip(pts, radii)):
            if k == 0:
                t = (pts[1] - pts[0]).normalized()
            elif k == len(pts) - 1:
                t = (pts[-1] - pts[-2]).normalized()
            else:
                t = ((pts[k + 1] - pts[k]).normalized() + (pts[k] - pts[k - 1]).normalized()).normalized()
            u = (u - t * u.dot(t))
            if u.length < 1e-6:
                u = t.orthogonal()
            u.normalize()
            v = t.cross(u)
            r_cur = rad
            if bellows > 0 and 0 < k < len(pts) - 1:
                r_cur += bellow_amp * sin(pi * k * bellows / max(1, len(pts) - 1))
            rows.append([p + (u * cos(tau * i / n) + v * sin(tau * i / n)) * r_cur
                         for i in range(n)])
        self.strip(rows, mat_ids, closed=True, smooth=True)

    def box(self, center, dims, rot_mat, mat_id=0):
        c = V(center)
        hx, hy, hz = dims[0] * 0.5, dims[1] * 0.5, dims[2] * 0.5
        corners = [
            V((-hx, -hy, -hz)), V((hx, -hy, -hz)), V((hx, hy, -hz)), V((-hx, hy, -hz)),
            V((-hx, -hy, hz)), V((hx, -hy, hz)), V((hx, hy, hz)), V((-hx, hy, hz)),
        ]
        start = len(self.verts)
        self.verts.extend(tuple(c + rot_mat @ p) for p in corners)
        box_faces = [
            (0, 3, 2, 1), (4, 5, 6, 7),
            (0, 1, 5, 4), (2, 3, 7, 6),
            (1, 2, 6, 5), (3, 0, 4, 7),
        ]
        for f in box_faces:
            self.faces.append(tuple(start + i for i in f))
            self.ids.append(mat_id)
            self.smooth.append(False)

    def finish(self, parent, obj_name):
        me = bpy.data.meshes.new(obj_name)
        me.from_pydata(self.verts, [], self.faces)
        for m in self.mats:
            me.materials.append(m)
        if self.faces:
            me.polygons.foreach_set('material_index', np.asarray(self.ids, dtype='i'))
            me.polygons.foreach_set('use_smooth', np.asarray(self.smooth, dtype=bool))
        me.update()
        ob = bpy.data.objects.new(obj_name, me)
        bpy.context.scene.collection.objects.link(ob)
        ob.parent = parent
        return ob


def _hermite(pts, steps=5):
    pts = [V(p) for p in pts]
    def tan(k):
        if k == 0:
            return (pts[1] - pts[0]).normalized()
        if k == len(pts) - 1:
            return (pts[-1] - pts[-2]).normalized()
        return ((pts[k + 1] - pts[k]).normalized() + (pts[k] - pts[k - 1]).normalized()).normalized()
    out = []
    for i, (p, q) in enumerate(zip(pts, pts[1:])):
        d = (q - p).length
        u, v = tan(i) * d, tan(i + 1) * d
        for h in range(steps):
            t = h / steps
            out.append(p.lerp(q, t * t * (3.0 - 2.0 * t)) + (u * (1.0 - t) - v * t) * t * (1.0 - t))
    out.append(pts[-1])
    return out


# ---------------------------------------------------------------------------
# PBR Material Library (Aerospace Inconel, Cast Aluminum, Crinkled Kapton MLI)
# ---------------------------------------------------------------------------

def _pbr_metal(label, rgb, metal=0.88, rough=0.32, rough_var=0.09,
               noise_scale=38.0, bump_dist=0.00045, bump_str=0.45,
               aniso=0.0, heat_rgb=None, heat_mix=0.0):
    m = bpy.data.materials.new(label)
    m.use_nodes = True
    g = Field(m)
    bs = g.n['Principled BSDF']
    bs.inputs['Metallic'].default_value = metal
    if aniso > 0.0:
        bs.inputs['Anisotropic'].default_value = aniso
        tan = g.node('Tangent')
        tan.direction_type = 'RADIAL'
        tan.axis = 'Z'
        g.set(bs.inputs['Tangent'], tan.outputs[0])
    co = g.node('TexCoord').outputs['Object']
    n1 = g.node('TexNoise')
    g.set(n1.inputs['Vector'], co)
    n1.inputs['Scale'].default_value = noise_scale * 0.14
    n1.inputs['Detail'].default_value = 4.5
    n1.inputs['Roughness'].default_value = 0.60
    n2 = g.node('TexNoise')
    g.set(n2.inputs['Vector'], co)
    n2.inputs['Scale'].default_value = noise_scale
    n2.inputs['Detail'].default_value = 3.5
    n2.inputs['Roughness'].default_value = 0.55
    blend = g.mad(n1.outputs['Fac'], 0.65, g.mul(n2.outputs['Fac'], 0.35))
    dark = tuple(max(0.003, c * 0.80) for c in rgb)
    light = tuple(min(0.95, c * 1.18) for c in rgb)
    col = g.rgb((*dark, 1.0), (*light, 1.0), g.remap(blend, 0.25, 0.75, 0.0, 1.0))
    if heat_rgb is not None and heat_mix > 0.0:
        col = g.rgb(col, (*heat_rgb, 1.0), g.mul(g.remap(n1.outputs['Fac'], 0.35, 0.72, 0.0, 1.0), heat_mix))
    g.set(bs.inputs['Base Color'], col)
    g.set(bs.inputs['Roughness'], g.remap(blend, 0.22, 0.78, max(0.06, rough - rough_var), min(0.92, rough + rough_var)))
    bump = g.node('Bump')
    bump.inputs['Strength'].default_value = bump_str
    bump.inputs['Distance'].default_value = bump_dist
    g.set(bump.inputs['Height'], g.mad(n2.outputs['Fac'], 0.45, n1.outputs['Fac']))
    g.set(bs.inputs['Normal'], bump.outputs['Normal'])
    return m


def _kapton_mli(label, rgb, metal=0.92, rough_lo=0.14, rough_hi=0.34,
                crinkle_scale=7.5, bump_dist=0.0075):
    """Photorealistic crinkled aerospace Kapton / Inconel MLI foil shader."""
    m = bpy.data.materials.new(label)
    m.use_nodes = True
    g = Field(m)
    bs = g.n['Principled BSDF']
    bs.inputs['Metallic'].default_value = metal
    co = g.node('TexCoord').outputs['Object']

    # Multi-scale Voronoi facets + directional crease noise for real crinkled foil
    v1 = g.node('TexVoronoi')
    v1.feature = 'F1'
    g.set(v1.inputs['Vector'], co)
    v1.inputs['Scale'].default_value = crinkle_scale
    v1.inputs['Randomness'].default_value = 0.92

    v2 = g.node('TexVoronoi')
    v2.feature = 'DISTANCE_TO_EDGE'
    g.set(v2.inputs['Vector'], co)
    v2.inputs['Scale'].default_value = crinkle_scale * 2.1
    v2.inputs['Randomness'].default_value = 0.88

    n_fine = g.node('TexNoise')
    g.set(n_fine.inputs['Vector'], co)
    n_fine.inputs['Scale'].default_value = crinkle_scale * 5.2
    n_fine.inputs['Detail'].default_value = 5.0
    n_fine.inputs['Roughness'].default_value = 0.62

    # Also layer the packed LM photographic foil height scan if present
    foil_img = bpy.data.images.get('FOIL_LM.acg_foil002.disp.jpg')
    h_proc = g.mad(v2.outputs['Distance'], 0.55, g.mad(v1.outputs['Distance'], 0.30, g.mul(n_fine.outputs['Fac'], 0.15)))
    if foil_img is not None:
        tex = g.node('TexImage')
        tex.image = foil_img
        tex.projection = 'BOX'
        tex.projection_blend = 0.25
        sc = g.node('VectorMath')
        sc.operation = 'SCALE'
        g.set(sc.inputs[0], co)
        sc.inputs['Scale'].default_value = 1.65
        g.set(tex.inputs['Vector'], sc.outputs[0])
        h_total = g.mad(tex.outputs['Color'], 0.62, g.mul(h_proc, 0.38))
    else:
        h_total = h_proc

    dark = tuple(c * 0.68 for c in rgb)
    light = tuple(min(0.98, c * 1.15) for c in rgb)
    g.set(bs.inputs['Base Color'], g.rgb((*dark, 1.0), (*light, 1.0), g.remap(v2.outputs['Distance'], 0.04, 0.42, 0.0, 1.0)))
    g.set(bs.inputs['Roughness'], g.remap(n_fine.outputs['Fac'], 0.20, 0.80, rough_lo, rough_hi))

    b1 = g.node('Bump')
    b1.inputs['Strength'].default_value = 0.88
    b1.inputs['Distance'].default_value = bump_dist
    g.set(b1.inputs['Height'], h_total)
    b2 = g.node('Bump')
    b2.inputs['Strength'].default_value = 0.35
    b2.inputs['Distance'].default_value = bump_dist * 0.18
    g.set(b2.inputs['Height'], n_fine.outputs['Fac'])
    g.set(b2.inputs['Normal'], b1.outputs['Normal'])
    g.set(bs.inputs['Normal'], b2.outputs['Normal'])
    return m


def _make_j2_palette():
    return {
        'inconel': _pbr_metal('JET_506.StainlessA286', (0.56, 0.57, 0.59), 0.88, 0.31, 0.09,
                              44.0, 0.0005, 0.50, aniso=0.55),
        'hot_inconel': _pbr_metal('JET_506.HotGasAlloy', (0.31, 0.30, 0.31), 0.82, 0.39, 0.10,
                                  52.0, 0.0007, 0.58, aniso=0.35, heat_rgb=(0.36, 0.31, 0.27), heat_mix=0.20),
        'stainless': _pbr_metal('JET_506.Stainless', (0.64, 0.65, 0.66), 0.88, 0.34, 0.06,
                                42.0, 0.00020, 0.22, aniso=0.35),
        'start_tank': _pbr_metal('JET_506.StartTankTi', (0.74, 0.74, 0.73), 0.64, 0.38, 0.08,
                                 42.0, 0.00040, 0.36),
        'cast_alum': _pbr_metal('JET_506.CastAlum', (0.62, 0.63, 0.62), 0.78, 0.40, 0.09,
                                68.0, 0.00085, 0.58),
        'titanium': _pbr_metal('JET_506.Titanium', (0.48, 0.48, 0.47), 0.84, 0.36, 0.08,
                               48.0, 0.00045, 0.46),
        'chrome': _pbr_metal('JET_506.ChromeRod', (0.88, 0.89, 0.90), 0.97, 0.09, 0.03,
                             90.0, 0.00010, 0.18),
        'dark_oxide': _pbr_metal('JET_506.DarkOxide', (0.15, 0.15, 0.16), 0.68, 0.46, 0.09,
                                 40.0, 0.0006, 0.52),
        'cryo_wrap': _pbr_metal('JET_506.CryoWrap', (0.72, 0.71, 0.67), 0.12, 0.60, 0.10,
                                32.0, 0.0016, 0.65),
        'gold_foil': _kapton_mli('JET_506.GoldKapton', (0.82, 0.58, 0.22), 0.76, 0.18, 0.38, 9.5, 0.0072),
        'silver_foil': _kapton_mli('JET_506.SilverMLI', (0.76, 0.77, 0.76), 0.76, 0.20, 0.40, 8.2, 0.0085),
        'silica_cloth': _kapton_mli('JET_506.SilicaCloth', (0.36, 0.35, 0.34), 0.22, 0.54, 0.72, 11.0, 0.0065),
        'braid': _pbr_metal('JET_506.BraidedHose', (0.56, 0.55, 0.53), 0.78, 0.38, 0.08,
                            165.0, 0.0009, 0.70),
    }


# ---------------------------------------------------------------------------
# Pillar 1 & 2: Rocketdyne J-2 Exterior, Powerhead, Throat & Vacuum Plume
# ---------------------------------------------------------------------------

def _upgrade_j2_wall_and_throat(j2, pal):
    """Widen throat to authentic 27.5:1 ratio, slim hoops, upgrade anisotropic Inconel PBR."""
    # 1) Smooth radial expansion at throat (z=2.18) from r_in=0.138 -> 0.184 (+0.045 m)
    #    matching real Rocketdyne J-2 27.5:1 area ratio.
    def throat_dr(z):
        if z < 1.48 or z > 2.66:
            return 0.0
        return 0.044 * exp(-((z - 2.18) / 0.25) ** 2)

    for cname in ('JET_Chamber.Wall', 'JET_Chamber.Liner', 'LIFE_Free.J2.Waist'):
        ob = next((o for o in j2.children if o.name == cname), None)
        if ob is None or ob.type != 'MESH':
            continue
        if ob.data.users > 1:
            ob.data = ob.data.copy()
        me = ob.data
        for v in me.vertices:
            dr = throat_dr(v.co.z)
            if dr > 1e-5:
                r = hypot(v.co.x, v.co.y)
                if r > 0.02:
                    s = (r + dr) / r
                    v.co.x *= s
                    v.co.y *= s
        me.update()

    # Scale injector plate / rim slightly to match widened chamber (z ~ 2.71..2.75)
    for o in j2.children:
        if o.name.startswith(('JET_Chamber.Injector',)):
            o.scale.x *= 1.08
            o.scale.y *= 1.08

    # Hide the fake sharp drawn-on interior ring seam visible in D.S1
    for o in j2.children:
        if o.name.startswith('JET_Chamber.Regenerative return'):
            o.hide_render = True

    # 2) Slim down bulky "washer" reinforcing hoops, push upper hoops (z>1.48) out
    #    with the widened 27.5:1 throat contour (ZERO inner poke-through!), and hide Hoop 06/07.
    band_z = (0.06, 0.19, 0.37, 0.57, 0.78, 0.98, 1.19, 1.41, 1.62, 1.82, 1.95)
    for i, z0 in enumerate(band_z):
        hoop = next((o for o in j2.children if o.name == f'JET_Chamber.Hoop {i + 1:02d}'), None)
        if hoop is None:
            continue
        if i in (5, 6):
            # Occupied by real Fuel Inlet Manifold (z=0.885) & Turbine Exhaust Scroll (z=1.135)
            hoop.hide_render = True
            continue
        if i == 0:
            # Keep exit turnaround manifold ring substantial, subtly refined
            continue
        if hoop.data.users > 1:
            hoop.data = hoop.data.copy()
        me = hoop.data
        dr_th = throat_dr(z0)
        for v in me.vertices:
            r_wall = j2_radius(z0)
            r = hypot(v.co.x, v.co.y)
            # Compress axial width to ~48% and radial protrusion to ~56%, plus throat widening
            v.co.z = z0 + (v.co.z - z0) * 0.48
            if r > 0.02:
                r_base = r + dr_th
                r_new = (r_wall + (r_base - r_wall) * 0.56) if r_base > r_wall else max(r_wall + 0.002, r_base)
                s = r_new / r
                v.co.x *= s
                v.co.y *= s
        me.update()

    # Also ensure legacy flexible hoses / boots / annular manifold stay strictly outboard of widened throat
    for o in j2.children:
        if o.name.startswith(('JET_Head.Flex hose', 'JET_Head.Boot', 'JET_Head.Field splice',
                              'JET_Head.Annular manifold', 'JET_Head.Head flange')) and o.type == 'MESH':
            if o.data.users > 1:
                o.data = o.data.copy()
            for v in o.data.vertices:
                dr_th = throat_dr(v.co.z)
                if dr_th > 1e-4:
                    r = hypot(v.co.x, v.co.y)
                    if r > 0.05:
                        s = (r + dr_th + 0.018) / r
                        v.co.x *= s
                        v.co.y *= s
            o.data.update()

    # 3) Upgrade exterior J-2 tubular wall shader (JET_Chamber.Coolant tubes):
    #    crisp anisotropic Inconel X-750, 360-tube valley darkening + subtle thermal temper
    m_wall = bpy.data.materials.get('JET_Chamber.Coolant tubes')
    if m_wall and m_wall.use_nodes:
        g = Field(m_wall)
        bs = g.n.get('Principled BSDF')
        if bs:
            bs.inputs['Metallic'].default_value = 0.90
            bs.inputs['Anisotropic'].default_value = 0.68
            bs.inputs['Anisotropic Rotation'].default_value = 0.25
            tan = g.node('Tangent')
            tan.direction_type = 'RADIAL'
            tan.axis = 'Z'
            g.set(bs.inputs['Tangent'], tan.outputs[0])

            co = g.node('TexCoord').outputs['Object']
            sep = g.node('SeparateXYZ')
            g.set(sep.inputs[0], co)
            x, y, z = sep.outputs
            ang = g.math('ARCTAN2', y, x)

            # 360-tube procedural micro-corrugation shadow + specular bump
            tube_wave = g.math('COSINE', g.mul(ang, 360.0))
            tube_crown = g.remap(tube_wave, -1.0, 1.0, 0.0, 1.0)

            # Existing JET_temper vertex attribute (braze/crown variation)
            att = g.node('Attribute')
            att.attribute_name = 'JET_temper'

            # Subtle thermal patina peaking near turbine exhaust manifold (z~1.13) & throat (z~2.0)
            n_pat = g.node('TexNoise')
            g.set(n_pat.inputs['Vector'], co)
            n_pat.inputs['Scale'].default_value = 4.2
            n_pat.inputs['Detail'].default_value = 4.5
            n_pat.inputs['Roughness'].default_value = 0.62

            hot_zone = g.remap(z, 0.78, 2.05, 0.08, 0.48)
            # Authentic cold-drawn A-286 stainless steel (cool silver-steel crowns, subtle
            # slate/pale-straw temper near throat — NO F-1 bronze cast!)
            c_crown = g.rgb((0.58, 0.59, 0.61, 1.0), (0.48, 0.46, 0.44, 1.0),
                            g.mul(hot_zone, g.remap(n_pat.outputs['Fac'], 0.25, 0.75, 0.20, 0.90)))
            c_valley = (0.17, 0.18, 0.20, 1.0)
            c_base = g.rgb(c_valley, c_crown, g.mad(tube_crown, 0.65, g.mul(g.math('SUBTRACT', 1.0, att.outputs['Fac']), 0.35)))
            g.set(bs.inputs['Base Color'], c_base)

            # Per-tube roughness variation (0.24 on brushed crowns, 0.44 in brazed valleys)
            r_val = g.mad(g.math('SUBTRACT', 1.0, tube_crown), 0.17, g.remap(n_pat.outputs['Fac'], 0.2, 0.8, 0.23, 0.34))
            g.set(bs.inputs['Roughness'], r_val)

            # Combine crisp 360-tube bump with subtle axial mill grain
            b_tube = g.node('Bump')
            b_tube.inputs['Strength'].default_value = 0.72
            b_tube.inputs['Distance'].default_value = 0.0014
            g.set(b_tube.inputs['Height'], tube_crown)
            prev_n = bs.inputs['Normal'].links[0].from_socket if bs.inputs['Normal'].is_linked else None
            if prev_n is not None:
                g.set(b_tube.inputs['Normal'], prev_n)
            g.set(bs.inputs['Normal'], b_tube.outputs['Normal'])

    # 4) Tone down overly bright chalk-white lip & band metals AND desaturate warm
    #    legacy flecks so the exit rim reads as clean brushed heat-cycled A-286 steel!
    for mname, col_scale, r_floor, sat_cap in (
        ('JET_Chamber.Dressed edge', 0.42, 0.38, 0.16),
        ('JET_Chamber.Swaged face', 0.46, 0.36, 0.16),
        ('JET_Chamber.Turned nickel', 0.52, 0.34, 0.22),
        ('JET_Chamber.Tube returns', 0.48, 0.36, 0.16),
        ('JET_Chamber.Ground hoop shoulders', 0.56, 0.32, 0.30),
        ('JET_Chamber.Formed steel', 0.74, 0.34, 0.45),
        ('JET_Chamber.Bands', 0.72, 0.34, 0.45),
    ):
        mm = bpy.data.materials.get(mname)
        if not mm or not mm.use_nodes:
            continue
        bs = mm.node_tree.nodes.get('Principled BSDF')
        if not bs:
            continue
        g = Field(mm)
        hsv = g.node('HueSaturation')
        hsv.inputs['Saturation'].default_value = sat_cap
        hsv.inputs['Value'].default_value = col_scale
        g.set(hsv.inputs['Color'], g.src(bs.inputs['Base Color']))
        g.set(bs.inputs['Base Color'], hsv.outputs['Color'])
        s = bs.inputs['Roughness']
        g.set(s, g.math('MAXIMUM', r_floor, g.src(s)))

    # 5) Upgrade J-2 INNER liner shader (JET_EMIT_Thrust chamber):
    #    - Authentic J-2 fuel-rich turbine-exhaust film-cooling carbon/oxide axial darkening
    #      below the exhaust injection manifold (z=0.0..1.15 -> dark brushed A-286 charcoal,
    #      z=1.25..2.20 -> brighter reflective upper bell & incandescent throat!).
    #      Eliminates flat pale-grey disc reflection in D.Ignition/D.Dawn while keeping
    #      Earthshine-readable 360 tubes (zero broad wavy banding!) in D.S1 f55.
    m_in = bpy.data.materials.get('JET_EMIT_Thrust chamber')
    if m_in and m_in.use_nodes:
        g = Field(m_in)
        bs = g.n.get('Principled BSDF')
        if bs:
            bs.inputs['Metallic'].default_value = 0.78
            bs.inputs['Anisotropic'].default_value = 0.64
            bs.inputs['Anisotropic Rotation'].default_value = 0.25
            tan = g.node('Tangent')
            tan.direction_type = 'RADIAL'
            tan.axis = 'Z'
            g.set(bs.inputs['Tangent'], tan.outputs[0])

            co = g.node('TexCoord').outputs['Object']
            sep = g.node('SeparateXYZ')
            g.set(sep.inputs[0], co)
            x, y, z = sep.outputs
            ang = g.math('ARCTAN2', y, x)
            tube_wave = g.math('COSINE', g.mul(ang, 360.0))
            tube_crown = g.remap(tube_wave, -1.0, 1.0, 0.0, 1.0)

            # Fine micro-patina (no low-freq angular streaks -> zero broad wavy bands in D.S1 f55!)
            n_micro = g.node('TexNoise')
            g.set(n_micro.inputs['Vector'], co)
            n_micro.inputs['Scale'].default_value = 18.0
            n_micro.inputs['Detail'].default_value = 3.5
            n_micro.inputs['Roughness'].default_value = 0.55

            # Axial turbine-exhaust carbon-film gradient: dark annealed metal at outer lip (z<0.6),
            # rising smoothly above exhaust injection slots (z>1.15) into bright hot upper bell!
            z_up = g.remap(z, 0.30, 1.65, 0.0, 1.0)
            z_curve = g.mul(z_up, z_up)
            c_lip = g.rgb((0.028, 0.030, 0.035, 1.0), (0.088, 0.092, 0.098, 1.0),
                          g.mad(tube_crown, 0.85, g.mul(n_micro.outputs['Fac'], 0.15)))
            c_throat = g.rgb((0.20, 0.21, 0.23, 1.0), (0.48, 0.50, 0.54, 1.0),
                             g.mad(tube_crown, 0.85, g.mul(n_micro.outputs['Fac'], 0.15)))
            c_inner = g.rgb(c_lip, c_throat, z_curve)
            g.set(bs.inputs['Base Color'], c_inner)
            # Matte-satin carbon-film roughness at lip (0.42..0.56) -> tight metallic throat (0.22..0.34)
            r_base = g.remap(z_up, 0.0, 1.0, 0.42, 0.22)
            g.set(bs.inputs['Roughness'], g.mad(g.math('SUBTRACT', 1.0, tube_crown), 0.14, r_base))

            b_in = g.node('Bump')
            b_in.inputs['Strength'].default_value = 0.56
            b_in.inputs['Distance'].default_value = 0.0010
            g.set(b_in.inputs['Height'], tube_crown)
            g.set(bs.inputs['Normal'], b_in.outputs['Normal'])

            # Hydrogen-cooled throat cools rapidly: keep residual cutoff ember restrained
            # and confined strictly deep in the injector/combustion chamber (z > 2.38)!
            throat_mask = g.remap(z, 2.36, 2.66, 0.0, 1.0)
            if bs.inputs['Emission Color'].is_linked:
                prev_em = bs.inputs['Emission Color'].links[0].from_socket
                sc_em = g.node('VectorMath')
                sc_em.operation = 'SCALE'
                g.set(sc_em.inputs[0], prev_em)
                g.set(sc_em.inputs['Scale'], g.mul(throat_mask, 0.24))
                g.set(bs.inputs['Emission Color'], sc_em.outputs[0])


def _build_j2_hardware(j2, pal):
    """Build authentic Rocketdyne J-2 external manifolds, turbopumps, start tank & actuators."""
    # Hide inaccurate legacy 4x 90-deg sink pipes & single sausage pump
    hide_prefixes = (
        'JET_Head.Feed', 'JET_Head.Inlet weld', 'JET_Head.Duct flange',
        'JET_Head.Part line', 'JET_Head.Saddle', 'JET_Head.Rubbed seat',
        'JET_Head.Bridge', 'JET_Head.Anchor', 'JET_Head.Clamp screw',
        'JET_Head.Pump wrap', 'JET_Head.Binding', 'JET_Head.Cinch',
        'JET_Head.Hub', 'JET_Head.Pump riser', 'JET_Head.Boss',
        'JET_Head.Supply', 'JET_Head.Expansion joint', 'JET_Head.Swage',
        'JET_Head.Elbow foot', 'JET_Head.Sense', 'JET_Head.Ferrule',
        'JET_Head.Tie', 'JET_Head.Pushrod', 'JET_Head.Actuator',
        'JET_Head.Barrel end', 'JET_Head.Bearing', 'JET_Head.Lug',
        'JET_Head.Oil line', 'JET_Head.Union',
    )
    for o in j2.children:
        if o.name.startswith(hide_prefixes):
            o.hide_render = True

    mats = [
        pal['inconel'],      # 0: tubular/sheet Inconel
        pal['hot_inconel'],  # 1: hot-gas turbine exhaust / gas generator
        pal['stainless'],    # 2: machined stainless flanges / bands
        pal['cast_alum'],    # 3: turbopump housings / valve bodies
        pal['titanium'],     # 4: actuator barrels / brackets / bolts
        pal['chrome'],       # 5: hydraulic actuator rods
        pal['dark_oxide'],   # 6: dark clamps / clevises / seals
        pal['cryo_wrap'],    # 7: insulated cryogenic LH2 ducting
        pal['gold_foil'],    # 8: crinkled gold Kapton MLI collars
        pal['silver_foil'],  # 9: crinkled silver MLI wrap
        pal['braid'],        # 10: braided metallic flex hoses
        pal['start_tank'],   # 11: satin titanium GH2 start tank sphere
    ]
    b = Builder(mats)

    # Measure exact post-widened outer wall radius directly from JET_Chamber.Wall
    # so zero manifold/strap/bracket vertex can EVER poke through JET_Chamber.Liner!
    wall_ob = next((o for o in j2.children if o.name == 'JET_Chamber.Wall'), None)
    if wall_ob is not None and wall_ob.type == 'MESH' and wall_ob.data.vertices:
        w_pts = np.array([(v.co.z, hypot(v.co.x, v.co.y)) for v in wall_ob.data.vertices])
        def r_wall_actual(z_q):
            m = np.abs(w_pts[:, 0] - z_q) < 0.06
            return float(np.max(w_pts[m, 1])) if np.any(m) else j2_radius(z_q) + 0.015
    else:
        def r_wall_actual(z_q):
            return j2_radius(z_q) + 0.015

    # ------------------------------------------------------------------
    # 1. TAPERED 360-DEG TURBINE EXHAUST SCROLL MANIFOLD (z = 1.135 m)
    #    Fattest at inlet horn (az = +42 deg, facing D.Aft camera!),
    #    smoothly tapering around the full 360 deg perimeter.
    # ------------------------------------------------------------------
    z_exh = 1.135
    r_bell_exh = r_wall_actual(z_exh) + 0.004
    a_horn = radians(42.0)
    n_az, n_sec = 96, 20
    exh_rows = []
    for i in range(n_az):
        a = a_horn + tau * i / n_az
        frac = abs(((i / n_az) + 0.5) % 1.0 - 0.5) * 2.0  # 0 at horn, 1 opposite
        t_rad = 0.056 + 0.068 * (1.0 - frac) ** 0.85
        t_z = 0.068 + 0.058 * (1.0 - frac) ** 0.85
        r_c = r_bell_exh + t_rad * 0.86
        ring = []
        for j in range(n_sec):
            th = tau * j / n_sec
            dr = t_rad * cos(th)
            dz = t_z * sin(th)
            rr = max(r_wall_actual(z_exh + dz) + 0.003, r_c + dr)
            ring.append((rr * cos(a), rr * sin(a), z_exh + dz))
        exh_rows.append(ring)
    exh_rows.append(exh_rows[0])
    b.strip(exh_rows, 1, flip=True, closed=True, smooth=True)

    # Welded circumferential clamp straps & flanged butt seams around the exhaust scroll
    for k in range(12):
        a = a_horn + tau * (k + 0.5) / 12.0
        frac = abs((((k + 0.5) / 12.0) + 0.5) % 1.0 - 0.5) * 2.0
        t_rad = 0.056 + 0.068 * (1.0 - frac) ** 0.85 + 0.009
        t_z = 0.068 + 0.058 * (1.0 - frac) ** 0.85 + 0.009
        r_c = r_bell_exh + t_rad * 0.84
        strap_rows = []
        for da in (-0.018, -0.012, 0.012, 0.018):
            ring = []
            for j in range(n_sec):
                th = tau * j / n_sec
                scale_e = 0.96 if abs(da) > 0.015 else 1.0
                dz = t_z * scale_e * sin(th)
                rr = max(r_wall_actual(z_exh + dz) + 0.004, r_c + t_rad * scale_e * cos(th))
                ring.append((rr * cos(a + da), rr * sin(a + da), z_exh + dz))
            strap_rows.append(ring)
        b.strip(strap_rows, [6, 2, 6], flip=True, closed=True, smooth=False)

    # ------------------------------------------------------------------
    # 2. TOROIDAL FUEL INLET MANIFOLD (z = 0.885 m, just aft of exhaust scroll)
    # ------------------------------------------------------------------
    z_fuel = 0.885
    r_bell_fuel = r_wall_actual(z_fuel) + 0.004
    fuel_rows = []
    for i in range(n_az):
        a = tau * i / n_az
        r_c = r_bell_fuel + 0.054
        ring = []
        for j in range(18):
            th = tau * j / 18.0
            dz = 0.056 * sin(th)
            rr = max(r_wall_actual(z_fuel + dz) + 0.003, r_c + 0.052 * cos(th))
            ring.append((rr * cos(a), rr * sin(a), z_fuel + dz))
        fuel_rows.append(ring)
    fuel_rows.append(fuel_rows[0])
    b.strip(fuel_rows, 2, flip=True, closed=True, smooth=True)

    # Twin reinforcement rings flanking the fuel manifold (strictly outside wall!)
    for dz_f in (-0.062, 0.062):
        zz = z_fuel + dz_f
        rb = r_wall_actual(zz) + 0.002
        b.lathe((0, 0, zz), Z_AXIS, [(-0.009, rb), (-0.007, rb + 0.015),
                                     (0.007, rb + 0.015), (0.009, rb)],
                [6, 0, 6], n=72, smooth=True)

    # ------------------------------------------------------------------
    # 3. CENTRIFUGAL LOX TURBOPUMP (az = +10 deg, z = 2.30..2.86 m)
    # ------------------------------------------------------------------
    a_lox = radians(10.0)
    lox_c = V((0.63 * cos(a_lox), 0.63 * sin(a_lox), 2.52))
    # Squat heavy cast-aluminum volute scroll + bolted flange + turbine stage
    b.lathe(lox_c, Z_AXIS, [
        (-0.24, 0.08), (-0.22, 0.18), (-0.18, 0.21), (-0.14, 0.21),
        (-0.12, 0.16), (-0.06, 0.17), (-0.02, 0.255), (0.06, 0.265),
        (0.11, 0.245), (0.14, 0.18), (0.20, 0.185), (0.26, 0.155),
        (0.32, 0.125),
    ], [1, 1, 1, 6, 2, 3, 3, 2, 3, 3, 2, 3], n=32, cap_ends=True)
    # Volute scroll bolt ring
    for k in range(16):
        ak = tau * k / 16.0
        bp = lox_c + V((0.258 * cos(ak), 0.258 * sin(ak), 0.02))
        b.lathe(bp, Z_AXIS, [(-0.045, 0.011), (0.045, 0.011)], 4, n=6, cap_ends=True, smooth=False)

    # LOX High-Pressure Discharge Duct -> outer injector manifold (strictly r >= 0.285 -> ZERO chamber poke!)
    lox_dis = _hermite([
        lox_c + V((-0.14 * cos(a_lox), -0.14 * sin(a_lox), 0.12)),
        V((0.46 * cos(a_lox + 0.18), 0.46 * sin(a_lox + 0.18), 2.66)),
        V((0.30 * cos(a_lox + 0.12), 0.30 * sin(a_lox + 0.12), 2.68)),
    ], 5)
    b.tube(lox_dis, 0.068, 2, n=18)

    # LOX Suction Feed Duct with gimbal bellows rising to S-IVB thrust mount (z = 3.75)
    lox_suc = _hermite([
        lox_c + V((0.0, 0.0, 0.30)),
        V((0.64 * cos(a_lox), 0.64 * sin(a_lox), 3.16)),
        V((0.54 * cos(a_lox), 0.54 * sin(a_lox), 3.55)),
        V((0.46 * cos(a_lox), 0.46 * sin(a_lox), 3.78)),
    ], 6)
    b.tube(lox_suc, 0.098, 2, n=22, bellows=10, bellow_amp=0.010)
    # Crinkled gold Kapton MLI thermal wrap on upper LOX suction bellows (hero pop in D.Aft!)
    b.tube(lox_suc[3:13], 0.118, 8, n=22)

    # ------------------------------------------------------------------
    # 4. BIG CORRUGATED TURBINE EXHAUST DUCT + HEAT EXCHANGER
    #    Swoops from LOX turbine (+10 deg, z=2.30) around +28..+42 deg
    #    right into the fat inlet horn of the Turbine Exhaust Scroll (z=1.135)
    # ------------------------------------------------------------------
    exh_pts = _hermite([
        lox_c + V((0.06 * cos(a_lox), 0.06 * sin(a_lox), -0.22)),
        V((0.78 * cos(radians(18)), 0.78 * sin(radians(18)), 2.02)),
        V((0.90 * cos(radians(30)), 0.90 * sin(radians(30)), 1.72)),
        V((0.94 * cos(radians(38)), 0.94 * sin(radians(38)), 1.44)),
        V((0.89 * cos(radians(42)), 0.89 * sin(radians(42)), 1.24)),
        V(((r_bell_exh + 0.155) * cos(radians(42)), (r_bell_exh + 0.155) * sin(radians(42)), 1.155)),
    ], 6)
    exh_r = [0.106 + 0.014 * sin(pi * k / max(1, len(exh_pts) - 1)) for k in range(len(exh_pts))]
    b.tube(exh_pts, exh_r, 1, n=24, bellows=14, bellow_amp=0.008)
    # Bolted flanged joints, ribbed bellows & heavy entry transition collar into the scroll!
    for idx_f in (6, 15, 23):
        p = exh_pts[idx_f]
        d = (exh_pts[idx_f + 1] - exh_pts[idx_f - 1]).normalized()
        b.lathe(p, d, [(-0.032, 0.112), (-0.024, 0.140), (0.024, 0.140), (0.032, 0.112)],
                [6, 2, 6], n=24)
        # 12 perimeter hex flange bolts on each exhaust duct joint
        u_f = d.orthogonal().normalized()
        v_f = d.cross(u_f)
        for kb in range(12):
            ak = tau * kb / 12.0
            bp = p + (u_f * cos(ak) + v_f * sin(ak)) * 0.130
            b.lathe(bp, d, [(-0.030, 0.008), (0.030, 0.008)], 4, n=6, cap_ends=True, smooth=False)
    # Heavy welded conical transition horn + bolted saddle flange where duct joins scroll (z=1.155)
    # Kept strictly outboard of r_bell_exh + 0.025 -> ZERO inner liner intrusion!
    p_ent = exh_pts[-3]
    d_ent = (exh_pts[-1] - exh_pts[-5]).normalized()
    b.lathe(p_ent, d_ent, [
        (-0.045, 0.114), (-0.032, 0.144), (-0.004, 0.144), (0.012, 0.124),
        (0.048, 0.134), (0.088, 0.144), (0.108, 0.136),
    ], [6, 2, 6, 1, 1, 6], n=28)
    u_e = d_ent.orthogonal().normalized()
    v_e = d_ent.cross(u_e)
    for kb in range(16):
        ak = tau * kb / 16.0
        bp = p_ent - d_ent * 0.018 + (u_e * cos(ak) + v_e * sin(ak)) * 0.134
        b.lathe(bp, d_ent, [(-0.022, 0.007), (0.022, 0.007)], 4, n=6, cap_ends=True, smooth=False)

    # ------------------------------------------------------------------
    # 5. TALL AXIAL-FLOW LH2 FUEL TURBOPUMP (az = -170 deg, z = 2.05..3.08 m)
    # ------------------------------------------------------------------
    a_lh2 = radians(-170.0)
    lh2_c = V((0.60 * cos(a_lh2), 0.60 * sin(a_lh2), 2.55))
    b.lathe(lh2_c, Z_AXIS, [
        (-0.50, 0.10), (-0.46, 0.165), (-0.36, 0.185), (-0.34, 0.215),
        (-0.30, 0.215), (-0.28, 0.182), (-0.08, 0.182), (-0.05, 0.212),
        (0.01, 0.212), (0.04, 0.175), (0.28, 0.178), (0.32, 0.208),
        (0.37, 0.208), (0.41, 0.170), (0.50, 0.138), (0.56, 0.115),
    ], [1, 1, 2, 6, 2, 3, 2, 6, 2, 3, 3, 2, 6, 3, 2], n=32, cap_ends=True)
    # Axial cooling / stiffening ribs along the tall LH2 pump casing
    for k in range(8):
        ak = tau * k / 8.0
        rib_p = lh2_c + V((0.186 * cos(ak), 0.186 * sin(ak), 0.08))
        rm = Matrix.Rotation(ak, 3, 'Z')
        b.box(rib_p, (0.026, 0.016, 0.42), rm, 3)

    # LH2 High-Pressure Discharge Duct + Main Fuel Valve -> Toroidal Fuel Inlet Manifold (z=0.885)
    lh2_dis = _hermite([
        lh2_c + V((0.05 * cos(a_lh2), 0.05 * sin(a_lh2), -0.44)),
        V((0.72 * cos(radians(-162)), 0.72 * sin(radians(-162)), 1.72)),
        V((0.86 * cos(radians(-155)), 0.86 * sin(radians(-155)), 1.32)),
        V((0.91 * cos(radians(-150)), 0.91 * sin(radians(-150)), 1.02)),
        V((0.82 * cos(radians(-148)), 0.82 * sin(radians(-148)), 0.885)),
    ], 6)
    b.tube(lh2_dis, 0.084, 7, n=22)  # cryogenic insulated wrap
    # Stainless steel flanged valve body (MFV) & bellows on the LH2 discharge line
    for idx_f, rad_f, mat_f in ((7, 0.115, 3), (14, 0.108, 2), (20, 0.112, 2)):
        p = lh2_dis[idx_f]
        d = (lh2_dis[idx_f + 1] - lh2_dis[idx_f - 1]).normalized()
        b.lathe(p, d, [(-0.045, 0.085), (-0.038, rad_f), (0.038, rad_f), (0.045, 0.085)],
                [6, mat_f, 6], n=22)

    # LH2 Suction Feed Duct rising into S-IVB thrust structure (z = 3.78)
    lh2_suc = _hermite([
        lh2_c + V((0.0, 0.0, 0.54)),
        V((0.62 * cos(a_lh2), 0.62 * sin(a_lh2), 3.36)),
        V((0.52 * cos(a_lh2), 0.52 * sin(a_lh2), 3.78)),
    ], 6)
    b.tube(lh2_suc, 0.105, 9, n=22, bellows=8, bellow_amp=0.008)

    # ------------------------------------------------------------------
    # 6. UNMISTAKABLE 0.56 m SPHERICAL GH2 START TANK (az = -80 deg, z = 2.38 m)
    # ------------------------------------------------------------------
    a_st = radians(-80.0)
    st_c = V((0.68 * cos(a_st), 0.68 * sin(a_st), 2.38))
    b.sphere(st_c, 0.275, 11, n_lon=36, n_lat=20)
    # Equatorial weld bead & twin circumferential mounting straps cradling the sphere
    b.lathe(st_c, Z_AXIS, [(-0.012, 0.274), (-0.006, 0.283), (0.006, 0.283), (0.012, 0.274)], 4, n=36)
    st_rad_dir = V((cos(a_st), sin(a_st), 0.0))
    st_tan_dir = V((-sin(a_st), cos(a_st), 0.0))
    for sign in (-1.0, 1.0):
        ax_strap = (st_tan_dir * 0.85 + Z_AXIS * (0.52 * sign)).normalized()
        b.lathe(st_c, ax_strap, [(-0.018, 0.276), (-0.014, 0.288), (0.014, 0.288), (0.018, 0.276)],
                [6, 4, 6], n=36)
    # Bosses & start-tank discharge / recharge plumbing + pneumatic valve block
    b.lathe(st_c + V((0, 0, -0.27)), Z_AXIS, [(-0.06, 0.045), (0.0, 0.065), (0.03, 0.075)], 4, n=18, cap_ends=True)
    b.lathe(st_c + V((0, 0, 0.27)), Z_AXIS, [(-0.03, 0.070), (0.04, 0.052), (0.09, 0.040)], 4, n=18, cap_ends=True)
    # Machined cylindrical pressure-regulator + dual solenoid valve assembly beside start tank
    # (replaces plain placeholder box!)
    vb_p = st_c + st_tan_dir * 0.22 + V((0, 0, -0.24))
    b.lathe(vb_p, Z_AXIS, [
        (-0.085, 0.036), (-0.065, 0.062), (-0.020, 0.066), (-0.010, 0.078),
        (0.012, 0.078), (0.022, 0.058), (0.065, 0.055), (0.085, 0.032),
    ], [6, 4, 2, 6, 4, 3, 6], n=20, cap_ends=True)
    for dz_v in (-0.042, 0.042):
        b.lathe(vb_p + st_rad_dir * 0.055 + V((0, 0, dz_v)), st_rad_dir,
                [(0.0, 0.028), (0.042, 0.026), (0.052, 0.018)], [6, 2], n=14, cap_ends=True)
    b.tube(_hermite([
        st_c + V((0, 0, -0.30)),
        vb_p + V((0, 0, -0.06)),
        V((0.52 * cos(radians(-120)), 0.52 * sin(radians(-120)), 2.02)),
        lh2_c + V((0, 0, -0.44)),
    ], 5), 0.028, 2, n=14)

    # ------------------------------------------------------------------
    # 7. GAS GENERATOR + HOT-GAS SERIES CROSSOVER DUCT (az = +115 deg)
    # ------------------------------------------------------------------
    a_gg = radians(115.0)
    gg_c = V((0.56 * cos(a_gg), 0.56 * sin(a_gg), 2.52))
    b.lathe(gg_c, Z_AXIS, [
        (-0.22, 0.065), (-0.18, 0.098), (-0.02, 0.105), (0.08, 0.118),
        (0.14, 0.095), (0.20, 0.062),
    ], [1, 1, 6, 1, 2], n=24, cap_ends=True)
    # Curved hot-gas crossover duct sweeping from LH2 turbine (-170 deg) around +115 deg -> LOX turbine (+10 deg)
    xover = _hermite([
        lh2_c + V((0.0, 0.0, -0.38)),
        V((0.68 * cos(radians(150)), 0.68 * sin(radians(150)), 2.22)),
        V((0.68 * cos(radians(115)), 0.68 * sin(radians(115)), 2.28)),
        V((0.68 * cos(radians(78)), 0.68 * sin(radians(78)), 2.34)),
        V((0.68 * cos(radians(44)), 0.68 * sin(radians(44)), 2.36)),
        lox_c + V((0.0, 0.0, -0.14)),
    ], 6)
    b.tube(xover, 0.076, 1, n=20, bellows=12, bellow_amp=0.006)
    for idx_f in (6, 14, 22):
        p = xover[idx_f]
        d = (xover[idx_f + 1] - xover[idx_f - 1]).normalized()
        b.lathe(p, d, [(-0.022, 0.078), (-0.016, 0.098), (0.016, 0.098), (0.022, 0.078)], [6, 2, 6], n=20)

    # ------------------------------------------------------------------
    # 8. TWIN ORTHOGONAL HYDRAULIC GIMBAL ACTUATORS (az = -35 deg & -125 deg)
    #    90 deg apart, anchored from r_wall_actual(1.70) so even bottom box corner
    #    clears the flared bell liner by > +35 mm (ZERO poke-through in D.S1 f55!)
    # ------------------------------------------------------------------
    for a_deg in (-35.0, -125.0):
        a = radians(a_deg)
        rad_v = V((cos(a), sin(a), 0.0))
        tan_v = V((-sin(a), cos(a), 0.0))
        r_lo_wall = r_wall_actual(1.69)
        p_lo = rad_v * (r_lo_wall + 0.135) + V((0, 0, 1.78))
        p_hi = rad_v * 0.72 + V((0, 0, 3.68))
        ax = (p_hi - p_lo).normalized()
        L = (p_hi - p_lo).length
        # Forged lower outrigger bracket strictly outboard of r_lo_wall + 0.015!
        b.box(rad_v * (r_lo_wall + 0.078) + V((0, 0, 1.78)), (0.115, 0.125, 0.095), Matrix.Rotation(a, 3, 'Z'), 4)
        b.lathe(p_lo, tan_v, [(-0.088, 0.036), (-0.068, 0.066), (0.068, 0.066), (0.088, 0.036)],
                [2, 6, 2], n=18, cap_ends=True)
        # Mirror-bright chrome hydraulic piston rod (lower 38%)
        b.lathe(p_lo, ax, [(0.05, 0.044), (L * 0.44, 0.044)], 5, n=22)
        # Anodized titanium servo-actuator cylinder barrel (upper 62%)
        b.lathe(p_lo + ax * (L * 0.36), ax, [
            (0.00, 0.062), (0.04, 0.088), (0.08, 0.094), (0.12, 0.082),
            (L * 0.56, 0.082), (L * 0.60, 0.096), (L * 0.64, 0.072),
        ], [6, 2, 4, 4, 2, 6], n=24, cap_ends=True)
        # Upper gimbal clevis & servo-valve block on side of cylinder
        b.lathe(p_hi, tan_v, [(-0.095, 0.038), (-0.070, 0.072), (0.070, 0.072), (0.095, 0.038)],
                [2, 6, 2], n=18, cap_ends=True)
        sv_p = p_lo + ax * (L * 0.68) + tan_v * 0.115
        b.box(sv_p, (0.09, 0.08, 0.17), Matrix.Rotation(a, 3, 'Z'), 3)
        # Twin braided hydraulic steel flex lines routing from servo-valve to thrust mount
        for side in (-1.0, 1.0):
            hp = _hermite([
                sv_p + V((0, 0, side * 0.055)),
                sv_p + tan_v * (0.08 * side) + rad_v * 0.06 + V((0, 0, 0.22)),
                rad_v * 0.78 + tan_v * (0.14 * side) + V((0, 0, 3.62)),
            ], 4)
            b.tube(hp, 0.015, 10, n=10)

    # ------------------------------------------------------------------
    # 9. BRAIDED FLEX LINES, TELEMETRY HARNESS & GOLD KAPTON UPPER COLLAR
    # ------------------------------------------------------------------
    # Wrap-around braided stainless flex hoses & instrumentation looms around powerhead
    for k, (a0, a1, z0, z1, r0) in enumerate([
        (-155, -95, 1.98, 2.15, 0.44),
        (-65, -5, 1.88, 2.28, 0.50),
        (28, 102, 1.92, 2.42, 0.52),
        (125, 175, 2.15, 2.65, 0.54),
    ]):
        pts = []
        for s in range(7):
            u = s / 6.0
            ang = radians(a0 + (a1 - a0) * u)
            zz = z0 + (z1 - z0) * u + 0.04 * sin(pi * u)
            rr = max(j2_radius(zz) + 0.07, r0 + 0.05 * sin(pi * u))
            pts.append(V((rr * cos(ang), rr * sin(ang), zz)))
        b.tube(_hermite(pts, 4), 0.018, 10, n=10)

    # Crinkled gold Kapton MLI blanket sleeve around the upper gimbal mount collar (z = 3.15..3.76)
    ml_rows = []
    n_ml = 48
    for j_z, (zz, rr) in enumerate([(3.15, 0.34), (3.32, 0.38), (3.52, 0.46), (3.68, 0.56), (3.76, 0.61)]):
        row = []
        for i in range(n_ml):
            a = tau * i / n_ml
            wob = 0.011 * sin(9 * a + zz * 7.0) + 0.006 * cos(17 * a - zz * 11.0)
            row.append(((rr + wob) * cos(a), (rr + wob) * sin(a), zz))
        ml_rows.append(row)
    b.strip(ml_rows, 8, closed=True, smooth=True)

    ob = b.finish(j2, 'JET_506.Powerhead and manifolds')
    return ob


def _copy_emission_fcurves(src_mat, dst_mat, gain_scale=1.0):
    """Copy Emission Strength keyframes from src_mat so D.S1 cutoff & tli.mainstage work identically."""
    if not src_mat or not src_mat.node_tree or not src_mat.node_tree.animation_data:
        return
    src_act = src_mat.node_tree.animation_data.action
    if not src_act:
        return
    dst_em = dst_mat.node_tree.nodes.get('Emission')
    if not dst_em:
        return
    for fc in src_act.fcurves:
        if 'nodes["Emission"].inputs[1]' in fc.data_path:
            for kp in fc.keyframe_points:
                dst_em.inputs[1].default_value = kp.co.y * gain_scale
                dst_em.inputs[1].keyframe_insert('default_value', frame=kp.co.x)
            if dst_mat.node_tree.animation_data and dst_mat.node_tree.animation_data.action:
                for dfc in dst_mat.node_tree.animation_data.action.fcurves:
                    for kp in dfc.keyframe_points:
                        kp.interpolation = 'LINEAR'
            return


def _upgrade_j2_plume(key, j2):
    """Overhaul J-2 vacuum LH2/LOX exhaust plume, throat glow & aft-bay bounce:
    - Optically thin, ray-integrated near-transparent violet-blue vacuum fan (22 m)
      inside an oversized bounding frustum (ZERO cone edges possible!).
    - Restrained gossamer warm amber-peach fuel-rich gas-generator boundary sheath.
    - Concentrated incandescent throat gas core (zero milky floodlight).
    - Camera-invisible plume bounce emitter at lip so J-2 fire physically lights
      the powerhead, start tank, crinkled Kapton MLI cone, and 8 helium spheres!
    """
    hyd_ob = next((o for o in j2.children if o.name == 'LIFE_Free.J2.Hydrogen'), None)
    plume_active = (hyd_ob is not None and not hyd_ob.hide_render
                    and key in ('D.Stage', 'D.Aft', 'D.S1', 'D.Ignition', 'D.Dawn', 'D.Parking'))

    # 0) Move baked S1_Gas point light deep into the J-2 throat (z=+0.74 -> +1.96 m)
    #    and shrink shadow_soft_size (0.59 m -> 0.14 m < throat r=0.184 m) so zero light
    #    leaks through the throat wall onto exterior powerhead foil!
    gas_ob = bpy.data.objects.get('S1_Gas')
    if gas_ob is not None and plume_active:
        bpy.context.view_layer.update()
        p_throat_w = j2.matrix_world @ V((0.0, 0.0, 1.96))
        if gas_ob.parent is not None:
            gas_ob.location = gas_ob.parent.matrix_world.inverted() @ p_throat_w
        else:
            gas_ob.location = p_throat_w
        if getattr(gas_ob.data, 'type', None) == 'POINT':
            gas_ob.data.shadow_soft_size = 0.14

    # 1) Retune existing LIFE_EMIT_J2.Waist (blazing white-blue incandescent throat core)
    m_waist = bpy.data.materials.get('LIFE_EMIT_J2.Waist')
    if m_waist and m_waist.use_nodes:
        g = Field(m_waist)
        em = g.n.get('Emission')
        if em and em.inputs[0].is_linked:
            prev = em.inputs[0].links[0].from_socket
            mul = g.node('MixRGB')
            mul.blend_type = 'MULTIPLY'
            mul.inputs[0].default_value = 1.0
            g.set(mul.inputs[1], prev)
            mul.inputs[2].default_value = (1.42, 1.38, 1.32, 1.0)
            g.set(em.inputs[0], mul.outputs[0])
        if m_waist.node_tree.animation_data and m_waist.node_tree.animation_data.action:
            for fc in m_waist.node_tree.animation_data.action.fcurves:
                if 'nodes["Emission"].inputs[1]' in fc.data_path:
                    for kp in fc.keyframe_points:
                        kp.co.y *= 3.80
                    fc.update()

    # 2) Retune existing LIFE_EMIT_J2.Hydrogen: steep quadratic axial gradient inside bell!
    #    Blazing incandescent throat core (z > 1.35 m) dropping to strictly 0.0 at exit lip
    #    (z <= 0.65) so D.Ignition & D.Dawn outer lip stays crisp dark brushed metal!
    m_hyd = bpy.data.materials.get('LIFE_EMIT_J2.Hydrogen')
    if m_hyd and m_hyd.use_nodes:
        g = Field(m_hyd)
        em = g.n.get('Emission')
        if em and em.inputs[0].is_linked:
            prev = em.inputs[0].links[0].from_socket
            co = g.node('TexCoord').outputs['Object']
            sep = g.node('SeparateXYZ')
            g.set(sep.inputs[0], co)
            z_j2 = sep.outputs['Z']
            # Steep quadratic axial falloff: 1.70 deep in throat -> 0.0 at outer lip (z<=0.65)
            ax_t = g.remap(z_j2, 0.65, 1.88, 0.0, 1.0)
            ax_grad = g.mul(g.mul(ax_t, ax_t), 1.70)
            col_grad = g.rgb((0.46, 0.66, 1.15, 1.0), (1.10, 1.09, 1.12, 1.0), ax_t)
            mul = g.node('MixRGB')
            mul.blend_type = 'MULTIPLY'
            mul.inputs[0].default_value = 1.0
            g.set(mul.inputs[1], prev)
            g.set(mul.inputs[2], col_grad)
            sc = g.node('VectorMath')
            sc.operation = 'SCALE'
            g.set(sc.inputs[0], mul.outputs[0])
            g.set(sc.inputs['Scale'], ax_grad)
            g.set(em.inputs[0], sc.outputs[0])
        if m_hyd.node_tree.animation_data and m_hyd.node_tree.animation_data.action:
            for fc in m_hyd.node_tree.animation_data.action.fcurves:
                if 'nodes["Emission"].inputs[1]' in fc.data_path:
                    for kp in fc.keyframe_points:
                        kp.co.y *= 0.28
                    fc.update()

    # 3) Retune existing LIFE_EMIT_J2.Shear -> ultra-delicate shear boundary
    #    hitting 0.0 near outer lip (zero pale blue-grey haze veil across bell mouth!)
    m_sh = bpy.data.materials.get('LIFE_EMIT_J2.Shear')
    if m_sh and m_sh.use_nodes:
        g = Field(m_sh)
        em = g.n.get('Emission')
        if em and em.inputs[0].is_linked:
            prev = em.inputs[0].links[0].from_socket
            co = g.node('TexCoord').outputs['Object']
            sep = g.node('SeparateXYZ')
            g.set(sep.inputs[0], co)
            z_j2 = sep.outputs['Z']
            ax_st = g.remap(z_j2, 0.65, 1.78, 0.0, 1.0)
            ax_sh = g.mul(g.mul(ax_st, ax_st), 0.65)
            band = g.mul(g.remap(z_j2, 1.18, 0.85, 0.0, 1.0), g.remap(z_j2, -2.8, -0.10, 0.15, 1.0))
            tint = g.rgb((0.44, 0.64, 1.12, 1.0), (1.18, 0.78, 0.46, 1.0), g.mul(band, 0.34))
            mul = g.node('MixRGB')
            mul.blend_type = 'MULTIPLY'
            mul.inputs[0].default_value = 1.0
            g.set(mul.inputs[1], prev)
            g.set(mul.inputs[2], tint)
            sc = g.node('VectorMath')
            sc.operation = 'SCALE'
            g.set(sc.inputs[0], mul.outputs[0])
            g.set(sc.inputs['Scale'], ax_sh)
            g.set(em.inputs[0], sc.outputs[0])
        if m_sh.node_tree.animation_data and m_sh.node_tree.animation_data.action:
            for fc in m_sh.node_tree.animation_data.action.fcurves:
                if 'nodes["Emission"].inputs[1]' in fc.data_path:
                    for kp in fc.keyframe_points:
                        kp.co.y *= 0.28
                    fc.update()

    if not plume_active:
        return

    # 4) Seamless 13 m wide cubic Prandtl-Meyer vacuum expansion volume strictly OUTSIDE EVERY camera!
    #    Cubic flare r_frust(d) = 1.04 + 0.37*d + 0.0085*d^3 (starting at z=-0.04, 4 cm aft of lip):
    #      - D.S1 f20 cam (d=3.84, r=3.03) -> r_frust=2.94 (+0.09 m strictly outside!)
    #      - D.Ignition f110 cam (d=6.11, r=8.46) -> r_frust=5.24 (+3.22 m strictly outside!)
    #      - D.Dawn f200 cam (d=44.0, r=21.0) -> strictly outside!
    #    Delayed lip onset (d=0.65..2.00 m aft of exit lip) keeps the sightline across the far-left
    #    outer lip 100% clear dark brushed metal, while the wide cubic vacuum expansion
    #    (r_exp = 0.72 + 0.26*d + 0.0060*d^3, exp(-1.15*rho^2)) blooms symmetrically BOTH below
    #    AND clearly ABOVE the green airglow horizon into starry space!
    n_v = 56
    n_z = 14
    length = 13.0
    verts = []
    for kz in range(n_z + 1):
        d_k = length * (kz / n_z)
        r_k = 1.04 + 0.37 * d_k + 0.0085 * (d_k ** 3)
        z_k = -0.04 - d_k
        verts.extend((r_k * cos(tau * i / n_v), r_k * sin(tau * i / n_v), z_k) for i in range(n_v))
    faces = []
    for kz in range(n_z):
        b0 = kz * n_v
        b1 = (kz + 1) * n_v
        faces.extend((b0 + i, b1 + i, b1 + (i + 1) % n_v, b0 + (i + 1) % n_v) for i in range(n_v))
    faces.append(tuple(range(n_v)))
    faces.append(tuple(range((n_z + 1) * n_v - 1, n_z * n_v - 1, -1)))

    m_fan = bpy.data.materials.new('LIFE_EMIT_J2.ExpansionFan')
    m_fan.use_nodes = True
    m_fan.cycles.volume_step_rate = 1.25
    m_fan.cycles.emission_sampling = 'NONE'
    g = Field(m_fan)
    g.n.clear()

    co = g.node('TexCoord').outputs['Object']
    sep = g.node('SeparateXYZ')
    g.set(sep.inputs[0], co)
    x, y, z_raw = sep.outputs
    d = g.math('MAXIMUM', 0.0, g.mul(g.add(z_raw, 0.04), -1.0))

    # Wide cubic Prandtl-Meyer vacuum plume radius: 1.32*r_exp(d) < r_frust(d) at EVERY d in [0..13]!
    d3 = g.mul(g.mul(d, d), d)
    r_exp = g.mad(d3, 0.0060, g.mad(d, 0.26, 0.72))
    r_xy = g.math('SQRT', g.mad(x, x, g.mul(y, y)))
    rho = g.math('DIVIDE', r_xy, r_exp)
    rho2 = g.mul(rho, rho)

    # Broad smooth C2 radial decay hitting ZERO strictly before the bounding wall
    core_profile = g.math('EXPONENT', g.mul(rho2, -1.15))
    outer_t = g.remap(rho, 0.48, 1.32, 1.0, 0.0)
    outer_kill = g.mul(outer_t, outer_t)

    # Delayed onset (d=0.65..2.00 m aft of exit lip) clears the sightline to the dark outer bell lip!
    axial_in = g.remap(d, 0.65, 2.00, 0.0, 1.0)
    axial_decay = g.math('POWER', g.add(1.0, g.mul(d, 0.55)), -2.05)
    axial_kill = g.remap(d, 7.5, 12.6, 1.0, 0.0)

    # Subtle streamlined velocity striations
    ang = g.math('ARCTAN2', y, x)
    stria = g.noise(g.vec(g.mul(g.math('COSINE', ang), 6.0),
                          g.mul(g.math('SINE', ang), 6.0),
                          g.mul(d, 0.16)), detail=2.5)
    stria_mod = g.mad(stria, 0.42, 0.79)

    # Restrained whisper of warm peach-amber gas-generator boundary streak hugging outer shear
    gg_ring = g.math('EXPONENT', g.mul(g.math('POWER', g.math('SUBTRACT', rho, 0.78), 2.0), -26.0))
    gg_axial = g.mul(g.remap(d, 0.02, 0.20, 0.0, 1.0), g.remap(d, 0.85, 3.2, 1.0, 0.0))
    gg_asym = g.mad(g.math('COSINE', g.math('SUBTRACT', ang, radians(42.0))), 0.30, 0.70)
    gg_weight = g.mul(g.mul(gg_ring, gg_axial), g.mul(gg_asym, 0.20))

    # Pure near-transparent OH-band violet-blue vacuum fan + whisper of warm boundary trace
    col_core = g.rgb((0.56, 0.70, 1.0, 1.0), (0.44, 0.56, 1.0, 1.0), g.remap(d, 0.0, 4.2, 0.0, 1.0))
    col_final = g.rgb(col_core, (1.0, 0.64, 0.32, 1.0), g.math('MINIMUM', 0.34, gg_weight))

    density = g.mul(g.mul(g.mul(core_profile, outer_kill), g.mul(axial_in, g.mul(axial_decay, axial_kill))), stria_mod)
    total_emit = g.add(density, g.mul(gg_weight, g.mul(outer_kill, g.mul(stria_mod, 0.16))))

    em = g.node('Emission')
    em.name = 'Emission'
    col_scaled = g.node('VectorMath')
    col_scaled.operation = 'SCALE'
    g.set(col_scaled.inputs[0], col_final)
    g.set(col_scaled.inputs['Scale'], total_emit)
    g.set(em.inputs[0], col_scaled.outputs[0])
    em.inputs[1].default_value = 0.068
    g.set(g.node('OutputMaterial').inputs['Volume'], em.outputs[0])

    # Delicate gossamer gain_scale=0.16 keeps vacuum LH2/LOX plume optically thin & transparent
    # while still visibly fanning above & below the green airglow horizon with crisp dark lip!
    _copy_emission_fcurves(m_hyd, m_fan, gain_scale=0.16)

    fan_ob = _link_mesh(j2, 'LIFE_Free.J2.ExpansionFan', verts, faces, [m_fan], smooth=True)
    fan_ob.visible_shadow = False
    fan_ob.visible_diffuse = False
    fan_ob.visible_glossy = False
    fan_ob.visible_volume_scatter = False
    fan_ob.display_type = 'WIRE'

    # 5) Restrained camera-invisible J-2 Plume Bounce Annulus far outboard of bell (r=2.15..3.15 m,
    #    z=+0.58..+0.44 m), normal pointing +Z toward the open aft bay ONLY -> ZERO rays enter the
    #    nozzle mouth AND ZERO close-range blowout on the J-2 exterior manifolds (r=0.80 m)!
    #    Low-key gain_scale=2.8 keeps shadow-side aft-bay exposure moody & keeps manifolds dimmer than bell!
    nb = 36
    b_verts = ([(2.15 * cos(tau * i / nb), 2.15 * sin(tau * i / nb), 0.58) for i in range(nb)]
               + [(3.15 * cos(tau * i / nb), 3.15 * sin(tau * i / nb), 0.44) for i in range(nb)])
    b_faces = [(i, nb + i, nb + (i + 1) % nb, (i + 1) % nb) for i in range(nb)]
    m_bnc = bpy.data.materials.new('LIFE_EMIT_J2.BounceHalo')
    m_bnc.use_nodes = True
    m_bnc.cycles.emission_sampling = 'AUTO'
    gb = Field(m_bnc)
    gb.n.clear()
    emb = gb.node('Emission')
    emb.name = 'Emission'
    emb.inputs[0].default_value = (0.58, 0.72, 1.0, 1.0)
    emb.inputs[1].default_value = 1.0
    # Emit only upward (+Z) toward the aft stage using Geometry Backfacing mask
    geo = gb.node('NewGeometry')
    tr = gb.node('BsdfTransparent')
    mx = gb.node('MixShader')
    gb.set(mx.inputs[0], geo.outputs['Backfacing'])
    gb.set(mx.inputs[1], emb.outputs[0])
    gb.set(mx.inputs[2], tr.outputs[0])
    gb.set(gb.node('OutputMaterial').inputs['Surface'], mx.outputs[0])
    _copy_emission_fcurves(m_hyd, m_bnc, gain_scale=2.8)

    bnc_ob = _link_mesh(j2, 'LIFE_Free.J2.BounceHalo', b_verts, b_faces, [m_bnc], smooth=True)
    bnc_ob.visible_camera = False
    bnc_ob.visible_shadow = False
    bnc_ob.visible_transmission = False
    bnc_ob.visible_volume_scatter = False
    bnc_ob.visible_diffuse = True
    bnc_ob.visible_glossy = True


# ---------------------------------------------------------------------------
# Pillar 3: Authentic Open S-IVB-506 Aft Thrust Cone & Engine Bay
# ---------------------------------------------------------------------------

def _build_sivb_aft_bay(iv, pal):
    """Replace the sealed 12-spoke black umbrella with an authentic open
    S-IVB-506 aft engine compartment:
      - 24-stringer truncated aluminum thrust cone (r=2.16 -> 0.64 m)
      - Recessed ellipsoidal aft LOX bulkhead dome + inner skirt frames
      - 8 ambient helium pressurization spheres (24 in) in mounting cradles
      - O2/H2 burner, insulated LH2/LOX ducts, hydraulic pack & harnesses
      - Crinkled silver & gold Kapton MLI blankets around the gimbal bay
    Stays strictly inside S-II interstage clearance envelope (zero collisions!).
    """
    # Hide the old sealed dark umbrella gores & webs
    hide_prefixes = (
        'STAGE_Thrust cone', 'STAGE_Aft insulation',
        'STAGE_Trim.Thrust web', 'STAGE_Trim.Blanket.',
        'STAGE_Trim.Aft blanket.', 'STAGE_Trim.Web locknuts',
        'STAGE_Trim.Blanket studs', 'STAGE_Trim.Binding eyelets',
        'STAGE_Trim.Lacing', 'STAGE_Trim.Signal loom',
        'STAGE_Trim.Loom ', 'STAGE_Trim.Terminal cap',
        'STAGE_Trim.Case rim', 'STAGE_Trim.Bond jumper',
        'STAGE_Trim.Hold down', 'STAGE_Trim.Clip foot',
        'STAGE_Trim.Binding ring', 'STAGE_Trim.Aft return',
        'STAGE_Trim.Load foot', 'STAGE_Trim.Frame anchors',
    )
    for o in iv.children:
        if o.name.startswith(hide_prefixes):
            o.hide_render = True

    mats = [
        _pbr_metal('STAGE_506.ThrustConeAlum', (0.52, 0.53, 0.52), 0.68, 0.40, 0.09, 34.0, 0.0007, 0.52),   # 0: milled 7075 aluminum cone
        _pbr_metal('STAGE_506.ZincPrimer', (0.37, 0.40, 0.30), 0.34, 0.49, 0.09, 28.0, 0.0008, 0.50),       # 1: zinc-chromate structural primer
        _pbr_metal('STAGE_506.LoxDome', (0.58, 0.57, 0.53), 0.60, 0.40, 0.10, 22.0, 0.0009, 0.55),          # 2: bare/anodized LOX dome aluminum
        _pbr_metal('STAGE_506.HeliumSphere', (0.72, 0.69, 0.61), 0.62, 0.42, 0.09, 36.0, 0.0005, 0.42),     # 3: satin bead-blasted titanium helium bottles
        pal['silver_foil'],                                                                                  # 4: crinkled aluminized-silver MLI
        pal['silica_cloth'],                                                                                 # 5: woven dark Inconel/silica batting
        pal['stainless'],                                                                                    # 6: stainless ducting / clamps
        pal['dark_oxide'],                                                                                   # 7: dark anodized fittings / shadow recesses
        pal['cryo_wrap'],                                                                                    # 8: insulated LH2/LOX ducts
        pal['braid'],                                                                                        # 9: braided looms
        pal['gold_foil'],                                                                                    # 10: restrained gold Kapton cuff accents only
    ]
    b = Builder(mats)

    # 1. TRUNCATED ALUMINUM THRUST CONE (z = 70.96 -> 72.64, r = 0.64 -> 2.16 m)
    #    Authentic S-IVB 168-inch base tapering to J-2 gimbal ring!
    z_top, r_top = 72.64, 2.16
    z_bot, r_bot = TAIL_Z + 0.01, 0.645
    def cone_r(z):
        t = (z - z_bot) / (z_top - z_bot)
        return r_bot + (r_top - r_bot) * t

    # Outer aluminum cone skin + 3 machined circumferential stiffening rings
    b.lathe((0, 0, 0), Z_AXIS, [
        (z_bot, r_bot), (z_bot + 0.08, r_bot + 0.04), (71.50, cone_r(71.50)),
        (72.05, cone_r(72.05)), (z_top, r_top), (z_top + 0.18, r_top + 0.04),
    ], [0, 0, 0, 0, 1], n=96, smooth=True)

    for zr in (71.10, 71.56, 72.06, 72.58):
        rr = cone_r(min(zr, z_top))
        b.lathe((0, 0, zr), Z_AXIS, [
            (-0.026, rr - 0.005), (-0.022, rr + 0.042),
            (0.022, rr + 0.042), (0.026, rr - 0.005),
        ], [7, 6, 7], n=96)

    # 24 crisp exterior hat-section axial stringers along the thrust cone
    n_str = 24
    for j in range(n_str):
        a = tau * j / n_str
        rad_v = V((cos(a), sin(a), 0.0))
        tan_v = V((-sin(a), cos(a), 0.0))
        # Hat cross-section profiles at z_bot+0.03 and z_top-0.02
        prof = [(-0.036, -0.006), (-0.030, 0.006), (-0.018, 0.056),
                (0.018, 0.056), (0.030, 0.006), (0.036, -0.006)]
        rows = []
        for zz in (z_bot + 0.03, 71.56, 72.06, z_top - 0.01):
            rr = cone_r(zz)
            scale_h = 0.72 + 0.28 * (zz - z_bot) / (z_top - z_bot)
            rows.append([rad_v * (rr + h * scale_h) + tan_v * (y * scale_h) + V((0, 0, zz))
                         for y, h in prof])
        b.strip(rows, [1, 6, 0, 6, 1], closed=False, smooth=False)

    # Authentic crinkled aluminized-silver MLI & woven silica/Inconel thermal batting draped
    # across lower & mid thrust cone bays (real S-IVB-506 hardware — zero flat gold decal look!)
    cloth_bays = {1, 4, 7, 10}
    for j in range(12):
        a0 = tau * (j * 2 + 0.08) / n_str
        a1 = tau * (j * 2 + 1.92) / n_str
        mat_mli = 5 if j in cloth_bays else 4
        z_hi_bay = 71.92 if j % 2 == 0 else 72.18
        rows = []
        for k_z in range(8):
            u_z = k_z / 7.0
            zz = 71.05 + u_z * (z_hi_bay - 71.05)
            rr = cone_r(zz) + 0.022
            row = []
            for k_a in range(10):
                u_a = k_a / 9.0
                aa = a0 + (a1 - a0) * u_a
                pinch = sin(pi * u_a) * sin(pi * u_z)
                crk = (0.018 * sin(19 * u_a + 7 * u_z + j * 1.7)
                       + 0.011 * cos(31 * u_a - 13 * u_z + j)) * pinch
                row.append(((rr + crk) * cos(aa), (rr + crk) * sin(aa), zz))
            rows.append(row)
        b.strip(rows, mat_mli, closed=False, smooth=True)

    # 2. EXPOSED ELLIPSOIDAL AFT LOX BULKHEAD DOME & OPEN SKIRT ANNULUS (r = 2.16..3.25 m)
    #    Recesses forward into the aft skirt cavity so raking light & J-2 glow reveal real depth!
    dome_prof = []
    for k in range(13):
        u = k / 12.0
        rr = 2.12 + u * (3.24 - 2.12)
        # Ellipsoidal aft LOX bulkhead curving forward from z=72.64 up to z=73.38 at skirt wall
        zz = 72.64 + 0.74 * (1.0 - (1.0 - u) ** 1.75)
        dome_prof.append((zz, rr))
    # Close down along inner aft skirt wall back to SKIRT_Z (72.691)
    dome_prof.extend([(73.38, 3.245), (73.02, 3.245), (SKIRT_Z + 0.01, 3.245)])
    b.lathe((0, 0, 0), Z_AXIS, dome_prof, [2] * 12 + [1, 1, 1], n=96, smooth=True)

    # Radial structural gusset webs & inner aft-skirt ring frames inside the open annulus
    for z_ring in (72.76, 73.08):
        b.lathe((0, 0, z_ring), Z_AXIS, [
            (-0.025, 3.245), (-0.020, 3.12), (0.020, 3.12), (0.025, 3.245),
        ], [1, 6, 1], n=96)
    for j in range(24):
        a = tau * j / 24.0
        rm = Matrix.Rotation(a, 3, 'Z')
        # Recessed radial gusset rib bridging thrust cone rim (r=2.16) to inner skirt wall (r=3.18)
        b.box(V((2.68 * cos(a), 2.68 * sin(a), 72.92)), (0.98, 0.032, 0.24), rm, 1 if j % 2 else 0)

    # Neutralize legacy mustard/iridite gimbal forging at thrust-cone center
    m_ox = bpy.data.materials.get('STAGE_Trim.Oxidized alloy')
    if m_ox and m_ox.use_nodes:
        bs_ox = m_ox.node_tree.nodes.get('Principled BSDF')
        if bs_ox:
            gox = Field(m_ox)
            hsv_ox = gox.node('HueSaturation')
            hsv_ox.inputs['Saturation'].default_value = 0.12
            hsv_ox.inputs['Value'].default_value = 0.45
            gox.set(hsv_ox.inputs['Color'], gox.src(bs_ox.inputs['Base Color']))
            gox.set(bs_ox.inputs['Base Color'], hsv_ox.outputs['Color'])

    # 3. EIGHT HIGH-PRESSURE AMBIENT HELIUM PRESSURIZATION SPHERES (r = 0.29 m, 24-in bottles)
    #    Mounted in circular cradle brackets inside the open annulus (r = 2.68 m, z = 72.78 m).
    #    Clearance check: r_max = 2.68 + 0.29 = 2.97 m at z >= 72.49 m -> > 0.25 m clear of S-II interstage!
    sphere_angles = (18, 56, 98, 138, 198, 236, 278, 318)
    for idx_s, deg in enumerate(sphere_angles):
        a = radians(deg)
        sc = V((2.66 * cos(a), 2.66 * sin(a), 72.76))
        rad_v = V((cos(a), sin(a), 0.0))
        tan_v = V((-sin(a), cos(a), 0.0))
        b.sphere(sc, 0.285, 3, n_lon=28, n_lat=16)
        # Cradle mounting ring & twin standoff struts anchoring sphere to thrust cone & skirt frame
        b.lathe(sc, Z_AXIS, [(-0.022, 0.286), (-0.016, 0.304), (0.016, 0.304), (0.022, 0.286)],
                [7, 6, 7], n=28)
        b.lathe(sc + V((0, 0, -0.285)), Z_AXIS, [(-0.04, 0.035), (0.01, 0.055), (0.04, 0.068)], 6, n=14, cap_ends=True)
        # Support struts to thrust cone rim and outer skirt frame (smooth n=16 for clean 4K edges)
        b.tube([sc - rad_v * 0.28, V((2.18 * cos(a), 2.18 * sin(a), 72.68))], 0.024, 6, n=16)
        b.tube([sc + rad_v * 0.28, V((3.16 * cos(a), 3.16 * sin(a), 72.82))], 0.024, 6, n=16)

    # Circumferential stainless helium manifold header linking all 8 spheres around the annulus
    he_ring = [V((2.46 * cos(tau * i / 96), 2.46 * sin(tau * i / 96), 72.52)) for i in range(97)]
    b.tube(he_ring, 0.032, 6, n=20)

    # 4. O2/H2 BURNER REPRESSURIZATION ASSEMBLY + CYLINDRICAL HYDRAULIC POWER PACK
    #    (replaces plain placeholder box with real aerospace pressure vessels & accumulators!)
    for a_deg, is_burner in ((-12.0, True), (168.0, False)):
        a = radians(a_deg)
        pc = V((2.64 * cos(a), 2.64 * sin(a), 72.74))
        tan_v = V((-sin(a), cos(a), 0.0))
        rad_v = V((cos(a), sin(a), 0.0))
        if is_burner:
            b.lathe(pc, tan_v, [(-0.36, 0.09), (-0.32, 0.145), (0.32, 0.145), (0.36, 0.09)],
                    [6, 4, 6], n=24, cap_ends=True)
            b.tube([pc + tan_v * 0.34, V((2.46 * cos(a + 0.22), 2.46 * sin(a + 0.22), 72.54))], 0.048, 6, n=12)
        else:
            # Cylindrical hydraulic reservoir + twin spherical accumulators + braided lines
            b.lathe(pc - tan_v * 0.08, tan_v, [
                (-0.24, 0.08), (-0.21, 0.135), (-0.06, 0.135), (-0.04, 0.152),
                (0.04, 0.152), (0.06, 0.135), (0.21, 0.135), (0.24, 0.08),
            ], [7, 0, 6, 7, 6, 0, 7], n=22, cap_ends=True)
            b.sphere(pc + tan_v * 0.28 + rad_v * 0.04, 0.125, 6, n_lon=20, n_lat=12)
            b.sphere(pc + tan_v * 0.28 - rad_v * 0.16, 0.105, 3, n_lon=18, n_lat=12)
            b.tube([pc - tan_v * 0.22, V((2.20 * cos(a), 2.20 * sin(a), 72.62))], 0.026, 9, n=10)

    # 5. MAJOR PROPELLANT FEED DUCTS (LH2 10-inch insulated vacuum duct + chilldown lines)
    #    Properly terminated into a bolted circular penetration boss embedded directly in the
    #    recessed aft LOX bulkhead dome (az = -168 deg -> cleanly between spheres, ZERO mid-air end!)
    a_lh2_f = radians(-168.0)
    p_pen = V((2.44 * cos(a_lh2_f), 2.44 * sin(a_lh2_f), 73.06))
    # Bolted dome penetration boss + cryogenic gimballed flange collar embedded into LOX dome
    b.lathe(p_pen, Z_AXIS, [
        (-0.28, 0.138), (-0.22, 0.195), (-0.16, 0.215), (-0.04, 0.215), (0.14, 0.235),
    ], [6, 7, 6, 0], n=24)
    lh2_feed = _hermite([
        p_pen + V((0.0, 0.0, 0.06)),
        V((2.44 * cos(a_lh2_f), 2.44 * sin(a_lh2_f), 72.76)),
        V((2.16 * cos(a_lh2_f), 2.16 * sin(a_lh2_f), 72.42)),
        V((1.48 * cos(radians(-170)), 1.48 * sin(radians(-170)), 71.75)),
        V((0.76 * cos(radians(-170)), 0.76 * sin(radians(-170)), 71.08)),
        V((0.56 * cos(radians(-170)), 0.56 * sin(radians(-170)), 70.94)),
    ], 6)
    b.tube(lh2_feed, 0.125, 8, n=22)
    # Restrained gold Kapton thermal cuffs & stainless clamp bands on LH2 duct
    for idx_c in (7, 14, 21):
        p = lh2_feed[idx_c]
        d = (lh2_feed[idx_c + 1] - lh2_feed[idx_c - 1]).normalized()
        b.lathe(p, d, [(-0.055, 0.128), (-0.045, 0.146), (0.045, 0.146), (0.055, 0.128)],
                [6, 10, 6], n=22)

    # Secondary chilldown / recirculation & braided telemetry harness bundles down the cone
    # Anchored cleanly INTO the recessed aft LOX dome (z=73.26) with circular bulkhead flanges (ZERO cut-off ends!)
    for a_deg, rad_p, mat_p in ((-110, 0.052, 6), (-50, 0.048, 8), (38, 0.056, 6), (112, 0.042, 9)):
        a = radians(a_deg)
        p_dome = V((2.76 * cos(a), 2.76 * sin(a), 73.12))
        b.lathe(p_dome, Z_AXIS, [(-0.08, rad_p * 1.15), (-0.04, rad_p * 1.65),
                                 (0.04, rad_p * 1.65), (0.12, rad_p * 1.35)], [7, 6, 0], n=18)
        pts = _hermite([
            V((2.76 * cos(a), 2.76 * sin(a), 73.26)),
            V((2.76 * cos(a), 2.76 * sin(a), 72.92)),
            V((2.22 * cos(a), 2.22 * sin(a), 72.52)),
            V((1.44 * cos(a), 1.44 * sin(a), 71.80)),
            V((0.78 * cos(a), 0.78 * sin(a), 71.06)),
        ], 5)
        b.tube(pts, rad_p, mat_p, n=18)

    # Circumferential braided electrical harnesses spanning across the stringers
    for zz, rr in ((71.78, cone_r(71.78) + 0.068), (72.34, cone_r(72.34) + 0.068)):
        ring = [V((rr * cos(tau * i / 72), rr * sin(tau * i / 72), zz)) for i in range(73)]
        b.tube(ring, 0.019, 9, n=10)

    b.finish(iv, 'STAGE_506.Open aft thrust bay')


# ---------------------------------------------------------------------------
# Pillar 4: S-IVB Tank Barrel, Skirts, IU, Conduits & 4-Nozzle APS Pods
# ---------------------------------------------------------------------------

def _upgrade_sivb_exterior(iv, pal):
    """Smooth continuous LH2 barrel with 7 weld seams & micro-waffle print-through,
    neutral satin-black IU + 24-connector umbilical plate + 120 deg splices,
    sleek systems tunnel raceways, and 4-nozzle APS pods."""
    # 1) Flatten the 5 fake raised barrel hoops (Strake.007..011 at z=75.98..80.90)
    #    and hide blocky ghost patches (Weld strap, Strap end, Spot repair) & fake "wall outlets"
    hide_names = (
        'STAGE_Trim.Weld strap', 'STAGE_Trim.Strap end', 'STAGE_Trim.Spot repair',
        'STAGE_Trim.Test plate', 'STAGE_Trim.Control plate seal',
        'STAGE_Trim.Plate locks', 'STAGE_Trim.Control caps', 'STAGE_Trim.Key slot',
    )
    for o in iv.children:
        if o.name.startswith(hide_names):
            o.hide_render = True
        elif o.name.startswith('STAGE_Strake.'):
            # Flatten only the 5 mid-barrel tank hoops (z between 75.5 and 81.5) to < 1 mm flush seam
            if o.type == 'MESH' and o.data.vertices:
                z_mid = sum(v.co.z for v in o.data.vertices[:16]) / min(16, len(o.data.vertices))
                if 75.5 < z_mid < 81.5:
                    if o.data.users > 1:
                        o.data = o.data.copy()
                    for v in o.data.vertices:
                        r = hypot(v.co.x, v.co.y)
                        if r > R_STAGE + 0.0010:
                            s = (R_STAGE + 0.0010) / r
                            v.co.x *= s
                            v.co.y *= s
                    o.data.update()
        elif o.name.startswith('STAGE_Studs'):
            # Slim oversized 34 mm "toy hex bolts" on the barrel/collar/IU flange courses
            if o.type == 'MESH' and o.data.vertices:
                if o.data.users > 1:
                    o.data = o.data.copy()
                for v in o.data.vertices:
                    r = hypot(v.co.x, v.co.y)
                    if r > R_STAGE + 0.002:
                        r_new = R_STAGE + 0.002 + (r - R_STAGE - 0.002) * 0.48
                        s = r_new / r
                        v.co.x *= s
                        v.co.y *= s
                o.data.update()

    # 2) Upgrade S-IVB Barrel Lacquer (STAGE_Trim.Barrel lacquer):
    #    Eliminate heavy banded spray contrast & 5 mm wavy ripple bump;
    #    inject authentic smooth aerospace satin-white + 7 longitudinal weld seams + 0.2 mm waffle print-through!
    m_bar = bpy.data.materials.get('STAGE_Trim.Barrel lacquer')
    if m_bar and m_bar.use_nodes:
        nt = m_bar.node_tree
        # Flatten the extreme SPRAY_BATCHES color ramp (0.738..0.885 -> subtle 0.87..0.90)
        for n in nt.nodes:
            if n.type == 'VALTORGB' and len(n.color_ramp.elements) >= 5:
                for idx_e, el in enumerate(n.color_ramp.elements):
                    v = 0.885 + (0.012 if idx_e % 2 == 0 else -0.010)
                    el.color = (v, v, v - 0.006, 1.0)
            elif n.type == 'BUMP' and n.inputs['Distance'].default_value > 0.002:
                # Cut excessive 5 mm press ripple that broke D.Dawn rim light into flame shapes!
                n.inputs['Distance'].default_value = 0.00055
                n.inputs['Strength'].default_value = 0.28
        # Inject subtle 7-panel longitudinal weld seams + micro orange-peel + 0.18 mm waffle normal
        g = Field(m_bar)
        bs = g.n.get('Principled BSDF')
        if bs:
            co = g.node('TexCoord').outputs['Object']
            sep = g.node('SeparateXYZ')
            g.set(sep.inputs[0], co)
            x, y, z = sep.outputs
            ang = g.math('ARCTAN2', y, x)

            # 7 machined barrel panels -> 7 crisp 35 mm longitudinal weld seams + +/-1.8% panel albedo shift
            pan_phase = g.mul(g.add(ang, pi), 7.0 / tau)
            pan_frac = g.math('FRACT', pan_phase)
            dist_seam = g.math('MINIMUM', pan_frac, g.math('SUBTRACT', 1.0, pan_frac))
            seam_mask = g.remap(dist_seam, 0.000, 0.011, 1.0, 0.0)
            pan_id = g.math('FLOOR', pan_phase)
            pan_shift = g.mad(g.math('SINE', g.mul(pan_id, 2.31)), 0.018, 0.995)

            # Fine 3 mm orange peel + subtle 0.18 mm waffle print-through (shows only in raking light!)
            waffle_a = g.math('ABSOLUTE', g.math('SINE', g.mul(ang, 108.0)))
            waffle_z = g.math('ABSOLUTE', g.math('SINE', g.mul(z, 19.5)))
            waffle_h = g.mul(waffle_a, waffle_z)
            peel = g.node('TexNoise')
            g.set(peel.inputs['Vector'], co)
            peel.inputs['Scale'].default_value = 55.0
            peel.inputs['Detail'].default_value = 4.0
            peel.inputs['Roughness'].default_value = 0.58

            # Clean aerospace satin-white base color (reduce murky cloudiness)
            base_in = g.src(bs.inputs['Base Color'])
            clean_white = g.rgb(base_in, (0.76, 0.75, 0.71, 1.0), 0.52)
            # Subtle per-panel variation & crisp faint darkened weld seams
            sc_pan = g.node('VectorMath')
            sc_pan.operation = 'SCALE'
            g.set(sc_pan.inputs[0], clean_white)
            g.set(sc_pan.inputs['Scale'], pan_shift)
            with_seam = g.rgb(sc_pan.outputs[0], (0.56, 0.55, 0.51, 1.0), g.mul(seam_mask, 0.34))
            g.set(bs.inputs['Base Color'], with_seam)

            # Controlled satin roughness (0.34..0.47, slightly rougher on weld seams)
            r_clean = g.mad(seam_mask, 0.12, g.remap(peel.outputs['Fac'], 0.20, 0.80, 0.34, 0.46))
            g.set(bs.inputs['Roughness'], r_clean)

            # Layered bump: subtle waffle print-through + fine weld bead + micro orange-peel
            b_waf = g.node('Bump')
            b_waf.inputs['Strength'].default_value = 0.22
            b_waf.inputs['Distance'].default_value = 0.00022
            g.set(b_waf.inputs['Height'], g.mad(waffle_h, 0.45, g.mad(seam_mask, 0.85, g.mul(peel.outputs['Fac'], 0.25))))
            prev_n = bs.inputs['Normal'].links[0].from_socket if bs.inputs['Normal'].is_linked else None
            if prev_n is not None:
                g.set(b_waf.inputs['Normal'], prev_n)
            g.set(bs.inputs['Normal'], b_waf.outputs['Normal'])

    # 3) Neutralize black roll band & Instrument Unit paint (zero navy/plastic cast!)
    for mname in ('STAGE_Trim.Roll lacquer', 'STAGE_Trim.Avionics lacquer',
                  'STAGE_Trim.Retouched black', 'STAGE_Trim.IU panel', 'STAGE_Trim.Black enamel'):
        mm = bpy.data.materials.get(mname)
        if not mm or not mm.use_nodes:
            continue
        bs = mm.node_tree.nodes.get('Principled BSDF')
        if not bs:
            continue
        for n in mm.node_tree.nodes:
            if n.type == 'VALTORGB':
                for el in n.color_ramp.elements:
                    # True neutral carbon-black aerospace thermal paint (no blue channel lift!)
                    v = max(0.011, min(0.024, (el.color[0] + el.color[1] + el.color[2]) / 3.0))
                    el.color = (v, v, v, 1.0)
        bs.inputs['Metallic'].default_value = 0.06
        if not bs.inputs['Roughness'].is_linked:
            bs.inputs['Roughness'].default_value = 0.46

    # 4) Build authentic S-IVB/IU exterior hardware (heterogeneous bare-metal umbilical plate,
    #    120-deg splices, flush systems tunnel, and upgraded conduit raceways)
    mats = [
        _pbr_metal('STAGE_506.BareAlumPlate', (0.76, 0.77, 0.75), 0.78, 0.30, 0.07, 46.0),        # 0: bright brushed bare aluminum umbilical plate
        _pbr_metal('STAGE_506.UmbilicalDark', (0.14, 0.14, 0.15), 0.65, 0.42, 0.08, 45.0),         # 1: dark anodized connector shells
        _pbr_metal('STAGE_506.GoldPin', (0.78, 0.62, 0.26), 0.90, 0.24, 0.06, 60.0),               # 2: gold/cadmium disconnect pins
        _pbr_metal('STAGE_506.WhiteTunnel', (0.75, 0.74, 0.70), 0.10, 0.40, 0.08, 32.0, 0.0004),   # 3: painted aluminum raceway fairing
        pal['titanium'],                                                                            # 4: splice straps / clamps / fasteners
    ]
    b = Builder(mats)

    # A) Bare-metal heterogeneous S-IVB/IU Umbilical Disconnect Plate at az=-115 deg, z=85.19 m
    #    (2 large fluid quick-disconnects, 1 rectangular ECS purge port, 3 medium multi-pin
    #    electrical plugs, 10 varied coax/telemetry couplings, and 4 corner guide pins!)
    a_umb = radians(-115.0)
    rm_u = Matrix.Rotation(a_umb, 3, 'Z')
    rad_u = V((cos(a_umb), sin(a_umb), 0.0))
    tan_u = V((-sin(a_umb), cos(a_umb), 0.0))
    c_umb = rad_u * (R_STAGE + 0.015) + V((0, 0, 85.19))
    b.box(c_umb - rad_u * 0.008, (0.020, 0.62, 0.44), rm_u, 1)
    b.box(c_umb + rad_u * 0.006, (0.016, 0.58, 0.40), rm_u, 0)
    # 2 large cryogenic/pneumatic fluid quick-disconnect couplings with machined bayonet collars
    for dy, dz in ((-0.175, 0.085), (-0.175, -0.075)):
        pt = c_umb + rad_u * 0.014 + tan_u * dy + V((0, 0, dz))
        b.lathe(pt, rad_u, [(0.0, 0.056), (0.012, 0.056), (0.018, 0.044),
                            (0.036, 0.042), (0.040, 0.030)], [4, 1, 0, 1], n=18, cap_ends=True)
    # Rectangular ECS air-conditioning purge flapper door (top-right bay)
    b.box(c_umb + rad_u * 0.022 + tan_u * 0.145 + V((0, 0, 0.088)), (0.024, 0.145, 0.095), rm_u, 4)
    b.box(c_umb + rad_u * 0.032 + tan_u * 0.145 + V((0, 0, 0.088)), (0.010, 0.118, 0.070), rm_u, 0)
    # 3 medium multi-pin circular umbilical electrical receptacles (center column)
    for dy, dz in ((-0.015, 0.095), (-0.015, 0.000), (-0.015, -0.095)):
        pt = c_umb + rad_u * 0.014 + tan_u * dy + V((0, 0, dz))
        b.lathe(pt, rad_u, [(0.0, 0.036), (0.010, 0.036), (0.016, 0.029), (0.028, 0.026)],
                [1, 4, 2], n=14, cap_ends=True)
    # 10 smaller asymmetric instrumentation / RF / ground-power quick disconnects (lower-right)
    small_ports = [
        (0.085, -0.025, 0.017, 1), (0.145, -0.025, 0.014, 2), (0.205, -0.025, 0.017, 4),
        (0.085, -0.082, 0.014, 2), (0.145, -0.082, 0.020, 1), (0.205, -0.082, 0.014, 0),
        (0.085, -0.132, 0.013, 4), (0.145, -0.132, 0.013, 1), (0.205, -0.132, 0.016, 2),
        (-0.095, 0.010, 0.016, 1),
    ]
    for dy, dz, rp, mp in small_ports:
        pt = c_umb + rad_u * 0.014 + tan_u * dy + V((0, 0, dz))
        b.lathe(pt, rad_u, [(0.0, rp * 1.18), (0.010, rp * 1.12), (0.022, rp * 0.88)],
                [4, mp], n=10, cap_ends=True)
    # Corner alignment guide pins
    for sy in (-0.255, 0.255):
        for sz in (-0.165, 0.165):
            pt = c_umb + rad_u * 0.014 + tan_u * sy + V((0, 0, sz))
            b.lathe(pt, rad_u, [(0.0, 0.014), (0.032, 0.011), (0.042, 0.004)], 0, n=10, cap_ends=True)

    # Secondary forward-skirt pneumatic/vent disconnect panel at az=-44 deg, z=83.94 m
    a_v = radians(-44.0)
    rm_v = Matrix.Rotation(a_v, 3, 'Z')
    rad_v = V((cos(a_v), sin(a_v), 0.0))
    tan_v = V((-sin(a_v), cos(a_v), 0.0))
    c_v = rad_v * (R_STAGE + 0.016) + V((0, 0, 83.94))
    b.box(c_v, (0.022, 0.34, 0.30), rm_v, 1)
    b.box(c_v + rad_v * 0.008, (0.016, 0.30, 0.26), rm_v, 0)
    for r_i in range(3):
        for c_i in range(3):
            pt = c_v + rad_v * 0.016 + tan_v * ((c_i - 1) * 0.078) + V((0, 0, (r_i - 1) * 0.068))
            b.lathe(pt, rad_v, [(0.0, 0.020), (0.016, 0.017)], 4 if (r_i + c_i) % 2 else 1, n=12, cap_ends=True)

    # B) Three 120-degree vertical IU structural splice straps (z = 84.78..85.70)
    for deg in (-150.0, -30.0, 90.0):
        a = radians(deg)
        rm = Matrix.Rotation(a, 3, 'Z')
        rad = V((cos(a), sin(a), 0.0))
        b.box(rad * (R_STAGE + 0.012) + V((0, 0, 85.24)), (0.016, 0.145, 0.90), rm, 4)
        for kz in range(8):
            zz = 84.84 + kz * 0.114
            for sy in (-0.048, 0.048):
                pt = rad * (R_STAGE + 0.020) + V((-sin(a) * sy, cos(a) * sy, zz))
                b.lathe(pt, rad, [(0.0, 0.007), (0.005, 0.006)], 0, n=6, cap_ends=True, smooth=False)

    # C) Sleek aerodynamic external Systems & LH2 Vent Tunnel Raceway on the camera-visible
    #    -Y side (az = -74 deg, z = 72.76..84.72 m), seated deeply flush (-0.024 m) into R_STAGE
    #    so it NEVER looks detached on shadow-side views like D.S2!
    a_tun = radians(-74.0)
    rad_t = V((cos(a_tun), sin(a_tun), 0.0))
    tan_t = V((-sin(a_tun), cos(a_tun), 0.0))
    sec = [(-0.145, -0.024), (-0.122, 0.022), (-0.072, 0.078),
           (0.072, 0.078), (0.122, 0.022), (0.145, -0.024)]
    z_stations = [
        (72.78, 0.18), (72.96, 0.65), (73.18, 1.00), (74.60, 1.00),
        (76.40, 1.00), (78.20, 1.00), (80.00, 1.00), (81.94, 1.00),
        (83.40, 1.00), (84.42, 0.95), (84.62, 0.55), (84.74, 0.16),
    ]
    tun_rows = []
    for zz, sc_t in z_stations:
        tun_rows.append([rad_t * (R_STAGE + h * sc_t) + tan_t * (y * (0.55 + 0.45 * sc_t)) + V((0, 0, zz))
                         for y, h in sec])
    # White over white barrel/skirts, dark charcoal over black roll band (z > 83.40)
    tun_mats = [3, 3, 3, 3, 3, 3, 3, 3, 1, 1, 1]
    b.strip(tun_rows, tun_mats, closed=False, smooth=False)
    # Bolted circumferential splice bands & mounting clips every ~1.2 m along the raceway
    for zz in (73.40, 74.61, 75.98, 77.21, 78.44, 79.67, 80.90, 81.96, 83.41):
        band_rows = []
        for dz in (-0.032, -0.024, 0.024, 0.032):
            e_sc = 1.0 if abs(dz) < 0.028 else 0.94
            band_rows.append([rad_t * (R_STAGE + (h + 0.009) * e_sc) + tan_t * (y * 1.04) + V((0, 0, zz + dz))
                              for y, h in sec])
        b.strip(band_rows, [4, 0, 4], closed=False, smooth=False)

    # Upgrade the two existing Conduit fairings (smooth out 12-vert boxy prism AND hide
    # legacy oversized r=3.48 Splice / Quarter-turn / Shim clips that floated outside the
    # sleeker fairing and broke the raking sunrise highlight on D.Dawn!)
    for o in iv.children:
        if role(o, 'Conduit'):
            for ch in o.children:
                if ch.type == 'MESH' and (
                    role(ch, 'Fairing') or ch.name.startswith(('STAGE_Splice', 'STAGE_Trim.Quarter turn', 'STAGE_Trim.Shim'))
                ):
                    ch.hide_render = True
            # Build sleek replacement aerodynamic conduit + fitted flush splice straps under Conduit empty
            cb = Builder([mats[3], mats[0], mats[4]])
            c_rows = []
            for zz, sc_t in ((72.80, 0.2), (73.12, 1.0), (83.30, 1.0), (83.75, 0.2)):
                c_rows.append([(h * sc_t * 1.45, y * (0.6 + 0.4 * sc_t), zz) for y, h in sec])
            cb.strip(c_rows, 0, closed=False, smooth=False)
            for zz in (73.71, 75.51, 77.31, 79.11, 80.91, 82.71):
                s_rows = []
                for dz in (-0.022, -0.016, 0.016, 0.022):
                    e_sc = 1.0 if abs(dz) < 0.019 else 0.95
                    s_rows.append([((h * 1.45 + 0.008) * e_sc, y * 1.03, zz + dz) for y, h in sec])
                cb.strip(s_rows, [2, 1, 2], closed=False, smooth=False)
            cb.finish(o, 'STAGE_506.Conduit fairing')
        elif o.type == 'MESH' and o.name.startswith(('STAGE_Splice', 'STAGE_Trim.Quarter turn', 'STAGE_Trim.Shim')):
            o.hide_render = True

    b.finish(iv, 'STAGE_506.Exterior IU and tunnel')

    # 5) Upgrade S-IVB APS Pods: add authentic 4th radially-outward 150-lbf pitch thruster,
    #    crisp machined nozzle bells, dark throats & subtle hypergolic scorch bezels!
    #    Note: Material names intentionally omit 'Enamel'/'Seal coat'/'Stringers' so
    #    azimuth.restyle_sivb_aps() leaves our precision nozzle hardware untouched!
    aps_mats = [
        _pbr_metal('STAGE_506.APSNozzle', (0.36, 0.31, 0.26), 0.84, 0.36, 0.08, 45.0,
                   heat_rgb=(0.28, 0.19, 0.14), heat_mix=0.45),  # 0: heat-tinted columbium/alloy thruster bell
        _pbr_metal('STAGE_506.APSCavity', (0.012, 0.012, 0.013), 0.25, 0.65, 0.06, 30.0),  # 1: deep dark carbon throat
        _pbr_metal('STAGE_506.APSBezel', (0.48, 0.49, 0.47), 0.85, 0.34, 0.08, 50.0),      # 2: machined titanium bezel
        _pbr_metal('STAGE_506.APSScorch', (0.24, 0.20, 0.17), 0.58, 0.52, 0.10, 35.0),     # 3: hypergolic scorch halo
    ]
    pods = [o for o in iv.children if role(o, 'Auxiliary unit')]
    for idx_p, pod in enumerate(pods):
        pb = Builder(aps_mats)
        # 4th thruster: radially outward (+X in pod local coords!) 150-lbf pitch control motor
        # Pod local frame: +X radially outward (shroud crown at x=0.535), Y tangential, +Z forward
        p_out = V((0.525, 0.0, -0.095))
        ax_out = V((1.0, 0.0, 0.0))
        # Recessed scorch pad & bolted bezel ring on outboard face of APS pod
        pb.lathe(p_out, ax_out, [(0.005, 0.185), (0.014, 0.175), (0.022, 0.142), (0.024, 0.102)],
                 [3, 2, 2], n=28)
        # Crisp bell nozzle extending outward (+X) with dark inner throat bore
        pb.lathe(p_out + V((0.022, 0.0, 0.0)), ax_out, [
            (0.00, 0.062), (0.035, 0.076), (0.088, 0.104), (0.105, 0.106),
            (0.106, 0.098), (0.092, 0.092), (0.015, 0.044), (0.00, 0.002),
        ], [0, 0, 0, 2, 1, 1, 1], n=28)
        # Bezel bolts (8 perimeter fasteners)
        for kb in range(8):
            ak = tau * kb / 8.0
            bp = p_out + V((0.022, 0.148 * cos(ak), 0.148 * sin(ak)))
            pb.lathe(bp, ax_out, [(0.0, 0.008), (0.007, 0.007)], 2, n=6, cap_ends=True, smooth=False)

        # Crisp tapered aerodynamic aft shroud skirt around the aft settling/ullage nozzle
        # so end-on views (D.Ignition, D.S1) read as Douglas aerospace hardware, not a CCTV lens!
        pb.lathe(V((0.252, 0.0, -0.925)), V((0, 0, -1)), [
            (0.00, 0.215), (0.04, 0.195), (0.09, 0.158), (0.11, 0.142),
            (0.115, 0.118), (0.02, 0.118),
        ], [2, 3, 2, 0, 1], n=28)

        # Panel seam ribs & rivet bands along the pod flanks
        for dz_s in (-0.58, 0.36):
            pb.box(V((0.26, 0.0, dz_s)), (0.52, 0.79, 0.014), Matrix.Identity(3), 2)

        pb.finish(pod, f'STAGE_506.APS fourth nozzle and trim {idx_p + 1}')


# ---------------------------------------------------------------------------
# Pillar 5: SLA Petals, Collar & Populated IU/SLA Interior Bay (D.S2..D.S6)
# ---------------------------------------------------------------------------

def upgrade_sla(key, scene):
    """Upgrade SLA petals interior/edges & populate the IU/SLA cavity (D.S2..D.S6).
    Called from adapter.fit() AFTER collar() and panels() so all geometry sits on
    exact tapered stations (RH=2.976 m) with strict LM extraction bore clearance!
    """
    if not key.startswith('D.'):
        return
    iv = next((o for o in scene.objects if role(o, 'SIVB.Datum')), None)
    if iv is None:
        return

    # 1) Lighten SLA interior liner (MOUNTS_SLA.Inner web) from dead charcoal #43403D
    #    to authentic primed light olive-silver aluminum so sunlight bounces inside D.S6!
    m_liner = bpy.data.materials.get('MOUNTS_SLA.Inner web')
    if m_liner and m_liner.use_nodes:
        bs = m_liner.node_tree.nodes.get('Principled BSDF')
        if bs:
            bs.inputs['Base Color'].default_value = (0.24, 0.245, 0.225, 1.0)
            bs.inputs['Metallic'].default_value = 0.46
            bs.inputs['Roughness'].default_value = 0.44

    # 2) Lighten SLA petal inner skins (PANELS_Finish.Alclad 1..4) from brown cardboard
    #    to authentic NASA AS11-36-5313 pale neutral warm-silver honeycomb liner!
    for i in range(1, 5):
        mp = bpy.data.materials.get(f'PANELS_Finish.Alclad {i}')
        if not mp or not mp.use_nodes:
            continue
        bs = mp.node_tree.nodes.get('Principled BSDF')
        if bs:
            bs.inputs['Metallic'].default_value = 0.36
        for n in mp.node_tree.nodes:
            if n.type == 'VECT_MATH' and n.label == 'Finish tint':
                n.inputs[0].default_value = (0.64, 0.63, 0.60)
            elif n.type == 'MIX_RGB' and n.label == 'Return residue':
                # Lift dark brown edge stain to subtle pale warm primer trace
                n.inputs[2].default_value = (0.82, 0.80, 0.77, 1.0)

    # Enhance charred MDF separation cut edge contrast along petal honeycomb closeouts
    # and crisp bright machined shear-closeout rims so 44 mm sandwich thickness pops!
    m_hc = bpy.data.materials.get('PANELS_Finish.Honeycomb')
    if m_hc and m_hc.use_nodes:
        bs = m_hc.node_tree.nodes.get('Principled BSDF')
        if bs:
            bs.inputs['Base Color'].default_value = (0.022, 0.020, 0.019, 1.0)
            bs.inputs['Roughness'].default_value = 0.68
    for m_rim in ('PANELS_Finish.Shear', 'PANELS_Finish.Rolled bead', 'PANELS_Finish.Bare shear foil'):
        mr = bpy.data.materials.get(m_rim)
        if mr and mr.use_nodes:
            bs = mr.node_tree.nodes.get('Principled BSDF')
            if bs:
                bs.inputs['Base Color'].default_value = (0.78, 0.76, 0.70, 1.0)
                bs.inputs['Metallic'].default_value = 0.84
                bs.inputs['Roughness'].default_value = 0.26

    # Refine SLA exterior white paint (MOUNTS_Enamel & PANELS_Finish.Porcelain topcoat)
    for mname in ('MOUNTS_Enamel', 'PANELS_Finish.Porcelain topcoat', 'PANELS_Finish.Fairing lacquer'):
        mm = bpy.data.materials.get(mname)
        if not mm or not mm.use_nodes:
            continue
        bs = mm.node_tree.nodes.get('Principled BSDF')
        if bs and not bs.inputs['Roughness'].is_linked:
            bs.inputs['Roughness'].default_value = 0.38

    # 3) Populate the IU / SLA Interior Bay ONLY on transposition shots (D.S2..D.S6)
    #    where the open cavity is visible! Keep all geometry strictly:
    #      - Forward LH2 dome: z <= 84.33 m (strictly below LM floor = 84.3495 m!)
    #      - IU interior coldplates & avionics: z in [84.48, 85.62], r >= 3.04 m (strictly outside LM sweep r <= 2.945!)
    #      - SLA structural ring frames & looms: z in [85.85, 87.55], clinging to tapered inner wall
    #        (r >= radius(z) - 0.11 m >= 2.96 m, strictly clear of LM extraction!)
    if key in ('D.S1', 'D.Cover', 'D.Port', 'D.Stage', 'D.Aft', 'D.Parking', 'D.Ignition', 'D.Dawn'):
        return

    # Hide flat blank IU floor disc so our authentic curved forward LH2 tank dome shines in D.S6!
    iu_floor = next((o for o in iv.children if o.name == 'STAGE_IU floor'), None)
    if iu_floor is not None:
        iu_floor.hide_render = True

    from adapter import radius as sla_radius, IU as Z_IU, HINGE as Z_HINGE

    bay_mats = [
        _pbr_metal('MOUNTS_506.DomeGold', (0.74, 0.64, 0.45), 0.46, 0.42, 0.09, 24.0, 0.0008, 0.50),    # 0: warm anodized/insulated LH2 fwd dome
        _pbr_metal('MOUNTS_506.Coldplate', (0.72, 0.73, 0.70), 0.80, 0.32, 0.07, 42.0, 0.0004, 0.40),   # 1: brushed aluminum IBM IU coldplates
        _pbr_metal('MOUNTS_506.Avionics', (0.16, 0.18, 0.19), 0.52, 0.42, 0.08, 36.0, 0.0005, 0.45),    # 2: dark grey/olive avionics boxes (LVDC/ST-124M)
        _pbr_metal('MOUNTS_506.SilverBox', (0.56, 0.57, 0.55), 0.78, 0.34, 0.08, 48.0),                 # 3: bright telemetry/guidance enclosures
        _pbr_metal('MOUNTS_506.RingFrame', (0.42, 0.44, 0.40), 0.72, 0.40, 0.08, 35.0, 0.0005, 0.46),   # 4: SLA interior machined Z-ring frames
        _pbr_metal('MOUNTS_506.GoldLoom', (0.72, 0.55, 0.24), 0.45, 0.48, 0.09, 95.0, 0.0009, 0.60),    # 5: amber Kapton-wrapped wiring looms
        _pbr_metal('MOUNTS_506.CoolantTube', (0.76, 0.77, 0.75), 0.92, 0.24, 0.06, 65.0),               # 6: stainless IU methanol-water coolant tubing
    ]
    b = Builder(bay_mats)

    # A) Curved Forward LH2 Tank Bulkhead Dome (strictly z <= 84.32 m < LM floor 84.3495 m!)
    dome_prof = []
    for k in range(15):
        u = k / 14.0
        rr = 0.04 + u * (3.24 - 0.04)
        # Gentle ellipsoidal crown peaking at z = 84.31 m in center, dropping to z = 83.42 m at perimeter
        zz = 83.42 + 0.89 * sqrt(max(0.0, 1.0 - (rr / 3.28) ** 2))
        dome_prof.append((zz, rr))
    b.lathe((0, 0, 0), Z_AXIS, dome_prof, [0] * 14, n=72, smooth=True)
    # Central circular LH2 tank access manhole cover + bolt ring at apex (z = 84.31)
    b.lathe((0, 0, 84.30), Z_AXIS, [(0.0, 0.46), (0.018, 0.44), (0.022, 0.38), (0.024, 0.01)],
            [4, 1, 1], n=36, smooth=True)
    # 12 radial welded gore seams on the exposed forward LH2 dome
    for j in range(12):
        a = tau * j / 12.0
        pts = [V((rr * cos(a), rr * sin(a), 83.43 + 0.89 * sqrt(max(0.0, 1.0 - (rr / 3.28) ** 2))))
               for rr in np.linspace(0.46, 3.20, 10)]
        b.tube(pts, 0.014, 4, n=8)

    # B) 16 IBM / MSFC Instrument Unit Interior Coldplates & Avionics Modules
    #    Mounted around inner IU ring (z = 84.52..85.58 m, r = 3.06..3.25 m -> strictly > 2.945 m!)
    n_cp = 16
    rng = random.Random(50611)
    for j in range(n_cp):
        a = tau * (j + 0.5) / n_cp
        rm = Matrix.Rotation(a, 3, 'Z')
        rad = V((cos(a), sin(a), 0.0))
        tan = V((-sin(a), cos(a), 0.0))
        # Brushed aluminum thermal coldplate (0.72 m wide x 0.62 m tall) mounted to inner IU wall
        cp_c = rad * 3.225 + V((0, 0, 85.08))
        b.box(cp_c, (0.028, 0.72, 0.64), rm, 1)
        # 2-3 varied avionics boxes (LVDC, LVDA, ST-124M IMU, power/telemetry) on each coldplate
        # Radial depth <= 0.14 m -> inner face at r >= 3.07 m (strictly clear of r <= 2.945 m!)
        n_boxes = 2 if j % 3 == 0 else 3
        for kb in range(n_boxes):
            u_b = (kb + 0.5) / n_boxes - 0.5
            bw = 0.24 if n_boxes == 2 else 0.18
            bh = rng.uniform(0.24, 0.44)
            bd = rng.uniform(0.08, 0.125)
            dz = rng.uniform(-0.07, 0.07)
            bx_c = rad * (3.205 - bd * 0.5) + tan * (u_b * 0.58) + V((0, 0, 85.08 + dz))
            b.box(bx_c, (bd, bw, bh), rm, 2 if (j + kb) % 2 == 0 else 3)

    # Twin circumferential stainless IU coolant manifolds & amber Kapton electrical harness trunks
    for zz, rr, r_tube, mat_id in (
        (84.66, 3.16, 0.022, 6),
        (85.48, 3.16, 0.022, 6),
        (84.74, 3.13, 0.026, 5),
        (85.40, 3.13, 0.026, 5),
    ):
        ring = [V((rr * cos(tau * i / 80), rr * sin(tau * i / 80), zz)) for i in range(81)]
        b.tube(ring, r_tube, mat_id, n=10)

    # C) Crisp SLA Interior Circumferential Ring Frames & Wire Harnesses
    #    Positioned along tapered inner wall (z = 85.95..87.40), keeping r >= 2.96 m!
    for zz in (86.02, 86.62, 87.22):
        r_wall = sla_radius(zz) - 0.046  # inner face of SLA honeycomb wall
        r_in = max(2.965, r_wall - 0.055)
        if r_in < r_wall - 0.015:
            b.lathe((0, 0, zz), Z_AXIS, [
                (-0.028, r_wall), (-0.024, r_in), (0.024, r_in), (0.028, r_wall),
            ], [4, 1, 4], n=88)
            # Braided umbilical/pyro harness tucked right under each ring frame
            r_h = max(2.975, r_in + 0.018)
            h_ring = [V((r_h * cos(tau * i / 80), r_h * sin(tau * i / 80), zz - 0.044)) for i in range(81)]
            b.tube(h_ring, 0.016, 5, n=8)

    b.finish(iv, 'MOUNTS_506.IU coldplates and SLA bay detail')


# ---------------------------------------------------------------------------
# Entry Points Called from saturn.py, adapter.py, and boost.py
# ---------------------------------------------------------------------------

def upgrade_stage_and_j2(key, scene):
    """Main entry point called from saturn.third_stage() for Act D shots."""
    if not key.startswith('D.'):
        return
    iv = next((o for o in scene.objects if role(o, 'SIVB.Datum')), None)
    if iv is None:
        return
    pal = _make_j2_palette()
    j2 = next((o for o in scene.objects if o.name == 'JET_J2.1'), None)
    if j2 is not None:
        _upgrade_j2_wall_and_throat(j2, pal)
        _build_j2_hardware(j2, pal)
        _upgrade_j2_plume(key, j2)
    _build_sivb_aft_bay(iv, pal)
    _upgrade_sivb_exterior(iv, pal)
    print('SIVB_DOC_V3', key, 'J-2 manifolds+powerhead+plume, open aft bay, smooth barrel+IU+4-nozzle APS', flush=True)


def tune_aft_plume(key, scene):
    """Harmonize D.Aft's boost.py free expansion cloud with our 19 m J-2 plume."""
    free = scene.objects.get('S-IVB · free expansion')
    if free is not None and key == 'D.Aft':
        # Our 19 m LIFE_Free.J2.ExpansionFan handles the full expansion smoothly with zero 5.6 m cutoff;
        # hide the redundant short 5.65 m blue fog ball in D.Aft!
        free.hide_render = True
