"""LM-5 RCS plume deflectors, support struts, and quad-collar consistency.

Fixes the inside-out / outboard-offset deflector geometry inherited from
kit/shared.py across Acts D, F, G, I, and J at render time (no .blend rebake).

References:
- NASA Apollo 11 Mission Report Fig. 13(a) & TM-9 Fig. 15 (47 deg circular-cone
  frustum, 10 deg center-generator outward cant, black Inconel plume face,
  crinkled nickel foil backing, 6 inboard struts with 4 converging to lower center).
- AS11-40-5922 (right-aft corner concave dark outer face with vertical oil-canning
  ripples, U-shaped sagging lower lip with bottom & side rivets, gold-wrapped strut
  foot fittings), AS11-40-5924 (inboard support struts), AS11-44-6574.
"""
import math
from math import sin, cos, radians, pi
import bpy
from mathutils import Vector as V
from saturn import form, mesh

# Verified frustum dimensions (metres) in Deflector local frame W:
# +X radially outward, +Y tangential, +Z up; W.z = 3.270 m.
H = 1.133              # vertical height -> 1.150 m slant at 10 deg cant
CANT = radians(10.0)
T = math.tan(CANT)     # 0.176327
X_TOP = -0.100         # upper center-generator x inboard of thrust axis
GAP = 0.030            # clearance below downward nozzle exit plane
HALF_ARC = radians(23.5)  # 47 deg total arc
R0 = 0.776             # lower radius -> 0.619 m chord
DR = 0.294             # radial taper -> 0.443 m top radius, 0.353 m chord
LIP_SAG = 0.029        # corners lift +29 mm above center at bottom lip (cone cut square to axis)
BACK_OFF = 0.010       # nickel foil inboard offset along inward normal
R_LOW = 0.0105         # lower support tube radius
R_UP = 0.0095          # upper support tube radius
NOZZLE_EXIT_DROP = 0.305   # quad center to downward nozzle exit (0.083 + 0.222)

# Bay-parented legacy deflector parts in J.* (not children of Deflector empty)
_ORPHAN_PREFIXES = (
    'DESCENT_Plume guard toe',
    'DESCENT_Guard ear',
    'DESCENT_Deflector support',
    'DESCENT_Deflector hard point',
)


def _oilcan_off(v_frac, u, phase):
    """Subtle thin-sheet vertical oil-canning ripples (<= 2.2 mm, 0.11-0.15 m
    tangential pitch) matching AS11-40-5922, fading smoothly to 0 at margins.
    """
    fade = (sin(pi * max(0.0, min(1.0, v_frac))) ** 0.75) * (sin(pi * 0.5 * (u + 1.0)) ** 1.1)
    # Mostly vertical ribs with gentle diagonal thermal buckling
    w1 = sin(10.5 * u + 1.4 * v_frac + phase)
    w2 = 0.55 * sin(18.0 * u - 2.6 * v_frac + 1.7 * phase)
    w3 = 0.35 * cos(7.0 * v_frac + 4.5 * u - 0.8 * phase)
    return 0.00145 * fade * (w1 + w2 + w3)


def _nickel_crinkle(v_frac, u, phase):
    """Sharper multi-scale foil creases (10-18 deg facet tilt, <= 4.2 mm deep,
    strictly <= 0 inboard) so the nickel backing visibly reads as crinkled foil
    even under harsh orbital lighting in G.S1.
    """
    fade = (sin(pi * max(0.0, min(1.0, v_frac))) ** 0.6) * (sin(pi * 0.5 * (u + 1.0)) ** 0.7)
    # Triangular/ridge creases give sharp 12-18 deg facet breaks without excessive depth
    c1 = abs(sin(13.0 * u + 8.5 * v_frac + phase))
    c2 = abs(sin(21.0 * u - 14.0 * v_frac + 1.3 * phase))
    c3 = abs(cos(9.5 * u - 19.0 * v_frac + 2.1 * phase))
    ridge = 0.50 * c1 + 0.32 * c2 + 0.18 * c3
    return -0.0040 * fade * ridge


def _frustum_pt(h, a, z_bot, off=0.0):
    """Point and outward (plume-facing) unit normal on the 47 deg frustum with
    an authentic U-shaped lower lip (+29 mm corner lift vs center, fading to 0 at top).
    off > 0 moves outward (+n); off < 0 moves inboard (-n, toward LM).
    """
    r = R0 - DR * h
    ca, sa = cos(a), sin(a)
    px = X_TOP + T * (H - h) + r * (1.0 - ca)
    py = r * sa
    # Square-cut lower lip lifts corners +LIP_SAG above center while keeping top lip level
    lip_u = (1.0 - ca) / (1.0 - cos(HALF_ARC))
    v_frac = h / H
    pz = z_bot + h + LIP_SAG * (1.0 - v_frac) * lip_u
    # Outward normal of the base cone frustum (facing +X / +Z toward the downward plume)
    tx, ty = sa, ca
    hx, hy, hz = -T - DR * (1.0 - ca), -DR * sa, 1.0
    nx = ty * hz
    ny = -tx * hz
    nz = tx * hy - ty * hx
    inv = 1.0 / math.sqrt(nx * nx + ny * ny + nz * nz)
    nx, ny, nz = nx * inv, ny * inv, nz * inv
    return V((px + off * nx, py + off * ny, pz + off * nz)), V((nx, ny, nz))


def _materials():
    """Physically calibrated Pyromark/Inconel, crinkled nickel, dark hem, struts,
    rivets, and gold Kapton strut-foot collars matching AS11-40-5922 across D/F/G/I/J.
    """
    # Calibrated against Bay 6 carbon cloth in J.S6 (exp=+2.16) & AS11-40-5922:
    # low specular IOR level keeps the lit half dark charcoal even at grazing angles.
    inconel = form('DEF_InconelBlack', (0.0052, 0.0056, 0.0068), 0.10, 0.58, 0.0028, 18.0, 0.40)
    bs_i = inconel.node_tree.nodes.get('Principled BSDF')
    if bs_i and 'Specular IOR Level' in bs_i.inputs:
        bs_i.inputs['Specular IOR Level'].default_value = 0.11
    bump_i = next((n for n in inconel.node_tree.nodes if n.type == 'BUMP'), None)
    if bump_i:
        bump_i.inputs['Strength'].default_value = 0.85

    # Crinkled metallic nickel foil backing (darkened to 0.36 so G.S1 retains full facet detail)
    nickel = form('DEF_NickelBack', (0.36, 0.34, 0.31), 0.88, 0.28, 0.0032, 30.0, 0.36)
    bump_n = next((n for n in nickel.node_tree.nodes if n.type == 'BUMP'), None)
    if bump_n:
        bump_n.inputs['Strength'].default_value = 0.88

    hem = form('DEF_EdgeHem', (0.014, 0.015, 0.018), 0.35, 0.48, 0.0003, 110.0, 0.20)
    bs_h = hem.node_tree.nodes.get('Principled BSDF')
    if bs_h and 'Specular IOR Level' in bs_h.inputs:
        bs_h.inputs['Specular IOR Level'].default_value = 0.18

    strut = form('DEF_StrutAlloy', (0.36, 0.35, 0.33), 0.82, 0.34, 0.00018, 120.0, 0.16)
    rivet = form('DEF_RivetAlloy', (0.52, 0.50, 0.47), 0.84, 0.30, 0.00012, 160.0, 0.14)
    kapton = form('DEF_FootKapton', (0.62, 0.36, 0.06), 0.90, 0.24, 0.0018, 45.0, 0.30)
    return [inconel, nickel, hem, strut, rivet, kapton]


def _tube_mesh(verts, faces, ids, pts, r, mat_idx, segs=10):
    """Append a smooth cylindrical tube along polyline pts."""
    if len(pts) < 2:
        return
    rings = []
    for i, p in enumerate(pts):
        if i == 0:
            t = (pts[1] - pts[0]).normalized()
        elif i == len(pts) - 1:
            t = (pts[-1] - pts[-2]).normalized()
        else:
            t = (pts[i + 1] - pts[i - 1]).normalized()
        u = t.orthogonal().normalized() * r
        v = t.cross(u)
        base = len(verts)
        for k in range(segs):
            th = 2.0 * pi * k / segs
            q = p + u * cos(th) + v * sin(th)
            verts.append((q.x, q.y, q.z))
        rings.append(base)
    for r0, r1 in zip(rings, rings[1:]):
        for k in range(segs):
            k1 = (k + 1) % segs
            faces.append((r0 + k, r0 + k1, r1 + k1, r1 + k))
            ids.append(mat_idx)
    faces.append(tuple(rings[0] + k for k in range(segs - 1, -1, -1)))
    ids.append(mat_idx)
    faces.append(tuple(rings[-1] + k for k in range(segs)))
    ids.append(mat_idx)


def _find_deflectors(scene):
    defs = [
        o for o in scene.objects
        if o.type == 'EMPTY' and (
            o.name.endswith('.Deflector') or '.Deflector.' in o.name
            or o.name.endswith('_Deflector') or '_Deflector.' in o.name
        )
    ]
    return sorted(defs, key=lambda o: o.name)


def _find_quads(scene):
    return [
        o for o in scene.objects
        if o.type == 'EMPTY' and 'RCS quad' in o.name
    ]


def _extract_anchors(deflector):
    """Return exterior descent-stage corner-bay strut pickup points in Deflector
    local coords W. Places all 6 pickups squarely on the exterior diagonal bay
    shoulder (bay wall sits at x = -0.194 m; ascent cheek/chin/cowl stay inboard
    of x = -0.170 m for z >= +0.135 m).
    """
    up = [V((-0.165, -0.52, -0.01)), V((-0.165, +0.52, -0.01))]
    low = [
        V((-0.195, -0.57, -0.25)), V((-0.195, -0.49, -0.06)),
        V((-0.195, +0.49, -0.06)), V((-0.195, +0.57, -0.25)),
    ]
    return up, low


def _build_one(deflector, idx, z_quad, mats):
    """Hide old inverted children and build corrected deflector + 6 struts."""
    for ch in list(deflector.children):
        if ch.get('deflector_role'):
            continue
        for ob in (ch, *ch.children_recursive):
            ob.hide_render = True
            ob.hide_viewport = True

    z_top = (z_quad - deflector.location.z) - NOZZLE_EXIT_DROP - GAP
    z_bot = z_top - H
    up_anchors, low_anchors = _extract_anchors(deflector)

    # Finer 64x48 grid holds real 2 mm vertical Inconel oil-canning and sharp nickel foil creases
    nh, na = 64, 48
    stride = na + 1
    phase = idx * 1.91 + 0.4

    # 1. Black Inconel outer concave face with subtle vertical oil-canning relief
    bv, bf, bi = [], [], []
    for ih in range(nh + 1):
        v_frac = ih / nh
        h = H * v_frac
        for ia in range(na + 1):
            u = -1.0 + 2.0 * ia / na
            a = u * HALF_ARC
            p, _ = _frustum_pt(h, a, z_bot, off=_oilcan_off(v_frac, u, phase))
            bv.append((p.x, p.y, p.z))
    for ih in range(nh):
        for ia in range(na):
            k = ih * stride + ia
            bf.append((k, k + 1, k + stride + 1, k + stride))
            bi.append(0)
    ob_black = mesh(deflector, f'LM5_Deflector_Inconel_{idx}', bv, bf, mats, bi, smooth=True)
    ob_black['deflector_role'] = 'black'
    ob_black['deflector_idx'] = idx

    # 2. Crinkled Nickel foil backing (inboard side, offset -BACK_OFF + sharp creases <= 0)
    nv, nf, ni = [], [], []
    for ih in range(nh + 1):
        v_frac = ih / nh
        h = H * v_frac
        for ia in range(na + 1):
            u = -1.0 + 2.0 * ia / na
            a = u * HALF_ARC
            crinkle = _nickel_crinkle(v_frac, u, phase)
            p, _ = _frustum_pt(h, a, z_bot, off=-BACK_OFF + crinkle)
            nv.append((p.x, p.y, p.z))
    for ih in range(nh):
        for ia in range(na):
            k = ih * stride + ia
            nf.append((k, k + stride, k + stride + 1, k + 1))
            ni.append(1)
    # Flat-ish micro-facet shading on high-res creased foil gives crisp metallic glints
    ob_foil = mesh(deflector, f'LM5_Deflector_Nickel_{idx}', nv, nf, mats, ni, smooth=False)
    ob_foil['deflector_role'] = 'nickel'
    ob_foil['deflector_idx'] = idx

    # 3. Rolled dark Inconel edge binding (wrapped at off=-0.005), inboard alloy spine rib,
    # and silver rivets along both side vertical margins + curved lower U-lip (AS11-40-5922).
    tv, tf, ti = [], [], []
    for sign in (-1.0, 1.0):
        pts = [_frustum_pt(H * k / 24, sign * HALF_ARC, z_bot, off=-0.005)[0] for k in range(25)]
        _tube_mesh(tv, tf, ti, pts, 0.0068, 2, segs=10)
    for h_end in (0.0, H):
        pts = [_frustum_pt(h_end, (-1.0 + 2.0 * k / 20) * HALF_ARC, z_bot, off=-0.005)[0] for k in range(21)]
        _tube_mesh(tv, tf, ti, pts, 0.0065, 2, segs=10)
    spine = [_frustum_pt(H * k / 18, 0.0, z_bot, off=-0.019)[0] for k in range(19)]
    _tube_mesh(tv, tf, ti, spine, 0.0085, 3, segs=8)
    # Side margin rivets (25 per vertical edge)
    for sign in (-1.0, 1.0):
        a_riv = sign * (HALF_ARC - radians(1.1))
        for k in range(25):
            h_riv = H * (0.02 + 0.96 * k / 24.0)
            p0, n0 = _frustum_pt(h_riv, a_riv, z_bot, off=0.0)
            _tube_mesh(tv, tf, ti, [p0 - n0 * 0.001, p0 + n0 * 0.0028], 0.0042, 4, segs=8)
    # Lower U-lip rivet row (13 rivets across bottom margin, matching AS11-40-5922)
    for k in range(13):
        u_r = -0.90 + 1.80 * k / 12.0
        a_r = u_r * HALF_ARC
        p0, n0 = _frustum_pt(0.016, a_r, z_bot, off=0.0)
        _tube_mesh(tv, tf, ti, [p0 - n0 * 0.001, p0 + n0 * 0.0028], 0.0040, 4, segs=8)
    ob_trim = mesh(deflector, f'LM5_Deflector_Trim_{idx}', tv, tf, mats, ti, smooth=True)
    ob_trim['deflector_role'] = 'trim'
    ob_trim['deflector_idx'] = idx

    # 4. Six inboard structural support struts with seated bay-wall feet & gold Kapton wraps
    sv, sf, si = [], [], []
    up_targets = [
        _frustum_pt(0.92 * H, -0.86 * HALF_ARC, z_bot, off=-(0.017 + R_UP))[0],
        _frustum_pt(0.92 * H, +0.86 * HALF_ARC, z_bot, off=-(0.017 + R_UP))[0],
    ]
    for anc, tgt in zip(up_anchors, up_targets):
        _tube_mesh(sv, sf, si, [anc.lerp(tgt, k / 12.0) for k in range(13)], R_UP, 3, segs=10)
        p_surf, n_surf = _frustum_pt(0.92 * H, (0.86 if tgt.y > 0 else -0.86) * HALF_ARC, z_bot, off=-BACK_OFF)
        _tube_mesh(sv, sf, si, [p_surf, tgt - n_surf * 0.006], R_UP * 1.45, 3, segs=8)
        # Extended foot collar seating to x = -0.210 m (-0.045) + gold Kapton wrap
        _tube_mesh(sv, sf, si, [anc - V((0.045, 0.0, 0.0)), anc + V((0.012, 0.0, 0.0))], R_UP * 1.45, 3, segs=8)
        _tube_mesh(sv, sf, si, [anc - V((0.036, 0.0, 0.0)), anc + V((0.004, 0.0, 0.0))], R_UP * 1.85, 5, segs=10)

    low_offsets_a = (-0.036, -0.015, +0.015, +0.036)
    low_hs = (0.025, 0.042, 0.042, 0.025)
    for anc, a_c, h_c in zip(low_anchors, low_offsets_a, low_hs):
        tgt, n_c = _frustum_pt(h_c, a_c, z_bot, off=-(0.017 + R_LOW))
        _tube_mesh(sv, sf, si, [anc.lerp(tgt, k / 12.0) for k in range(13)], R_LOW, 3, segs=10)
        p_surf, _ = _frustum_pt(h_c, a_c, z_bot, off=-BACK_OFF)
        _tube_mesh(sv, sf, si, [p_surf, tgt - n_c * 0.006], R_LOW * 1.4, 3, segs=8)
        _tube_mesh(sv, sf, si, [anc - V((0.015, 0.0, 0.0)), anc + V((0.012, 0.0, 0.0))], R_LOW * 1.4, 3, segs=8)
        _tube_mesh(sv, sf, si, [anc - V((0.012, 0.0, 0.0)), anc + V((0.018, 0.0, 0.0))], R_LOW * 1.95, 5, segs=10)

    ob_struts = mesh(deflector, f'LM5_Deflector_Struts_{idx}', sv, sf, mats, si, smooth=True)
    ob_struts['deflector_role'] = 'struts'
    ob_struts['deflector_idx'] = idx
    return z_bot, z_top


def _hide_orphan_parts(scene):
    """Hide Bay-parented legacy deflector toes/ears/supports in J.* scenes."""
    hidden = 0
    for ob in scene.objects:
        if ob.get('deflector_role'):
            continue
        if any(ob.name.startswith(pref) for pref in _ORPHAN_PREFIXES):
            ob.hide_render = True
            ob.hide_viewport = True
            hidden += 1
    return hidden


def _remap_g_ullage_glow(scene, defs, z_bots):
    """In G.S1, remap LIFE_LM.Guard return 1..4 onto the new rippled concave
    Inconel face (off = _oilcan_off + 0.003 m) spanning the full projected nozzle
    footprint (h = 0.18..1.10 m), and clamp LIFE_LM.Settle 1..4 outboard of the sheet.
    """
    remapped = 0
    for ob in scene.objects:
        if ob.type != 'MESH' or not ob.name.startswith('LIFE_LM.Guard return'):
            continue
        d_idx = min(range(len(defs)), key=lambda i: (defs[i].location.xy - ob.location.xy).length)
        z_bot = z_bots[d_idx]
        phase = d_idx * 1.91 + 0.4
        me = ob.data
        nx, ny = 24, 27
        n_grid = (nx + 1) * (ny + 1)  # 700
        if len(me.vertices) < n_grid:
            continue
        for i in range(ny + 1):
            v_frac = 0.975 - 0.815 * i / ny  # covers h ~ 0.18 m to 1.10 m (full rim footprint)
            h = H * v_frac
            for a_i in range(nx + 1):
                u = -1.0 + 2.0 * a_i / nx
                ang = u * (HALF_ARC - radians(1.6))
                off = _oilcan_off(v_frac, u, phase) + 0.0032
                p, _ = _frustum_pt(h, ang, z_bot, off=off)
                me.vertices[i * (nx + 1) + a_i].co = p
        if len(me.vertices) > n_grid:
            p_hide, _ = _frustum_pt(0.5 * H, 0.0, z_bot, off=-0.015)
            for k in range(n_grid, len(me.vertices)):
                me.vertices[k].co = p_hide
        me.update()
        remapped += 1

    # Ensure LIFE_LM.Settle 1..4 gas hull never pokes behind the curved deflector sheet
    for ob in scene.objects:
        if ob.type != 'MESH' or not ob.name.startswith('LIFE_LM.Settle') or 'bore' in ob.name:
            continue
        d_idx = min(range(len(defs)), key=lambda i: (defs[i].location.xy - ob.location.xy).length)
        d = defs[d_idx]
        z_bot = z_bots[d_idx]
        phase = d_idx * 1.91 + 0.4
        inv_d = d.matrix_world.inverted()
        inv_o = ob.matrix_world.inverted()
        me = ob.data
        moved = False
        for v in me.vertices:
            pw = ob.matrix_world @ v.co
            pl = inv_d @ pw
            if z_bot - 0.05 <= pl.z <= z_bot + H + 0.05:
                # Account for lower U-lip lift when solving parameter h from pl.z
                h_est = max(0.0, min(H, pl.z - z_bot))
                r = R0 - DR * h_est
                ang = math.asin(max(-0.98, min(0.98, pl.y / r)))
                ang = max(-HALF_ARC, min(HALF_ARC, ang))
                lip_u = (1.0 - cos(ang)) / (1.0 - cos(HALF_ARC))
                h = max(0.0, min(H, (pl.z - z_bot - LIP_SAG * lip_u) / (1.0 - LIP_SAG * lip_u / H)))
                u_norm = ang / HALF_ARC
                off = _oilcan_off(h / H, u_norm, phase) + 0.0045
                ps, ns = _frustum_pt(h, ang, z_bot, off=off)
                r_h = R0 - DR * h
                if abs(pl.y) <= r_h * sin(HALF_ARC) + 0.02 and (pl - ps).dot(ns) < 0.0:
                    pl_new = pl - ns * (pl - ps).dot(ns)
                    v.co = inv_o @ (d.matrix_world @ pl_new)
                    moved = True
        if moved:
            me.update()
    return remapped


def _fix_low_braces(scene, quads):
    """Ensure every Low brace stays clear of the downward RCS nozzle bore
    (r=0.073 m) and the new deflector backing across all scenes (e.g. kit/shared
    unpatched I.S6 where Low brace started on the thrust axis at z-0.162).
    """
    braces = [o for o in scene.objects if o.type == 'MESH' and 'Low brace' in o.name and not o.hide_render]
    fixed = 0
    for b in braces:
        pts = [b.matrix_local @ v.co for v in b.data.vertices]
        top = max(pts, key=lambda p: p.z)
        bot = min(pts, key=lambda p: p.z)
        q = min(quads, key=lambda q: (q.location.xy - top.xy).length)
        ur = q.location.xy.normalized()
        inb_top = (q.location.xy - top.xy).dot(ur)
        axis_d = (top.xy - q.location.xy).length
        if axis_d < 0.16 or inb_top < 0.15:
            new_top = V((q.location.x - 0.225 * ur.x, q.location.y - 0.225 * ur.y, q.location.z - 0.185))
            new_bot = V((q.location.x - 0.245 * ur.x, q.location.y - 0.245 * ur.y, bot.z))
            b.location = 0.5 * (new_top + new_bot)
            b.rotation_mode = 'QUATERNION'
            b.rotation_quaternion = (new_top - new_bot).to_track_quat('Z', 'Y')
            zs = [v.co.z for v in b.data.vertices]
            span = max(zs) - min(zs)
            if span > 1e-4:
                b.scale.z = (new_top - new_bot).length / span
            fixed += 1
    return fixed


def _fix_d_quad_shrouds(scene):
    """Standardize all 4 D.* RCS quad shrouds so top collar (j=0) is Pyromark
    black soot and bottom collar (j=1) is satin nickel.
    """
    soot = bpy.data.materials.get('EAGLE_RCS.Pyromark hood')
    shroud = bpy.data.materials.get('EAGLE_RCS.Nickel around collar')
    if not (soot and shroud):
        return 0
    changed = 0
    for ob in scene.objects:
        if ob.type != 'MESH' or 'Pierced blanket' not in ob.name or not ob.data.materials:
            continue
        vs = ob.data.vertices
        if not vs:
            continue
        cz = sum(v.co.z for v in vs) / len(vs)
        if cz > 0.08:
            if ob.data.materials[0] != soot:
                ob.data.materials[0] = soot
                changed += 1
        elif cz < -0.08:
            if ob.data.materials[0] != shroud:
                ob.data.materials[0] = shroud
                changed += 1
    return changed


def apply(scene, key=''):
    """Replace all 4 inverted LM-5 RCS plume deflectors in-place at render time."""
    if scene.get('LM5_deflectors_applied'):
        return
    defs = _find_deflectors(scene)
    quads = _find_quads(scene)
    if not defs and not quads:
        return
    if len(defs) != 4 or len(quads) < 4:
        raise RuntimeError(f'DEFLECTORS {key}: expected 4 deflectors and >=4 RCS quads, found {len(defs)}/{len(quads)}')
    mats = _materials()
    z_bots = []
    for idx, d in enumerate(defs):
        q = min(quads, key=lambda q: (q.location.xy - d.location.xy).length)
        assert (q.location.xy - d.location.xy).length < 0.05, (d.name, q.name)
        z_bot, _ = _build_one(d, idx, q.location.z, mats)
        z_bots.append(z_bot)
    orphans_hidden = _hide_orphan_parts(scene)
    glow_remapped = _remap_g_ullage_glow(scene, defs, z_bots)
    braces_fixed = _fix_low_braces(scene, quads)
    shrouds_fixed = _fix_d_quad_shrouds(scene)
    scene['LM5_deflectors_applied'] = True
    bpy.context.view_layer.update()
    print(f'DEFLECTORS {key}: 4 concave Inconel/nickel guards built, '
          f'orphans_hidden={orphans_hidden}, g_glow_remapped={glow_remapped}, '
          f'low_braces_fixed={braces_fixed}, d_shrouds_fixed={shrouds_fixed}', flush=True)
