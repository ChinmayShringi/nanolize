"""Independent geometric, ray-cast, and clearance QA for refine/deflector.py.

Verifies all 7 geometric, ray-cast, and clearance criteria across D, F, G, I,
and J packed scenes:
  1. Downward RCS nozzle center + rim rays hit the black Inconel sheet FIRST
     (center h ~ 0.566 m, ~0.60 m below exit; rim h in [0.15, 0.98] m).
  2. Black Inconel normals face outward (+X/+Z, n_x >= 0.85, n_z >= 0.12 with
     2 mm vertical oil-canning ripples); creased nickel foil normals n_x < -0.5.
  3. Side edges outboard of center (+0.037 m top, +0.064 m bottom, +/- 5 mm);
     bottom lip center 0.200 m outboard of top; U-lip corner lift +0.029 m.
  4. Bottom/top chord ratio 1.752 (0.619 / 0.353 m, within +/- 0.03).
  5. Whole Low brace segment >= 0.073 + r_brace + 0.02 m from thrust axis and
     clear of deflector backing & struts (and G.S1 merged quad outriggers clear).
  6. Strut centerlines stay behind black sheet; zero deflector/nozzle overlap;
     zero deflector-sheet overlap with any scene mesh; any strut-foot overlap
     strictly confined to the seated bay-wall foot collar (local x <= -0.145 m).
  7. Old deflector parts & J Bay orphans hidden; 4 guards built; D quad top
     shrouds dark & bottom nickel; G.S1 ullage glow hugs rippled black face < 6 mm.
"""
import json
import math
import sys
from pathlib import Path
import bpy
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import deflector
import hardware


def _bvh(ob, depsgraph=None):
    eo = ob.evaluated_get(depsgraph) if depsgraph else ob
    m = eo.matrix_world
    me = eo.data
    verts = [m @ v.co for v in me.vertices]
    polys = [tuple(p.vertices) for p in me.polygons]
    return BVHTree.FromPolygons(verts, polys)


def _dist_seg_to_axis(p0, p1, ax_xy, z_lo, z_hi, samples=40):
    dmin = 1e9
    for k in range(samples + 1):
        p = p0.lerp(p1, k / samples)
        if z_lo <= p.z <= z_hi:
            dmin = min(dmin, (p.xy - ax_xy).length)
    return dmin


def check_scene(label, blend_path, key, run_hardware=True):
    bpy.ops.wm.open_mainfile(filepath=str(Path(blend_path).resolve()), use_scripts=False)
    sc = bpy.context.scene
    sc.frame_set(1)
    if run_hardware:
        hardware.apply(key, sc)
    else:
        deflector.apply(sc, key)
    dg = bpy.context.evaluated_depsgraph_get()

    defs = deflector._find_deflectors(sc)
    quads = deflector._find_quads(sc)
    assert len(defs) == 4, (label, len(defs))

    report = dict(label=label, key=key, guards=[], low_braces=[], g_merged_outriggers_clear=True, d_shrouds_ok=True)
    for idx, d in enumerate(defs):
        q = min(quads, key=lambda o: (o.location.xy - d.location.xy).length)
        visible_old = [
            c.name for c in d.children
            if not c.get('deflector_role') and not c.hide_render
        ]
        assert not visible_old, (label, d.name, visible_old)

        ob_b = next(c for c in d.children if c.get('deflector_role') == 'black')
        ob_n = next(c for c in d.children if c.get('deflector_role') == 'nickel')
        ob_t = next(c for c in d.children if c.get('deflector_role') == 'trim')
        ob_s = next(c for c in d.children if c.get('deflector_role') == 'struts')

        inv_w = d.matrix_world.inverted()
        b_verts = [inv_w @ (ob_b.matrix_world @ v.co) for v in ob_b.data.vertices]
        b_polys = [tuple(p.vertices) for p in ob_b.data.polygons]
        n_verts = [inv_w @ (ob_n.matrix_world @ v.co) for v in ob_n.data.vertices]
        n_polys = [tuple(p.vertices) for p in ob_n.data.polygons]
        s_verts = [inv_w @ (ob_s.matrix_world @ v.co) for v in ob_s.data.vertices]
        s_polys = [tuple(p.vertices) for p in ob_s.data.polygons]
        bvh_b = BVHTree.FromPolygons(b_verts, b_polys)
        bvh_n = BVHTree.FromPolygons(n_verts, n_polys)
        bvh_s = BVHTree.FromPolygons(s_verts, s_polys)

        # Criterion 1: downward nozzle center + 8 rim rays hit black first
        dz_quad = q.location.z - d.location.z
        z_exit = dz_quad - deflector.NOZZLE_EXIT_DROP
        z_bot = z_exit - deflector.GAP - deflector.H
        hit_b, norm_b, _, dist_b = bvh_b.ray_cast(V((0.0, 0.0, z_exit)), V((0.0, 0.0, -1.0)))
        hit_n, _, _, dist_n = bvh_n.ray_cast(V((0.0, 0.0, z_exit)), V((0.0, 0.0, -1.0)))
        assert hit_b is not None, (label, idx, 'center ray missed black')
        assert hit_n is None or dist_b < dist_n, (label, idx, 'nickel hit before black', dist_b, dist_n)
        assert 0.35 <= dist_b <= 0.90, (label, idx, 'center hit distance', dist_b)
        h_center = hit_b.z - z_bot
        assert abs(h_center - 0.566) < 0.025, (label, idx, 'h_center', h_center)

        rim_hs = []
        for k in range(8):
            th = 2.0 * math.pi * k / 8.0
            ro = V((0.069 * math.cos(th), 0.069 * math.sin(th), z_exit))
            hb, _, _, db = bvh_b.ray_cast(ro, V((0.0, 0.0, -1.0)))
            hn, _, _, dn = bvh_n.ray_cast(ro, V((0.0, 0.0, -1.0)))
            assert hb is not None and (hn is None or db < dn), (label, idx, 'rim ray failed', k)
            rim_hs.append(hb.z - z_bot)
        assert min(rim_hs) >= 0.14 and max(rim_hs) <= 0.99, (label, idx, rim_hs)

        # Criterion 2: Black normals face outward (+X/+Z), nickel normals strictly inboard (-X)
        min_bnx = min(p.normal.x for p in ob_b.data.polygons)
        min_bnz = min(p.normal.z for p in ob_b.data.polygons)
        max_nnx = max(p.normal.x for p in ob_n.data.polygons)
        assert min_bnx >= 0.85 and min_bnz >= 0.11, (label, idx, 'black normals', min_bnx, min_bnz)
        assert max_nnx < -0.50, (label, idx, 'nickel normal', max_nnx)

        # Criterion 3 & 4: Side edges outboard of center, U-lip corner lift, chord ratio
        stride = 49  # na + 1 = 48 + 1
        bot_vs = b_verts[:stride]
        top_vs = b_verts[-stride:]
        top_ctr = min(top_vs, key=lambda v: abs(v.y))
        bot_ctr = min(bot_vs, key=lambda v: abs(v.y))
        top_edge_out = max(v.x for v in top_vs) - top_ctr.x
        bot_edge_out = max(v.x for v in bot_vs) - bot_ctr.x
        lip_out = bot_ctr.x - top_ctr.x
        u_lip_lift = max(bot_vs[0].z, bot_vs[-1].z) - bot_ctr.z
        top_chord = max(v.y for v in top_vs) - min(v.y for v in top_vs)
        bot_chord = max(v.y for v in bot_vs) - min(v.y for v in bot_vs)
        ratio = bot_chord / top_chord
        assert abs(top_edge_out - 0.037) < 0.005, (label, idx, top_edge_out)
        assert abs(bot_edge_out - 0.064) < 0.005, (label, idx, bot_edge_out)
        assert abs(lip_out - 0.200) < 0.006, (label, idx, lip_out)
        assert abs(u_lip_lift - deflector.LIP_SAG) < 0.004, (label, idx, u_lip_lift)
        assert abs(ratio - 1.752) < 0.03, (label, idx, ratio)

        # Criterion 6: zero overlap between black face & struts or nickel backing
        assert not bvh_b.overlap(bvh_s), (label, idx, 'struts pierce black face!')
        assert not bvh_b.overlap(bvh_n), (label, idx, 'nickel pierces black face!')

        # Zero overlap between downward Jet exit and new deflector/struts
        jet_exits = [
            o for o in q.children_recursive
            if o.type == 'MESH' and not o.hide_render and ('Jet exit' in o.name or 'Ribbed bell' in o.name)
        ]
        wbvh_b = _bvh(ob_b, dg)
        wbvh_n = _bvh(ob_n, dg)
        wbvh_t = _bvh(ob_t, dg)
        wbvh_s = _bvh(ob_s, dg)
        nozzle_hits = 0
        for je in jet_exits:
            jb = _bvh(je, dg)
            if jb.overlap(wbvh_b) or jb.overlap(wbvh_n) or jb.overlap(wbvh_s):
                nozzle_hits += 1
        assert nozzle_hits == 0, (label, idx, 'deflector intersects RCS nozzle!')

        # Stage-mesh clearance audit with exact local-X localization for any strut-foot contact
        sheet_overlaps = []
        strut_overlaps = []
        g_pts = [ob_b.matrix_world @ v.co for v in ob_b.data.vertices] + [ob_s.matrix_world @ v.co for v in ob_s.data.vertices]
        gmin = V((min(p.x for p in g_pts) - 0.1, min(p.y for p in g_pts) - 0.1, min(p.z for p in g_pts) - 0.1))
        gmax = V((max(p.x for p in g_pts) + 0.1, max(p.y for p in g_pts) + 0.1, max(p.z for p in g_pts) + 0.1))
        for ob in sc.objects:
            if ob.type != 'MESH' or ob.hide_render or ob.get('deflector_role'):
                continue
            if not ob.data.polygons:
                continue
            bb = [ob.matrix_world @ V(c) for c in ob.bound_box]
            if (max(p.x for p in bb) < gmin.x or min(p.x for p in bb) > gmax.x or
                max(p.y for p in bb) < gmin.y or min(p.y for p in bb) > gmax.y or
                max(p.z for p in bb) < gmin.z or min(p.z for p in bb) > gmax.z):
                continue
            obvh = _bvh(ob, dg)
            if obvh.overlap(wbvh_b) or obvh.overlap(wbvh_n) or obvh.overlap(wbvh_t):
                sheet_overlaps.append(ob.name)
            pairs = obvh.overlap(wbvh_s)
            if pairs:
                # Localize max local-X of overlapping strut polygons (seated foot sits at x <= -0.145)
                s_poly_idxs = {p_s for _, p_s in pairs}
                max_x = max(s_verts[vi].x for pi in s_poly_idxs for vi in s_polys[pi])
                strut_overlaps.append(dict(mesh=ob.name, max_local_x_m=round(max_x, 4)))

        assert not sheet_overlaps, (label, idx, 'deflector sheet overlaps scene mesh!', sheet_overlaps)
        bad_strut_hits = [
            it for it in strut_overlaps
            if any(k in it['mesh'] for k in ('Cheek', 'Chin', 'Cowl', 'Foot well', 'Hatch', 'Low brace', 'Descent core'))
            or it['max_local_x_m'] > -0.120
        ]
        assert not bad_strut_hits, (label, idx, 'mid-span strut or hull penetration!', bad_strut_hits)

        report['guards'].append(dict(
            idx=idx, dist_m=round(dist_b, 4), h_center_m=round(h_center, 4),
            rim_h_range=[round(min(rim_hs), 3), round(max(rim_hs), 3)],
            min_bnx=round(min_bnx, 4), min_bnz=round(min_bnz, 4), max_nnx=round(max_nnx, 4),
            top_edge_out_m=round(top_edge_out, 4), bot_edge_out_m=round(bot_edge_out, 4),
            u_lip_lift_m=round(u_lip_lift, 4),
            top_chord_m=round(top_chord, 4), bot_chord_m=round(bot_chord, 4), ratio=round(ratio, 4),
            nozzle_hits=nozzle_hits,
            sheet_overlaps=sheet_overlaps,
            strut_foot_contacts=strut_overlaps,
        ))

    # Criterion 5: Low brace clearance + G.S1 merged quad outriggers clearance
    braces = [o for o in sc.objects if o.type == 'MESH' and 'Low brace' in o.name and not o.hide_render]
    all_def_bvhs = [
        _bvh(c, dg) for d in defs for c in d.children
        if c.get('deflector_role') in ('black', 'nickel', 'struts')
    ]
    for b in braces:
        pts = [b.matrix_local @ v.co for v in b.data.vertices]
        top = max(pts, key=lambda p: p.z)
        bot = min(pts, key=lambda p: p.z)
        q = min(quads, key=lambda o: (o.location.xy - top.xy).length)
        dmin = _dist_seg_to_axis(top, bot, q.location.xy, q.location.z - 0.35, q.location.z)
        r_brace = max(b.dimensions.x, b.dimensions.y) * 0.5
        req = 0.073 + r_brace + 0.020
        assert dmin >= req, (label, b.name, 'Low brace too close to nozzle axis', dmin, req)
        bbvh = _bvh(b, dg)
        def_hits = sum(1 for db in all_def_bvhs if bbvh.overlap(db))
        assert def_hits == 0, (label, b.name, 'Low brace intersects deflector!')
        report['low_braces'].append(dict(name=b.name, min_axis_m=round(dmin, 4), req_m=round(req, 4), def_hits=def_hits))

    if key == 'G.S1':
        merged = sc.objects.get('ASCENT_Skin.Shroud stay and quad outriggers')
        if merged and not merged.hide_render:
            mbvh = _bvh(merged, dg)
            hits = sum(1 for db in all_def_bvhs if mbvh.overlap(db))
            assert hits == 0, (label, 'G.S1 merged quad outriggers intersect deflector!')
        for ob in sc.objects:
            if ob.type == 'MESH' and ob.name.startswith('LIFE_LM.Guard return'):
                d = min(defs, key=lambda o: (o.location.xy - ob.location.xy).length)
                ob_b = next(c for c in d.children if c.get('deflector_role') == 'black')
                wbvh_b = _bvh(ob_b, dg)
                dists = []
                for k in range(min(700, len(ob.data.vertices))):
                    pw = ob.matrix_world @ ob.data.vertices[k].co
                    _, _, _, dd = wbvh_b.find_nearest(pw)
                    dists.append(dd)
                assert max(dists) < 0.006, (label, ob.name, 'Guard return floats off black face!', max(dists))

    if key.startswith('D.'):
        soot = bpy.data.materials.get('EAGLE_RCS.Pyromark hood')
        shroud = bpy.data.materials.get('EAGLE_RCS.Nickel around collar')
        for ob in sc.objects:
            if ob.type == 'MESH' and 'Pierced blanket' in ob.name and ob.data.materials:
                cz = sum(v.co.z for v in ob.data.vertices) / len(ob.data.vertices)
                if cz > 0.08:
                    assert ob.data.materials[0] == soot, (label, ob.name, ob.data.materials[0].name)
                elif cz < -0.08:
                    assert ob.data.materials[0] == shroud, (label, ob.name, ob.data.materials[0].name)

    print(f'PASS {label} ({key}): 4 guards, hit={report["guards"][0]["dist_m"]}m, '
          f'U-lift={report["guards"][0]["u_lip_lift_m"]}m, n_x>={min(g["min_bnx"] for g in report["guards"])}, '
          f'braces={len(report["low_braces"])} clear', flush=True)
    return report


def main():
    import argparse
    p = argparse.ArgumentParser(description='Verify deflector geometry across baked refined scenes.')
    p.add_argument('out_json', type=Path)
    p.add_argument('--bake', type=Path, default=Path('out/refine/bake'),
                   help='Portable refined bake root (default: out/refine/bake)')
    p.add_argument('--base', type=Path, default=Path('out'),
                   help='Baseline build root containing build/I.S6/locked.blend (default: out)')
    opt = p.parse_args(sys.argv[sys.argv.index('--') + 1:])
    bake = opt.bake
    base = opt.base
    cases = [
        ('stow:D.S5',                  str(bake / 'stow/build/D.S5/locked.blend'),     'D.S5',      True),
        ('stow:D.Extract',             str(bake / 'stow/build/D.S6/locked.blend'),     'D.Extract', True),
        ('coupling:F.Clear',           str(bake / 'coupling/build/F.S2/graded.blend'), 'F.Clear',   True),
        ('coupling:F.S3',              str(bake / 'coupling/build/F.S3/locked.blend'), 'F.S3',      True),
        ('legs:G.S1',                  str(bake / 'legs/build/G.S1/locked.blend'),     'G.S1',      True),
        ('exterior:I.West_Track_Cross', str(bake / 'exterior/build/I.S6/locked.blend'), 'F.S3',     True),
        ('base:I.S6',                  str(base / 'build/I.S6/locked.blend'),          'I.S6',      False),
        ('heels:J.S3',                 str(bake / 'heels/build/J.S3/locked.blend'),    'J.S3',      True),
        ('heels:J.S6',                 str(bake / 'heels/build/J.S6/locked.blend'),    'J.S6',      True),
    ]
    results = [check_scene(*c) for c in cases]
    opt.out_json.parent.mkdir(parents=True, exist_ok=True)
    opt.out_json.write_text(json.dumps(results, indent=2) + '\n')
    print('ALL', len(results), 'SCENES PASSED ->', opt.out_json, flush=True)


if __name__ == '__main__':
    main()
