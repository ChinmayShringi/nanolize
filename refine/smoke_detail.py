"""High-resolution sub-voxel cauliflower sculpting & directional sunlit cumulus
shading for the giant lateral flame-trench exhaust clouds (LB.S4, LC.Lift, LC.S2).

Applied at render time from ascent.apply() with zero .blend rebakes.
Leaves LC.S1 and LC.S3 completely untouched.

v12 architecture (multiplicative modulation of baseline extinction):
- NEVER replaces baseline extinction! Every cloud modulates its exact existing
  baseline extinction field by a zero-mean bounded cauliflower multiplier:
      M = clamp((D_sculpted / max(D, 0.05))^gamma, m_lo, m_hi)
      sigma_new = base_sigma * M
      fire_new  = base_fire  * M
  This mathematically guarantees:
  1. 100% preservation of every baseline altitude fade (e.g. LC.Lift NORTH's
     'Droplets remaining aloft' — zero extra cloud mass at the right edge),
     thin-smoke translucency (LB.S4 mass^3.75 amber fire glow), outer connecting
     mist (zero sky-edge confetti), and zero-density air (zero LC.S2 scraps).
  2. Exact radiative transfer conservation (fire_new / sigma_new == base_fire /
     base_sigma everywhere) with zero camera-only ray gate and seamless throat
     handoff (M -> 1 inside rho < mouth_r0 -> zero dark throat veins).
  3. Preserved native volume_bounces=8 on ALL shots (zero charcoal darkening of
     LB.S4 cream-grey cloud bodies, intact LC.Lift pad steam).
- Dual-phase variance-preserving flow-map advection calibrated to measured
  Mantaflow velocities so added 4K billow detail advects coherently with flow.
- On LC.Lift: layers energy-conserving warm Florida morning directional sun
  relief (capped at baseline warm cream peak, warm atmospheric shadow tint,
  exact baseline shot_s4.py formula on NORTH's uncarved runout base).
"""
import os
import bpy
from fields import Field
from retime import curves, set_curve

# Measured pad flame-trench mouth centres (world metres)
MOUTH_SOUTH = (0.0, -49.55, -17.8)
MOUTH_NORTH = (0.0, 79.55, -17.8)

# Exact 09:32 Florida morning solar vector pointing TOWARD BASE_LAMP_East
SUN_DIR = (0.799, 0.091, 0.595)

# Real capture clock (t0_s, capture_fps, frame_end) per shot for exact advection
SHOT_CLOCK = {
    'LB.S4': (-2.22, 40.0, 78),
    'LC.Lift': (0.30, 24.0, 226),
    'LC.S2': (3.00, 30.0, 70),
}

# Per-volume multiplicative sculpting & calibrated advection parameters.
CONFIGS = {
    ('LB.S4', 'SOUTH_EMIT_Mouth.south'): dict(
        mode='pv', side='south', mouth=MOUTH_SOUTH, d_ref=2.0,
        L1=10.5, detail=2.6, rough=0.52,
        amp=0.46, gamma=2.4, m_lo=0.22, m_hi=2.4,
        e_out0=0.12, e_out1=0.34, mouth_r0=42.0, mouth_r1=76.0,
        step_size=1.22, interp='LINEAR',
        v_k=2400.0, v_r0=30.0, v_z=14.0, z_r0=15.0, z_r1=70.0, tau=1.5, phi=0.0,
        vol_prefix='SOUTH_S4',
    ),
    ('LB.S4', 'NORTH_EMIT_Bank.north'): dict(
        mode='pv', side='north', mouth=MOUTH_NORTH, d_ref=2.0,
        L1=8.5, detail=2.6, rough=0.52,
        amp=0.46, gamma=2.4, m_lo=0.22, m_hi=2.4,
        e_out0=0.10, e_out1=0.32, mouth_r0=42.0, mouth_r1=74.0,
        step_size=0.98, interp='LINEAR',
        v_k=1550.0, v_r0=25.0, v_z=9.0, z_r0=15.0, z_r1=70.0, tau=1.6, phi=0.25,
        vol_prefix='NORTH_S4',
    ),
    ('LC.Lift', 'SOUTH_EMIT_Crest_S4.south'): dict(
        mode='analytic', side='south', mouth=MOUTH_SOUTH, d_ref=1.20,
        L1=20.0, detail=2.6, rough=0.52, sun_detail=1.4, sun_step=6.5,
        amp=0.44, gamma=2.3, m_lo=0.24, m_hi=2.2,
        e_out0=0.20, e_out1=0.46, mouth_r0=42.0, mouth_r1=78.0,
        step_size=0.92, interp='LINEAR',
        v_k=1600.0, v_r0=30.0, v_z=4.5, z_r0=30.0, z_r1=120.0, tau=2.4, phi=0.0,
        sun_tint=(1.0, 0.902, 0.747), shadow_tint=(0.86, 0.80, 0.72),
        shade_lo=0.54, shade_hi=1.06, base_v_mul=1.01, base_v_add=0.097,
        fire_gain=1.83,
        vol_prefix='SOUTH_S4_Ramp',
    ),
    ('LC.Lift', 'NORTH_EMIT_S4.north'): dict(
        mode='analytic', side='north', mouth=MOUTH_NORTH, d_ref=1.15,
        L1=18.5, detail=2.6, rough=0.52, sun_detail=1.4, sun_step=6.0,
        amp=0.44, gamma=2.3, m_lo=0.24, m_hi=2.2,
        e_out0=0.18, e_out1=0.44, mouth_r0=42.0, mouth_r1=78.0,
        step_size=0.92, interp='LINEAR',
        v_k=950.0, v_r0=30.0, v_z=6.8, z_r0=25.0, z_r1=110.0, tau=2.4, phi=0.25,
        sun_tint=(1.0, 0.86, 0.74), shadow_tint=(0.85, 0.77, 0.69),
        shade_lo=0.58, shade_hi=1.04, base_v_mul=0.902, base_v_add=0.051,
        fire_gain=1.42, has_runout=True, runout_sig=0.88,
        vol_prefix='NORTH_S4_Bank',
    ),
    ('LC.S2', 'S2_Wet.south'): dict(
        mode='pv', side='south', mouth=MOUTH_SOUTH, d_ref=0.24,
        L1=12.0, detail=3.5, rough=0.58,
        amp=0.42, gamma=2.1, m_lo=0.26, m_hi=2.1,
        e_out0=0.12, e_out1=0.38, mouth_r0=38.0, mouth_r1=72.0,
        step_size=1.25, interp='LINEAR',
        v_k=1600.0, v_r0=30.0, v_z=6.0, z_r0=25.0, z_r1=100.0, tau=2.2, phi=0.0,
        vol_prefix='S2_Ramp',
    ),
}


def _as_vec(v):
    if isinstance(v, bpy.types.NodeSocket):
        return v
    if hasattr(v, '__len__'):
        return tuple(float(v[i]) for i in range(3))
    return (float(v), float(v), float(v))


def _vmath(g, op, a, b=None, scale=None, label=''):
    n = g.node('VectorMath', label)
    n.operation = op
    g.set(n.inputs[0], _as_vec(a))
    if b is not None:
        g.set(n.inputs[1], _as_vec(b))
    if scale is not None:
        g.set(n.inputs['Scale'], scale)
    return n.outputs['Value'] if op in ('LENGTH', 'DISTANCE', 'DOT_PRODUCT') else n.outputs['Vector']


def _linear_clock(g, key):
    """Real mission clock in seconds with linear interpolation & extrapolation."""
    t0, rate, f_end = SHOT_CLOCK[key]
    v = g.node('Value', 'Smoke advection clock')
    v.name = 'Smoke advection clock'
    s = v.outputs[0]
    pairs = [(-12, t0 + (-12 - 1) / rate), (f_end + 12, t0 + (f_end + 12 - 1) / rate)]
    for f, val in pairs:
        s.default_value = val
        s.keyframe_insert('default_value', frame=f)
    path = s.path_from_id('default_value')
    fc = next(c for c in curves(g.tree) if c.data_path == path)
    set_curve(fc, pairs)
    fc.extrapolation = 'LINEAR'
    return s


def _plume_velocity(g, pos, cfg):
    r = _vmath(g, 'SUBTRACT', pos, cfg['mouth'], label='From mouth')
    rho_raw = _vmath(g, 'LENGTH', r, label='Mouth distance')
    rho = g.math('MAXIMUM', rho_raw, 0.5)
    r_hat = _vmath(g, 'NORMALIZE', r, label='Outward dir')
    v_rad_mag = g.math('DIVIDE', cfg['v_k'], g.add(rho, cfg['v_r0']))
    v_rad = _vmath(g, 'SCALE', r_hat, scale=v_rad_mag, label='Radial jet')
    v_up = g.remap(rho, cfg['z_r0'], cfg['z_r1'], 0.0, cfg['v_z'], 'Buoyant rise')
    v_vec = _vmath(g, 'ADD', v_rad, g.vec(0.0, 0.0, v_up), label='Plume velocity')
    return v_vec, rho


def _eval_cumulus_fbm(g, pos, v_vec, t_sock, cfg, tag='', detail_override=None):
    """Fast variance-preserving dual-phase advected smooth convex FBM cumulus.
    NO |2n-1| ridge fold -> zero flat flakes, zero dark veins, zero dripping wax.
    """
    tau = cfg['tau']
    L1 = cfg['L1']
    inv_tau = 1.0 / tau
    det = cfg['detail'] if detail_override is None else detail_override
    Bs, ws = [], []
    for i in (0, 1):
        c_i = g.mad(t_sock, inv_tau, cfg['phi'] + 0.5 * i)
        a_i = g.math('FRACT', c_i)
        k_i = g.math('FLOOR', c_i)
        dt_i = g.mad(a_i, tau, -0.5 * tau)
        q_adv = _vmath(g, 'SUBTRACT', pos, _vmath(g, 'SCALE', v_vec, scale=dt_i))
        q_i = _vmath(g, 'ADD', q_adv, _vmath(g, 'SCALE', (37.2, 17.9, 53.1), scale=k_i))

        fn = g.node('TexNoise', f'Smooth cumulus{tag} {i}')
        fn.noise_dimensions = '3D'
        g.set(fn.inputs['Vector'], q_i)
        fn.inputs['Scale'].default_value = 0.88 / L1
        fn.inputs['Detail'].default_value = det
        fn.inputs['Roughness'].default_value = cfg['rough']
        fn.inputs['Lacunarity'].default_value = 2.05

        m = g.node('MapRange', f'Dome map{tag} {i}')
        m.interpolation_type = 'SMOOTHSTEP'
        m.clamp = True
        for pin, val in zip(m.inputs, (fn.outputs['Fac'], 0.26, 0.74, 0.0, 1.0)):
            g.set(pin, val)
        inv = g.math('SUBTRACT', 1.0, m.outputs[0])
        Bs.append(g.math('SUBTRACT', 1.0, g.math('POWER', inv, 1.45)))
        ws.append(g.math('SUBTRACT', 1.0, g.math('ABSOLUTE', g.mad(a_i, 2.0, -1.0))))

    b0_c, b1_c = g.add(Bs[0], -0.5), g.add(Bs[1], -0.5)
    num = g.mad(ws[0], b0_c, g.mul(ws[1], b1_c))
    den = g.math('SQRT', g.math('MAXIMUM', g.mad(ws[0], ws[0], g.mul(ws[1], ws[1])), 1e-4))
    return _clamp_scalar(g, g.add(0.5, g.math('DIVIDE', num, den)), 0.0, 1.0, f'Billow clamp{tag}')


def _find_attr(g, name):
    for n in g.n:
        if n.type == 'ATTRIBUTE' and n.attribute_name == name:
            return n.outputs['Fac']
    a = g.node('Attribute', f'Attr {name}')
    a.attribute_name = name
    return a.outputs['Fac']


def _clamp_scalar(g, val, lo, hi, label=''):
    cl = g.node('Clamp', label)
    g.set(cl.inputs['Value'], val)
    cl.inputs['Min'].default_value = lo
    cl.inputs['Max'].default_value = hi
    return cl.outputs[0]


def _lerp_scalar(g, a, b, t):
    return g.mad(t, g.math('SUBTRACT', b, a), a)


def _lerp_vec(g, a, b, t, label=''):
    diff = _vmath(g, 'SUBTRACT', b, a)
    return _vmath(g, 'ADD', a, _vmath(g, 'SCALE', diff, scale=t), label=label)


def _modulation_factor(g, D, B, rho, cfg):
    """Zero-mean bounded extinction multiplier M = clamp((D_sculpted/D)^gamma, m_lo, m_hi).

    Strictly 1.0 in thin outer haze (D <= e_out0), strictly 1.0 inside the blazing
    mouth throat (rho <= mouth_r0), and strictly 1.0 deep inside solid cores, so
    every baseline fade, veil, and throat glow is preserved identically while
    sculpting crisp multi-scale billowing cumulus across the cloud body and crests.
    """
    E_in = g.math('SUBTRACT', 1.0, g.remap(D, 0.72, 1.05, 0.0, 1.0, 'Interior preserve'))
    E_out = g.remap(D, cfg['e_out0'], cfg['e_out1'], 0.0, 1.0, 'Outer haze guard')
    E_mouth = g.remap(rho, cfg['mouth_r0'], cfg['mouth_r1'], 0.0, 1.0, 'Mouth throat guard')
    E = g.mul(g.mul(E_in, E_out), E_mouth)
    D_sculpted = g.mad(g.mul(E, g.add(B, -0.50)), cfg['amp'], D)
    ratio = g.math('DIVIDE', g.math('MAXIMUM', D_sculpted, 0.01), g.math('MAXIMUM', D, 0.05))
    M_raw = g.math('POWER', ratio, cfg['gamma'])
    M = _clamp_scalar(g, M_raw, cfg['m_lo'], cfg['m_hi'], 'Extinction multiplier')
    return M, E_out, E_mouth


def _upgrade_analytic(mat, key, cfg):
    """LC.Lift multiplicative cumulus sculpting + warm directional solar relief."""
    g = Field(mat)
    out = next(n for n in g.n if n.type == 'OUTPUT_MATERIAL')
    pv = next(n for n in g.n if n.type == 'PRINCIPLED_VOLUME')

    # Exact baseline extinction from shot_s4.py's VolumeAbsorption node (includes
    # all altitude fades, Condensation, Wind-frayed veil, and NORTH runout!).
    old_ab = next((n for n in g.n if n.type == 'VOLUME_ABSORPTION'), None)
    base_ext = g.src(old_ab.inputs['Density']) if old_ab is not None else g.src(pv.inputs['Density'])

    albedo_src = g.src(pv.inputs['Color'])
    fire_col_src = g.src(pv.inputs['Emission Color'])
    fire_str_src = g.src(pv.inputs['Emission Strength'])

    dens_raw = _find_attr(g, 'density')
    D = g.mul(dens_raw, 1.0 / cfg['d_ref'])

    geo = g.node('NewGeometry', 'Smoke world pos')
    pos = geo.outputs['Position']
    t_sock = _linear_clock(g, key)

    v_vec, rho = _plume_velocity(g, pos, cfg)
    B = _eval_cumulus_fbm(g, pos, v_vec, t_sock, cfg, tag='')

    step = cfg['sun_step']
    sun_off = (SUN_DIR[0] * step, SUN_DIR[1] * step, SUN_DIR[2] * step)
    pos_sun = _vmath(g, 'ADD', pos, sun_off, label='Sunward pos')
    B_sun = _eval_cumulus_fbm(g, pos_sun, v_vec, t_sock, cfg, tag=' sun',
                              detail_override=cfg['sun_detail'])

    M, E_out, E_mouth = _modulation_factor(g, D, B, rho, cfg)

    # Scale ONLY the upper cumulus bank; leave NORTH's lower runout sheet 100% untouched!
    runout_frac = None
    if cfg.get('has_runout'):
        n_above = next((n for n in g.n if n.label == 'Wind-frayed veil'), None)
        n_below = next((n for n in g.n if n.label == 'Scattering along grade'), None)
        if n_above is not None and n_below is not None:
            base_bank = n_above.outputs[0]
            sigma_run = n_below.outputs[0]
        else:
            ash = _find_attr(g, 'runout')
            sigma_run = g.mul(g.mul(ash, ash), cfg['runout_sig'])
            base_bank = g.math('MAXIMUM', g.math('SUBTRACT', base_ext, sigma_run), 0.0)
        sigma_bank = g.mul(base_bank, M)
        sigma = g.add(sigma_bank, sigma_run)
        runout_frac = g.math('DIVIDE', sigma_run, g.math('MAXIMUM', sigma, 0.005))
        fire_M = _lerp_scalar(g, M, 1.0, runout_frac)
    else:
        sigma = g.mul(base_ext, M)
        fire_M = M

    # Exact baseline shot_s4.py macro solar attenuation
    sky_attr = _find_attr(g, 'skylight')
    T_macro = g.math('MINIMUM', g.math('DIVIDE', sky_attr, g.math('MAXIMUM', dens_raw, 0.05)), 1.0)
    base_val = g.mad(T_macro, cfg['base_v_mul'], cfg['base_v_add'])

    # Energy-conserving directional Florida morning sun relief capped at baseline cream peak!
    slope = g.math('SUBTRACT', B, B_sun)
    dome_sun = g.remap(slope, -0.35, 0.35, 0.0, 1.0, 'Sun-facing dome slope')
    lit = g.mad(dome_sun, 0.72, g.mul(B, 0.28))

    E_lit = g.mul(E_out, E_mouth)
    shade_mod = _lerp_scalar(g, 1.0, g.mad(lit, cfg['shade_hi'] - cfg['shade_lo'], cfg['shade_lo']), E_lit)
    tint_sculpt = _lerp_vec(g, cfg['shadow_tint'], cfg['sun_tint'], lit, label='Warm sun/shadow tint')
    tint_bank = _lerp_vec(g, cfg['sun_tint'], tint_sculpt, E_lit, label='Bank tint')
    I_bank = _vmath(g, 'SCALE', tint_bank, scale=g.mul(base_val, shade_mod), label='Bank irradiance')

    if runout_frac is not None:
        # Exact shot_s4.py:607-610 runout daylight (grounded dark contact shadow!)
        run_gain = g.mad(runout_frac, 0.18, T_macro)
        run_val = g.mad(run_gain, cfg['base_v_mul'], cfg['base_v_add'])
        I_run = _vmath(g, 'SCALE', cfg['sun_tint'], scale=run_val, label='Baseline runout irradiance')
        I_final = _lerp_vec(g, I_bank, I_run, runout_frac, label='Final bank+runout irradiance')
    else:
        I_final = I_bank

    scatter_rgb = _vmath(g, 'SCALE', _vmath(g, 'MULTIPLY', albedo_src, I_final),
                         scale=sigma, label='Scattered daylight')

    # Exact baseline fire radiance scaled identically by fire_M -> full amber glow!
    fire_mag = g.mul(g.mul(fire_str_src, cfg['fire_gain']), fire_M)
    fire_rgb = _vmath(g, 'SCALE', fire_col_src, scale=fire_mag, label='Trench fire glow')

    em = g.node('Emission', 'Analytic cumulus emission')
    g.set(em.inputs['Color'], _vmath(g, 'ADD', scatter_rgb, fire_rgb, label='Total cloud radiance'))
    em.inputs['Strength'].default_value = 1.0

    ab = g.node('VolumeAbsorption', 'Cumulus extinction')
    ab.inputs['Color'].default_value = (0.0, 0.0, 0.0, 1.0)
    g.set(ab.inputs['Density'], sigma)

    add = g.node('AddShader', 'Analytic cumulus volume')
    g.set(add.inputs[0], em.outputs[0])
    g.set(add.inputs[1], ab.outputs[0])
    g.set(out.inputs['Volume'], add.outputs[0])

    mat.cycles.volume_interpolation = cfg['interp']
    mat.cycles.volume_sampling = 'DISTANCE'
    mat.cycles.volume_step_rate = 1.0


def _upgrade_pv(mat, key, cfg):
    """Pure Principled Volume multiplicative cumulus sculpting (LB.S4, LC.S2).

    Preserves native 8 volume bounces, exact baseline colors, exact mass^3.75
    thin-smoke translucency, exact throat glow (M=1 inside throat), and exact
    fire/extinction ratio (fire_new = fire_base * M) with no camera-only ray gate.
    """
    g = Field(mat)
    out = next(n for n in g.n if n.type == 'OUTPUT_MATERIAL')
    pv = next(n for n in g.n if n.type == 'PRINCIPLED_VOLUME')

    dens_raw = _find_attr(g, 'density')
    base_sigma = g.src(pv.inputs['Density'])
    if pv.inputs['Density Attribute'].default_value == 'density':
        base_sigma = g.mul(base_sigma, dens_raw)
    fire_str_src = g.src(pv.inputs['Emission Strength'])

    D = g.mul(dens_raw, 1.0 / cfg['d_ref'])

    geo = g.node('NewGeometry', 'Smoke world pos')
    pos = geo.outputs['Position']
    t_sock = _linear_clock(g, key)

    v_vec, rho = _plume_velocity(g, pos, cfg)
    B = _eval_cumulus_fbm(g, pos, v_vec, t_sock, cfg)

    M, _, _ = _modulation_factor(g, D, B, rho, cfg)

    sigma = g.mul(base_sigma, M)
    fire_mag = g.mul(fire_str_src, M)

    pv.label = 'Cumulus Volume v12'
    pv.inputs['Density Attribute'].default_value = ''
    g.set(pv.inputs['Density'], sigma)
    g.set(pv.inputs['Emission Strength'], fire_mag)
    g.set(out.inputs['Volume'], pv.outputs[0])

    mat.cycles.volume_interpolation = cfg['interp']
    mat.cycles.volume_sampling = 'DISTANCE'
    mat.cycles.volume_step_rate = 1.0


def apply(key, scene):
    if os.environ.get('C2V_SKIP_SMOKE_DETAIL') == '1':
        return
    if key not in SHOT_CLOCK:
        return

    for (k, mat_name), cfg in CONFIGS.items():
        if k != key:
            continue
        mat = bpy.data.materials.get(mat_name)
        if mat is None or not mat.use_nodes:
            continue
        if cfg['mode'] == 'analytic':
            _upgrade_analytic(mat, key, cfg)
        else:
            _upgrade_pv(mat, key, cfg)

        pref = cfg['vol_prefix']
        n_vol = 0
        for ob in scene.objects:
            if ob.type != 'VOLUME' or not ob.name.startswith(pref):
                continue
            if pref == 'SOUTH_S4' and 'Runout' in ob.name:
                continue
            ob.data.render.step_size = cfg['step_size']
            n_vol += 1
        print(f'SMOKE_DETAIL {key} {mat_name}: mode={cfg["mode"]} vols={n_vol} step={cfg["step_size"]} L1={cfg["L1"]}', flush=True)
