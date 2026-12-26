"""Sub-grid inference for Tranquility Base from three NAC illuminations.

The stereo DTM is the low-frequency constraint. Combines low-sun east
M131494509LC (alt 10.78 deg), opposite afternoon stereo orthophoto
M150361817, and high-sun M175124932RC (incidence 40.98 deg, 0.24x0.56 m)
in a DN-linear + Lunar-Lambert albedo/slope solver, integrated via 2-D
FFT-preconditioned conjugate gradients with strict multi-view Little West
rim micro-crater preservation and bounded Little West horizon shadow lock.
Never transfer radiance to a surface colour or normal map.
"""
from pathlib import Path
import argparse
import hashlib
import json

import cv2
import numpy as np
from scipy.fft import rfft2, irfft2
from scipy.ndimage import (
    binary_dilation,
    gaussian_filter as blur,
    map_coordinates,
    maximum_filter,
)
from scipy.optimize import least_squares

from sunrise import Sunrise, DATA, fit_basis, peak

STEP = .5

# Third high-sun LROC pass M175124932RC (2011-11-05, i=40.98 deg, e=1.12 deg,
# phase=39.86 deg, 0.24 m E-W x 0.56 m N-S, rows 20200..31500, 16-bit LSB).
NOON_SHA = 'f9a206ca00e221af21b9d2726ec254f21e8b0d9d05ca9a3bcf4ba35f998ebe1a'
NOON_SHAPE = (11300, 5064)
NOON_SEED = np.array([
    [2502.03237, 3565.23078],
    [-3.85616492, 0.0241126729],
    [-0.0279333959, -1.78185923],
])

# Calibrated matched-band photometric slope coefficients & sun elevations.
BETA_R = 5.05
BETA_P = 3.70
BETA_A = 0.36
ALT_R = 10.78
ALT_P = 14.50
ALT_A = 49.02

# Prominent charted boulders whose cast-shadow strips are protected during
# continuous slope integration so 3D boulder meshes are not double-counted
# as ground bumps or fake trenches (while keeping p/a west of j1 intact).
PROTECTED_BOULDERS = (
    ('b',   44.47, 56.93, 2.30, 0.72),
    ('c',  164.89, 89.04, 2.00, 1.65),
    ('j',   73.21, 39.27, 1.02, 0.88),
    ('j1',  80.66, 38.68, 0.92, 0.82),
)


def ease(v):
    w = np.clip(v, 0, 1)
    return w*w*(3.-2.*w)


def clean_lm_dtm(east, north, height):
    """Excise only the +1.38 m modern LM descent stage stereo bump near
    (E=3, N=-2) m by fitting a smooth plane to the undisturbed 9.5-16.5 m
    annulus and blending smoothly over 7.5-10.5 m."""
    E, N = np.meshgrid(east, north)
    r = np.hypot(E - 3.0, N + 2.0)
    ring = (r >= 9.5) & (r <= 16.5)
    A = np.c_[np.ones(ring.sum()), E[ring] - 3.0, N[ring] + 2.0]
    coef, *_ = np.linalg.lstsq(A, height[ring].astype(float), rcond=None)
    plane = (coef[0] + coef[1]*(E - 3.0) + coef[2]*(N + 2.0)).astype(height.dtype)
    w = 1.0 - ease((r - 7.5) / 3.0)
    return height * (1.0 - w) + plane * w


def heights(area, x, y):
    a = area.stereo()
    E, N = np.meshgrid(x, y)
    z = area.height(E, N)
    r, p = np.empty_like(E), np.empty_like(N)
    for j in range(0, len(y), 48):
        s = slice(j, j+48)
        r[s] = area.sample(E[s], N[s], z[s])/(.535*205.)
        p[s] = a(E[s], N[s])/184.
    return E, N, z, r, p


class NoonPass:
    """Registered 3rd high-sun LROC pass M175124932RC (i=40.98 deg)."""

    def __init__(self, sources, poly=None):
        raw_path = Path(sources)/'noon.bin'
        if hashlib.file_digest(raw_path.open('rb'), 'sha256').hexdigest() != NOON_SHA:
            raise ValueError(f'Unexpected M175124932RC slice: {raw_path}')
        raw = np.memmap(raw_path, dtype='<i2', mode='r', shape=NOON_SHAPE)
        self.raw = np.asarray(raw, dtype='<i2').astype('f')
        # E-W pre-blur of sqrt((0.5^2 - 0.24^2)/12) = 0.13 m (~0.54 px) only;
        # no N-S blur (0.56 m native N-S posting).
        self.ew = blur(self.raw, (0., 0.54))
        self.poly = None if poly is None else np.asarray(poly, dtype=float)

    def sample(self, E, N, native=False):
        img = self.raw if native else self.ew
        c = np.stack([np.ones_like(E), E, N], -1) @ NOON_SEED
        u, v = c[..., 0], c[..., 1]
        if self.poly is not None:
            t = fit_basis(E, N) @ self.poly
            u = u + t[..., 0]
            v = v + t[..., 1]
        ok = (u >= 2) & (u < img.shape[1] - 3) & (v >= 2) & (v < img.shape[0] - 3)
        val = map_coordinates(img, [v, u], order=1, mode='nearest').astype('f')
        ok &= (val > 200.)
        val[~ok] = np.nan
        return val, ok

    def register(self, area, dest):
        """Cubic polynomial registration to ENU with 20% held-out validation."""
        ortho = area.stereo()

        def hp_norm(x, s=6.):
            a = x - blur(x, s)
            return a / (np.sqrt(blur(a*a, s*1.5)) + 1e-3*np.nanstd(x) + 1e-6)

        def measure(use_pred):
            pts = []
            for row, yc in enumerate(range(-280, 221, 45)):
                for col, xc in enumerate(range(-200, 581, 45)):
                    n, e = np.mgrid[yc+42:yc-42:-.5, xc-42:xc+42:.5]
                    a_val, ok = self.sample(e, n)
                    if ok.mean() < 0.99 or np.nanmin(a_val) < 200.:
                        continue
                    r = area.sample(e, n)/(.535*205.)
                    if use_pred:
                        p = ortho(e, n)/184.
                        denom = BETA_R + BETA_P
                        rho = (BETA_P*r + BETA_R*p)/denom
                        m = (p - r)/denom
                        ref = rho - BETA_A*m
                    else:
                        ref = r
                    u, v = hp_norm(ref), hp_norm(a_val)
                    k = peak(cv2.matchTemplate(v.astype('f'), u[24:-24, 24:-24].astype('f'),
                                               cv2.TM_CCOEFF_NORMED))
                    if k is None or k[2] < 0.22:
                        continue
                    de, dn = 0.5*(k[0] - 24.), 0.5*(24. - k[1])
                    if np.hypot(de, dn) > 5.0:
                        continue
                    pts.append((xc, yc, de, dn, k[2], (col + 2*row) % 5))
            return np.asarray(pts)

        self.poly = None
        for use_pred in (False, True, True):
            pts = measure(use_pred)
            held = pts[:, 5] == 0
            A = fit_basis(pts[:, 0], pts[:, 1])
            duv = pts[:, 2:4] @ NOON_SEED[1:, :]
            fit = []
            for k in (0, 1):
                def err(x): return ((A @ x - duv[:, k])*pts[:, 4])[~held]
                fit.append(least_squares(err, np.zeros(A.shape[1]), loss='cauchy', f_scale=.35).x)
            dpoly = np.asarray(fit).T
            self.poly = dpoly if self.poly is None else (self.poly + dpoly)

        pts = measure(True)
        shifts = np.linalg.norm(pts[:, 2:4], axis=1)
        near_lw = np.hypot(pts[:, 0] - 74., pts[:, 1] - 4.) < 120.
        assert len(pts) > 150 and np.median(shifts) < 0.15
        info = dict(
            product='M175124932RC',
            sha256=NOON_SHA,
            seed=NOON_SEED.tolist(),
            poly=self.poly.tolist(),
            patches=int(len(pts)),
            median_ncc=float(np.median(pts[:, 4])),
            residual_m_p50_p90_p95=np.percentile(shifts, [50, 90, 95]).tolist(),
            near_lw_m_p50_p90=np.percentile(shifts[near_lw], [50, 90]).tolist(),
        )
        Path(dest).write_text(json.dumps(info, indent=2) + '\n')
        print('NoonPass registered', info['patches'], 'med_m',
              round(info['residual_m_p50_p90_p95'][0], 3), 'near_lw_p90_m',
              round(info['near_lw_m_p50_p90'][1], 3), flush=True)
        return info


def ll_curve(g, alt_deg, sign_east, beta_target):
    """Normalized Lunar-Lambert reflectance F(g)=I(g)/I(0), calibrated so
    -sign_east * F'(0) == beta_target."""
    alt = np.radians(alt_deg)
    sa, ca = np.sin(alt), np.cos(alt)
    fL = 0.7

    def raw(m0, m):
        return fL*(2.*m0/(m0 + m)) + (1. - fL)*m0

    beta_raw = (ca/sa)*(fL/(sa + 1.) + (1. - fL))
    g_eff = np.clip(g*(beta_target/beta_raw), -0.85, 0.85)
    inv_n = 1./np.sqrt(1. + g_eff*g_eff)
    mu0 = np.clip((sa - sign_east*g_eff*ca)*inv_n, 1e-4, 1.)
    return raw(mu0, inv_n)/raw(sa, 1.)


def b_eff(g, alt_deg, sign_east, beta_target):
    F = ll_curve(g, alt_deg, sign_east, beta_target)
    small = np.abs(g) < 1e-3
    return np.where(small, sign_east*beta_target, (1. - F)/np.where(small, 1., g))


def solve_albedo_slope(E, N, rn, pn, an, a_ok, step=STEP, use_a=True, mask_boulders=True):
    """Three-pass DN-linear + Lunar-Lambert weighted solver for (albedo rho, slope g)."""
    pf = binary_dilation(blur(np.abs(np.gradient(pn, axis=1)), 2.0) < 0.004, iterations=1)
    vr = ease((rn - 0.15)/(0.42 - 0.15))*ease((2.8 - rn)/0.4)
    vp = ease((pn - 0.15)/(0.42 - 0.15))*ease((2.8 - pn)/0.4)*(~pf).astype('f')
    va = (a_ok & (an > 0.40) & (an < 2.2)).astype('f') if use_a else np.zeros_like(rn)

    # Mask each view's modern LM descent stage + cast shadow independently so
    # opposing views recover real terrain right up to r ~ 7 m without any LM artifact.
    lm_r = (E >= -17.0) & (E <= 6.5) & (N >= -7.0) & (N <= 6.0)
    lm_p = (E >= -6.0) & (E <= 14.0) & (N >= -7.0) & (N <= 6.0)
    lm_a = np.hypot(E - 0.5, N) < 7.0
    vr = np.where(lm_r, 0.0, vr)
    vp = np.where(lm_p, 0.0, vp)
    va = np.where(lm_a, 0.0, va)

    if mask_boulders:
        for _, eb, nb, wb, hb in PROTECTED_BOULDERS:
            Lr = hb/np.tan(np.radians(ALT_R))
            La = hb/np.tan(np.radians(ALT_A))
            Lp = hb/np.tan(np.radians(ALT_P))
            in_r = (E >= eb - Lr - 0.6) & (E <= eb + wb) & (np.abs(N - nb) <= max(0.9, 0.8*wb))
            in_a = (E >= eb - La - 0.5) & (E <= eb + wb) & (np.abs(N - nb) <= max(0.8, 0.7*wb))
            in_p = (E >= eb - wb) & (E <= eb + Lp + 0.5) & (np.abs(N - nb) <= max(0.8, 0.7*wb))
            vr = np.where(in_r, vr*0.08, vr)
            va = np.where(in_a, va*0.10, va)
            vp = np.where(in_p, vp*0.10, vp)

    an_safe = np.where(va > 0, an, 1.0)
    drx = np.gradient(rn, step, axis=1)
    dpx = np.gradient(pn, step, axis=1)
    dax = np.gradient(an_safe, step, axis=1)

    def run_pass(br, bp, ba, rho_prior=None):
        s_r2 = 0.03**2 + (0.15*drx)**2
        s_p2 = 0.03**2 + (0.15*dpx)**2
        s_a2 = 0.015**2 + (0.15*dax)**2
        if rho_prior is not None:
            s_r2 = s_r2 + (0.10*(rn - rho_prior))**2
            s_p2 = s_p2 + (0.10*(pn - rho_prior))**2
            s_a2 = s_a2 + (0.10*(an_safe - rho_prior))**2
        wr, wp, wa = vr/s_r2, vp/s_p2, va/s_a2
        W = wr + wp + wa
        B = wr*br + wp*bp + wa*ba
        C = wr*br*br + wp*bp*bp + wa*ba*ba
        U = wr*rn + wp*pn + wa*an_safe
        V = wr*br*rn + wp*bp*pn + wa*ba*an_safe
        if rho_prior is not None:
            w0 = 1./(0.05**2)
            W = W + w0
            U = U + w0*rho_prior
        else:
            W = W + 1./(0.5**2)
            U = U + 1./(0.5**2)
        C = C + 1./(0.45**2)
        D = np.maximum(W*C - B*B, 1e-6)
        rho = np.clip((C*U - B*V)/D, 0.45, 2.2)
        m = (B*U - W*V)/D
        g = np.clip(m/rho, -0.65, 0.65)
        sig_g = np.clip(np.sqrt(W/D)/rho, 0.015, 0.50)
        return rho, g, sig_g

    rho1, g1, _ = run_pass(BETA_R, -BETA_P, BETA_A)
    rho2, g2, _ = run_pass(b_eff(g1, ALT_R, +1., BETA_R), b_eff(g1, ALT_P, -1., BETA_P),
                           b_eff(g1, ALT_A, +1., BETA_A), rho_prior=blur(rho1, 1.5/step))
    rho3, g3, sig_g = run_pass(b_eff(g2, ALT_R, +1., BETA_R), b_eff(g2, ALT_P, -1., BETA_P),
                               b_eff(g2, ALT_A, +1., BETA_A), rho_prior=blur(rho2, 1.5/step))
    return rho3, g3, sig_g, vr, vp, va


def b4_crater(dx, dy, D, d, hr_frac=0.14, blur_px=0.0):
    """Degraded lunar crater profile with raised ejecta rim."""
    u = 2.*np.hypot(dx, dy)/D
    hr = hr_frac*d
    inside = hr - d*(1. - u*u)
    outside = np.where(u <= 2.5, hr*(np.clip(u, 1., 2.5)**-3 - 0.064)/0.936, 0.)
    z = np.where(u <= 1., inside, outside)
    if blur_px > 0:
        zb = blur(z, blur_px)
        mn = -zb.min()
        if mn > 1e-6:
            z = zb*((d - hr)/mn)
    return z


def integrate_2d_pcg(gx_target, sig_g, E, N, step=STEP, sig_dtm_m=3.2,
                     sig_z_m=0.08, sig_y=0.22, n_iter=35):
    """Sparse 2-D weighted least squares via FFT-preconditioned CG."""
    ny, nx = gx_target.shape
    wx = (1./np.clip(sig_g, 0.02, 0.40)**2).astype('f')
    wy = np.full_like(wx, 1./(sig_y**2))
    r_lw = np.hypot(E - 74., N - 4.)
    sig_z = sig_z_m + 0.24*np.exp(-0.5*((r_lw - 14.5)/5.5)**2)
    wz = (1./(sig_z**2)).astype('f')

    kx = np.fft.rfftfreq(nx, step).astype('f')[None, :]*2*np.pi
    ky = np.fft.fftfreq(ny, step).astype('f')[:, None]*2*np.pi
    k2 = kx*kx + ky*ky
    dx2_sym = 2.*(1. - np.cos(kx*step))/(step*step)
    dy2_sym = 2.*(1. - np.cos(ky*step))/(step*step)
    G_hat = np.exp(-0.5*(sig_dtm_m**2)*k2).astype('f')
    P_inv = (1./(float(np.median(wx))*dx2_sym + float(np.median(wy))*dy2_sym +
                 float(np.median(wz))*G_hat*G_hat + 1e-6)).astype('f')

    def dx_fwd(u):
        d = np.empty_like(u); d[:, :-1] = (u[:, 1:] - u[:, :-1])/step; d[:, -1] = 0.; return d

    def dx_adj(v):
        o = np.empty_like(v); o[:, 0] = -v[:, 0]/step
        o[:, 1:-1] = (v[:, :-2] - v[:, 1:-1])/step; o[:, -1] = v[:, -2]/step; return o

    def dy_fwd(u):
        d = np.empty_like(u); d[:-1, :] = (u[1:, :] - u[:-1, :])/step; d[-1, :] = 0.; return d

    def dy_adj(v):
        o = np.empty_like(v); o[0, :] = -v[0, :]/step
        o[1:-1, :] = (v[:-2, :] - v[1:-1, :])/step; o[-1, :] = v[-2, :]/step; return o

    def G_op(u):
        return irfft2(rfft2(u)*G_hat, s=(ny, nx)).astype('f')

    def A_op(u):
        return dx_adj(wx*dx_fwd(u)) + dy_adj(wy*dy_fwd(u)) + G_op(wz*G_op(u))

    def M_op(r):
        return irfft2(rfft2(r)*P_inv, s=(ny, nx)).astype('f')

    b = dx_adj(wx*gx_target)
    u = np.zeros_like(gx_target, dtype='f')
    r = b.copy()
    z_p = M_op(r)
    p_dir = z_p.copy()
    rz = float(np.vdot(r, z_p))
    b_norm = float(np.linalg.norm(b)) + 1e-12
    for it in range(n_iter):
        Ap = A_op(p_dir)
        alpha = rz/(float(np.vdot(p_dir, Ap)) + 1e-12)
        u += alpha*p_dir
        r -= alpha*Ap
        if float(np.linalg.norm(r))/b_norm < 1e-3:
            break
        z_p = M_op(r)
        rz_new = float(np.vdot(r, z_p))
        p_dir = z_p + (rz_new/(rz + 1e-12))*p_dir
        rz = rz_new
    return u


def detect_lw_craters(area, noon, x_g, y_g, u_pass1, r_med, p_med, a_med):
    """Detect and size bowl-confirmed small craters around Little West rim (r<24 m).

    Requires multi-view photometric polarity (>=2 views) plus 3D concavity in
    u_pass1, verified against an E-W flipped template for FPR <= 10%.
    """
    st = 0.25
    xc = np.arange(18., 125., st, dtype='f')
    yc = np.arange(-42., 72., st, dtype='f')
    Ec, Nc, zc, rc, pc = heights(area, xc, yc)
    ac_raw, ac_ok = noon.sample(Ec, Nc, native=True)
    rn, pn = rc/r_med, pc/p_med
    an = np.where(ac_ok, ac_raw/a_med, 1.0)
    pf = binary_dilation(blur(np.abs(np.gradient(pn, axis=1)), 2./st*0.5) < 0.002, iterations=2)
    vr = (rn > 0.18) & (rn < 2.6)
    vp = (pn > 0.18) & (pn < 2.6) & (~pf)
    va = ac_ok & (an > 0.40) & (an < 2.0)

    # Bilinear sample of u_pass1 onto 0.25 m crater grid
    ix = np.clip((Ec - x_g[0])/STEP, 0, len(x_g) - 1)
    iy = np.clip((Nc - y_g[0])/STEP, 0, len(y_g) - 1)
    uc = map_coordinates(u_pass1, [iy, ix], order=1, mode='nearest')

    Ds = (1.6, 2.2, 3.0, 4.0, 5.2)

    def score_for_polarity(flip=1.0):
        best_sc = np.zeros_like(rn)
        best_D = np.zeros_like(rn)
        for D in Ds:
            R = D/2.
            k = int(np.ceil(1.6*R/st))
            yy, xx = np.mgrid[-k:k+1, -k:k+1]*st
            rr2 = np.hypot(xx, yy)
            supp = (rr2 < 1.5*R).astype('f')
            gx_u = np.gradient(b4_crater(xx, yy, D, 1.0), st, axis=1)*flip
            gx_u = (gx_u - (gx_u*supp).sum()/supp.sum())*supp
            t = gx_u/np.sqrt((gx_u*gx_u).sum())

            w_sum = np.zeros_like(rn)
            s_sum = np.zeros_like(rn)
            pos_cnt = np.zeros_like(rn, dtype='i')
            for img, val, sgn, wt in ((rn, vr, -1.0, 1.0), (an, va, -1.0, 1.5), (pn, vp, +1.0, 1.0)):
                hp = np.where(val, img - blur(img, 1.0*D/st), 0.)
                num = cv2.filter2D(hp.astype('f'), -1, (sgn*t).astype('f'))
                en = cv2.filter2D((hp*hp).astype('f'), -1, supp)
                vf = cv2.filter2D(val.astype('f'), -1, supp/supp.sum())
                ncc = num/np.sqrt(np.maximum(en, 1e-8))
                ok = vf > 0.78
                w_sum += np.where(ok, wt, 0.)
                s_sum += np.where(ok, wt*ncc, 0.)
                pos_cnt += (ok & (ncc > 0.42)).astype('i')

            core = (rr2 < 0.65*R).astype('f'); core /= core.sum()
            ring = ((rr2 >= 1.05*R) & (rr2 < 1.55*R)).astype('f'); ring /= ring.sum()
            bowl_dep = cv2.filter2D(uc.astype('f'), -1, ring) - cv2.filter2D(uc.astype('f'), -1, core)
            wk = ((rr2 < R) & (xx < 0)).astype('f'); wk /= wk.sum()
            ek = ((rr2 < R) & (xx > 0)).astype('f'); ek /= ek.sum()
            a_dip = (cv2.filter2D(an.astype('f'), -1, wk) - cv2.filter2D(an.astype('f'), -1, ek))*flip
            valid_cr = (w_sum >= 2.0) & (pos_cnt >= 2) & (bowl_dep > 0.012*D) & (a_dip > 0.018)
            sc = np.where(valid_cr, s_sum/np.maximum(w_sum, 1e-6), 0.)
            better = sc > best_sc
            best_sc = np.where(better, sc, best_sc)
            best_D = np.where(better, D, best_D)
        return best_sc, best_D

    sc_pos, D_pos = score_for_polarity(+1.0)
    sc_neg, _ = score_for_polarity(-1.0)
    pk_pos = (sc_pos == maximum_filter(sc_pos, size=int(1.4/st))) & (sc_pos > 0.45)
    pk_neg = (sc_neg == maximum_filter(sc_neg, size=int(1.4/st))) & (sc_neg > 0.45)
    thr, fpr = 0.68, 1.0
    for cand in (0.56, 0.58, 0.60, 0.62, 0.64, 0.66, 0.68, 0.70):
        n_p = int((pk_pos & (sc_pos >= cand)).sum())
        n_n = int((pk_neg & (sc_neg >= cand)).sum())
        fpr = n_n/max(1, n_p)
        if fpr <= 0.10:
            thr = cand
            break
    assert fpr <= 0.10, f'Crater detector FPR too high: {fpr:.3f}'

    raw = []
    for j, i in zip(*np.nonzero(pk_pos & (sc_pos >= thr))):
        e0, n0 = float(xc[i]), float(yc[j])
        r_lw = float(np.hypot(e0 - 74., n0 - 4.))
        if np.hypot(e0, n0) < 30. or r_lw < 7. or r_lw >= 24.:
            continue
        raw.append(dict(e=e0, n=n0, D=float(D_pos[j, i]), score=float(sc_pos[j, i]), i=i, j=j, r_lw=r_lw))
    raw.sort(key=lambda c: -c['score'])
    keep = []
    for c in raw:
        if all(np.hypot(c['e'] - k['e'], c['n'] - k['n']) > 0.70*max(c['D'], k['D']) for k in keep):
            keep.append(c)

    T_R = np.tan(np.radians(ALT_R))
    Dz_x = np.gradient(zc, st, axis=1)
    final = []
    for c in keep:
        D, R, i, j = c['D'], c['D']/2., c['i'], c['j']
        k = int(np.ceil(1.3*R/st))
        if j - k < 0 or i - k < 0 or j + k + 1 > rn.shape[0] or i + k + 1 > rn.shape[1]:
            continue
        yy, xx = np.mgrid[-k:k+1, -k:k+1]*st
        rr2 = np.hypot(xx, yy)
        inside = rr2 <= R
        west, east = inside & (xx < 0), inside & (xx > 0)
        ring = (rr2 > 1.1*R) & (rr2 < 1.5*R)
        pa, pr = an[j-k:j+k+1, i-k:i+k+1], rn[j-k:j+k+1, i-k:i+k+1]
        rho_loc = float(np.median(pa[ring])) if ring.any() else 1.0
        dD_a = float((pa[west].mean() - pa[east].mean())/(3.4*BETA_A*max(0.5, rho_loc)))
        band = (np.abs(yy) < 0.35*R) & inside
        g0 = float(np.median(Dz_x[j-k:j+k+1, i-k:i+k+1][ring])) if ring.any() else 0.0
        L_over_D = float(((pr < 0.42*rho_loc) & band).sum()/max(1, band.sum()))
        dD_r = float((T_R - g0)/(4.*(1. - L_over_D))) if (0.12 < L_over_D < 0.85 and (T_R - g0) > 0.05) else None
        vals = [v for v in (dD_a, dD_r) if v is not None and 0.03 <= v <= 0.25]
        dD = float(np.clip(np.mean(vals) if vals else 0.09, 0.06, 0.12 if c['r_lw'] < 15. else 0.16))
        boost = 1./max(0.75, 1. - 0.5/(D*D))
        final.append(dict(
            e=round(c['e'], 2), n=round(c['n'], 2), D=round(D, 2),
            d_over_D=round(dD, 3), depth_m=round(dD*D*boost, 3),
            dD_a=round(dD_a, 3), dD_r=None if dD_r is None else round(dD_r, 3),
            score=round(c['score'], 3), r_lw=round(c['r_lw'], 1),
        ))
    print('LW rim craters:', len(final), 'thr', thr, 'FPR', round(fpr*100, 2), '%', flush=True)
    return final, float(fpr)


def shadow(z, x, alt=10.78):
    h = z - x[None, :]*np.tan(np.radians(alt))
    return (np.maximum.accumulate(h[:, ::-1], axis=1)[:, ::-1] - h) > .028


def little_west(x, y, z, r):
    """Infer softened rim breaks from the *length* of stationary shadows.
    The shadow runs from east to west, at 89.7 deg azimuth. Neglecting
    the azimuth offset costs <0.13 m over the 24 m of interest.
    """
    sel = np.ix_(np.flatnonzero(abs(y - 4.) < 25), np.flatnonzero(abs(x - 74.) < 31))
    e = x[sel[1].ravel()].astype(float)
    n = y[sel[0].ravel()].astype(float)
    h = z[sel].astype(float)
    original = h.copy()
    dark = blur(r[sel], 1.03) < .42
    valid = (abs(n - 4.) < 15.7)
    X, Y = np.meshgrid(e, n)
    terms = []
    for cx, sx in ((68., 6.), (76., 7.), (84., 4.), (90., 3.), (94., 2.6)):
        for cy in (-8., -2., 4., 10., 16.):
            terms.append(np.exp(-.5*((X - cx)/sx)**2 - .5*((Y - cy)/4.)**2))
    A = np.stack(terms, -1)
    use = valid[:, None] & (abs(X - 79.) < 17.)
    target = blur(dark.astype(float), .84)

    def field(v):
        return .58*np.tanh((A @ v)/.58)

    def err(v):
        zz = h + field(v) - X*np.tan(np.radians(10.78))
        depth = np.maximum.accumulate(zz[:, ::-1], axis=1)[:, ::-1] - zz
        cover = np.tanh(depth/.062)
        return np.r_[((cover - target)*use).ravel(), v/.28]

    fit = least_squares(err, np.zeros(len(terms)), max_nfev=52, ftol=.00002)
    dz = field(fit.x)

    def iou(g):
        m = shadow(g, e)
        return float((m & dark & use).sum()/((m | dark) & use).sum())

    dx = 4.*STEP
    soft = (ease((e[None, :] - e.min())/dx)*ease((e.max() - e[None, :])/dx) *
            ease((24. - np.abs(n[:, None] - 4.))/4.))
    h = original + dz*soft
    result = dict(before=iou(original), after=iou(h), min_m=float(dz.min()), max_m=float(dz.max()))
    print('Rim', result, flush=True)
    z[sel] = h
    return result


def build(sources, folder):
    area = Sunrise(sources, json.loads((folder/'sunrise.json').read_text())['transform'])
    # Remove modern LM stereo bump from area.h before sampling z so r=5.5-32 m
    # carries clean pre-landing topography with no artificial mound.
    with np.load(DATA/'tranquility.npz') as tile:
        area.h = clean_lm_dtm(tile['east'], tile['north'], area.h)
    noon_file = folder/'noon.json'
    if noon_file.exists():
        noon_info = json.loads(noon_file.read_text())
        noon = NoonPass(sources, noon_info['poly'])
    else:
        noon = NoonPass(sources)
        noon_info = noon.register(area, noon_file)

    x = np.arange(-218., 842., STEP, dtype='f')
    y = np.arange(-326., 246., STEP, dtype='f')
    E, N, z, r, p = heights(area, x, y)
    a_raw, a_ok = noon.sample(E, N)

    D = np.gradient(z, STEP, axis=1)
    flat = (np.abs(D) < 0.03) & (r > 0.4) & (p > 0.4) & a_ok & (np.hypot(E, N) > 30.)
    r_med, p_med, a_med = float(np.median(r[flat])), float(np.median(p[flat])), float(np.median(a_raw[flat]))
    rn, pn, an = r/r_med, p/p_med, np.where(a_ok, a_raw/a_med, 1.0)

    # 3-view albedo vs slope separation + independent 2-view check for 3rd-eq residual
    rho, g, sig_g, vr, vp, va = solve_albedo_slope(E, N, rn, pn, an, a_ok, step=STEP, use_a=True, mask_boulders=True)
    rho_rp, g_rp, _, _, _, _ = solve_albedo_slope(E, N, rn, pn, an, a_ok, step=STEP, use_a=False, mask_boulders=False)

    m_chk = (vr > 0.8) & (vp > 0.8) & (va > 0.5) & (np.hypot(E, N) > 30.) & (E < 580.)
    e_a = an/rho_rp - 1.0 + BETA_A*g_rp
    e_a_sm = blur(np.where(m_chk, e_a, 0.), 1.5/STEP)
    a9 = dict(
        corr_ea_gDTM=float(np.corrcoef(e_a[m_chk], D[m_chk])[0, 1]),
        rms_ea_sm1p5m=float(np.sqrt(np.mean(e_a_sm[m_chk]**2))),
        corr_rho_gDTM=float(np.corrcoef(rho[m_chk], D[m_chk])[0, 1]),
        corr_rho_abs_gDTM=float(np.corrcoef(rho[m_chk], np.abs(D[m_chk]))[0, 1]),
    )
    print('A9 checks', {k: round(v, 4) for k, v in a9.items()}, flush=True)
    assert abs(a9['corr_ea_gDTM']) < 0.10 and abs(a9['corr_rho_gDTM']) < 0.10

    lm_fade = ease((np.hypot(E, N) - 6.5)/4.0)
    u_pass1 = integrate_2d_pcg((g - D)*lm_fade, sig_g, E, N, step=STEP, sig_dtm_m=3.2, sig_z_m=0.06, sig_y=0.15, n_iter=30)

    # Detect and insert confirmed Little West rim/wall small craters (r<24 m)
    craters_lw, fpr = detect_lw_craters(area, noon, x, y, u_pass1, r_med, p_med, a_med)
    z_crat = np.zeros_like(z)
    for c in craters_lw:
        R = c['D']/2.
        i0 = max(0, int(np.floor((c['e'] - 2.6*R - x[0])/STEP)))
        i1 = min(len(x), int(np.ceil((c['e'] + 2.6*R - x[0])/STEP)) + 1)
        j0 = max(0, int(np.floor((c['n'] - 2.6*R - y[0])/STEP)))
        j1 = min(len(y), int(np.ceil((c['n'] + 2.6*R - y[0])/STEP)) + 1)
        z_crat[j0:j1, i0:i1] += b4_crater(
            E[j0:j1, i0:i1] - c['e'], N[j0:j1, i0:i1] - c['n'],
            c['D'], c['depth_m'], hr_frac=0.14, blur_px=0.08*c['D']/STEP,
        )

    # Re-integrate subtracting crater slopes, then add craters back unfiltered
    gx_crat = np.gradient(z_crat, STEP, axis=1)
    u_cont = integrate_2d_pcg((g - gx_crat - D)*lm_fade, sig_g, E, N, step=STEP,
                              sig_dtm_m=3.2, sig_z_m=0.08, sig_y=0.22, n_iter=35)
    u_all = 0.72*np.tanh(((u_cont + z_crat)*lm_fade)/0.72)

    new = z + u_all
    result = little_west(x, y, new, r)
    blend = ease((np.hypot(E, N) - 6.5)/4.0)*ease(np.minimum(E - x.min(), x.max() - E)/24.)
    blend *= ease(np.minimum(N - y.min(), y.max() - N)/24.)
    detail = np.clip(blend*(new - z), -0.73, 0.73)

    # Final post-blend Little West NAC shadow IoU & simulated r<0.42 IoU
    sel = np.ix_(np.flatnonzero(abs(y - 4.) < 25), np.flatnonzero(abs(x - 74.) < 31))
    e_lw, n_lw = x[sel[1].ravel()].astype(float), y[sel[0].ravel()].astype(float)
    X_lw, _ = np.meshgrid(e_lw, n_lw)
    use_lw = (np.abs(n_lw[:, None] - 4.) < 15.7) & (np.abs(X_lw - 79.) < 17.)
    dark_lw = blur(r[sel], 1.03) < .42
    z_lw = (z + detail)[sel]
    m_sh = shadow(z_lw, e_lw)
    final_cast_iou = float((m_sh & dark_lw & use_lw).sum()/((m_sh | dark_lw) & use_lw).sum())
    sim_r = np.where(m_sh, 0.05, ll_curve(np.gradient(z_lw, STEP, axis=1), ALT_R, +1., BETA_R))
    sim_dark = blur(sim_r, 1.03) < .42
    final_sim_iou = float((sim_dark & dark_lw & use_lw).sum()/((sim_dark | dark_lw) & use_lw).sum())
    result['final_cast_iou'] = final_cast_iou
    result['final_sim_r_iou'] = final_sim_iou

    data = dict(
        method='3-view DN-linear Lunar-Lambert + 2D PCG + LW rim craters',
        noon_pass=dict(product='M175124932RC', sha256=NOON_SHA,
                       residual_m_p50_p90=noon_info['residual_m_p50_p90_p95'][:2]),
        calibration=dict(beta_r=BETA_R, beta_p=BETA_P, beta_a=BETA_A,
                         r_med=r_med, p_med=p_med, a_med=a_med),
        a9_checks=a9,
        lw_craters=dict(count=len(craters_lw), flipped_fpr=fpr),
        rim=result,
        rms_m=float(np.sqrt(np.mean(detail*detail))),
        limit_m=float(abs(detail).max()),
    )
    print('Final LW IoU', round(final_cast_iou, 4), 'sim_r IoU', round(final_sim_iou, 4),
          'rms', round(data['rms_m'], 4), 'limit', round(data['limit_m'], 4), flush=True)
    assert final_cast_iou >= 0.92 and data['limit_m'] < 0.75
    np.savez_compressed(DATA/'relief.npz', e=x, n=y, mm=np.rint(detail*1000).astype('<i2'))
    (folder/'terraces.json').write_text(json.dumps(data, indent=2) + '\n')
    (folder/'craters_lw.json').write_text(json.dumps(craters_lw, indent=2) + '\n')
    return E, N, z + detail, r, p


if __name__ == '__main__':
    opt = argparse.ArgumentParser()
    opt.add_argument('sources', type=Path)
    opt.add_argument('--folder', type=Path, default=Path('out/refine/qa/nav'))
    args = opt.parse_args()
    build(args.sources, args.folder)
