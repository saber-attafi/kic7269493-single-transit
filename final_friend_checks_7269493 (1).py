"""
Decisive combined diagnostic script for KIC 7269493 @ 1244.11 BKJD:
1. 2D grid search U-vs-V on raw SAP (fixing zero-gradient least_squares bug), 15x smeared.
2. Time-detrended Q13 TPF difference image + 3 PSF/background models + 100 random null windows.
3. Full-mission (Q0-Q17) dip (<= -600 ppm) & spike (>= +600 ppm) symmetry scan.
"""
import os
import warnings
import numpy as np
import pandas as pd
import astropy.io.fits as fits
from scipy.optimize import least_squares
from scipy.signal import savgol_filter
from scipy.special import erf

warnings.filterwarnings("ignore")

TPF_PATH = "/tmp/tpf/kplr007269493-2012179063303_lpd-targ.fits.gz"
LLC_DIR = "/tmp/lc/007269493"
LLC_Q13 = os.path.join(LLC_DIR, "kplr007269493-2012179063303_llc.fits")
TC = 1244.11
DUR_H = 3.92
DUR_D = DUR_H / 24.0
HALF_D = 0.5 * DUR_D
CAD_D = 29.424 / 1440.0

KNOWN_P = 1.907810683
KNOWN_T0 = 131.63784


# =====================================================================
# PART 1: 2D GRID SEARCH U-vs-V (15x SMEARED)
# =====================================================================
def smeared_template(t_obs, tc, dur_d, shape="U", n_sub=15):
    offsets = np.linspace(-0.5 * CAD_D, 0.5 * CAD_D, n_sub)
    dt = np.abs((t_obs[:, None] + offsets[None, :]) - tc)
    h = 0.5 * dur_d
    if shape == "U":
        dip = np.where(dt <= h, -1.0, 0.0)
    else:
        dip = -np.clip(1.0 - dt / max(h, 1e-6), 0.0, 1.0)
    return np.mean(dip, axis=1)  # <= 0


def grid_search_uv(t, y, yerr, shape="U"):
    tc_grid = np.linspace(1244.08, 1244.16, 81)
    dur_grid = np.linspace(2.0, 8.0, 121)
    dt_lin = t - TC
    w = 1.0 / (yerr ** 2)
    n = len(t)
    k = 5  # tc, dur_h, depth, c0, c1

    best = None
    for tc in tc_grid:
        for dur_h in dur_grid:
            tmpl = smeared_template(t, tc, dur_h / 24.0, shape=shape, n_sub=15)
            # Design matrix: y ≈ c0 + c1*dt_lin + depth * tmpl  (note: tmpl <= 0, so depth > 0 means dip)
            X = np.column_stack([np.ones(n), dt_lin, tmpl])
            Xw = X * w[:, None]
            XtWX = X.T @ Xw
            try:
                beta = np.linalg.solve(XtWX, Xw.T @ y)
            except np.linalg.LinAlgError:
                continue
            if beta[2] <= 0:
                continue
            resid = y - X @ beta
            chi2 = float(np.sum(w * resid ** 2))
            if best is None or chi2 < best["chi2"]:
                best = dict(
                    shape=shape, tc=float(tc), dur_h=float(dur_h),
                    depth_ppm=float(beta[2]), c0=float(beta[0]), c1=float(beta[1]),
                    chi2=chi2, dof=n - k, chi2_red=chi2 / (n - k),
                    bic=chi2 + k * np.log(n), n=n
                )
    return best


def run_part1():
    print("=== PART 1: 2D GRID SEARCH U-vs-V ON RAW SAP (15x SMEARED) ===")
    with fits.open(LLC_Q13) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        sap = d["SAP_FLUX"].astype(float)
        sap_err = d["SAP_FLUX_ERR"].astype(float)
        q = d["SAP_QUALITY"].astype(int)

    ok_q = np.isfinite(t) & np.isfinite(sap) & np.isfinite(sap_err) & (q == 0)
    med_q = np.nanmedian(sap[ok_q])

    m_win = np.isfinite(t) & np.isfinite(sap) & np.isfinite(sap_err) & (np.abs(t - TC) <= 0.5)
    t_w = t[m_win]
    y_w = (sap[m_win] / med_q - 1.0) * 1e6
    e_w = (sap_err[m_win] / med_q) * 1e6
    q_w = q[m_win]

    # Out-of-transit error rescaling factor (|t - TC| > 0.20 d, q == 0)
    m_oot = (np.abs(t_w - TC) > 0.20) & (q_w == 0)
    X_oot = np.column_stack([np.ones(m_oot.sum()), t_w[m_oot] - TC])
    w_oot = 1.0 / (e_w[m_oot] ** 2)
    beta_oot = np.linalg.solve(X_oot.T @ (X_oot * w_oot[:, None]), (X_oot * w_oot[:, None]).T @ y_w[m_oot])
    chi2_oot = float(np.sum(w_oot * (y_w[m_oot] - X_oot @ beta_oot) ** 2))
    chi2_red_oot = chi2_oot / (m_oot.sum() - 2)
    err_scale = float(np.sqrt(chi2_red_oot))
    print(f"Out-of-transit (|t-tc|>0.20d, q==0, n={m_oot.sum()}): chi2_red={chi2_red_oot:.3f}, err_scale={err_scale:.3f}")

    for label, mask in [
        ("WITH_1244.183 (q==0|8192)", (q_w == 0) | (q_w == 8192)),
        ("EXCL_1244.183 (q==0 only)", (q_w == 0)),
    ]:
        tf, yf, ef = t_w[mask], y_w[mask], e_w[mask]
        for err_lbl, e_use in [("RAW_SAP_ERR", ef), ("RESCALED_ERR", ef * err_scale)]:
            ru = grid_search_uv(tf, yf, e_use, shape="U")
            rv = grid_search_uv(tf, yf, e_use, shape="V")
            dbic = rv["bic"] - ru["bic"]
            dchi2 = rv["chi2"] - ru["chi2"]
            print(f"\n[{label} | {err_lbl}] n={len(tf)}")
            print(f"  U (box): tc={ru['tc']:.4f}, dur_h={ru['dur_h']:.2f}, depth={ru['depth_ppm']:.1f} ppm, "
                  f"chi2={ru['chi2']:.2f}/{ru['dof']} (red={ru['chi2_red']:.3f}), BIC={ru['bic']:.2f}")
            print(f"  V (tri): tc={rv['tc']:.4f}, dur_h={rv['dur_h']:.2f}, depth={rv['depth_ppm']:.1f} ppm, "
                  f"chi2={rv['chi2']:.2f}/{rv['dof']} (red={rv['chi2_red']:.3f}), BIC={rv['bic']:.2f}")
            print(f"  Delta_chi2 (V - U) = {dchi2:+.3f},  Delta_BIC (V - U) = {dbic:+.3f}")


# =====================================================================
# PART 2: TIME-DETRENDED DIFF IMAGE + 3 PSF MODELS + 100 NULL WINDOWS
# =====================================================================
def pix_gauss_2d(ny, nx, x0, y0, sx, sy):
    """Pixel-integrated 2D Gaussian PSF centered at (x0, y0)."""
    x = np.arange(nx)[None, :]
    y = np.arange(ny)[:, None]
    px = 0.5 * (erf((x + 0.5 - x0) / (np.sqrt(2.0) * sx)) - erf((x - 0.5 - x0) / (np.sqrt(2.0) * sx)))
    py = 0.5 * (erf((y + 0.5 - y0) / (np.sqrt(2.0) * sy)) - erf((y - 0.5 - y0) / (np.sqrt(2.0) * sy)))
    return py * px


def fit_direct_psf(I_direct, opt_ap):
    ny, nx = I_direct.shape
    y_obs = I_direct[opt_ap]

    def res(p):
        amp, x0, y0, sx, sy, bg = p
        mod = amp * pix_gauss_2d(ny, nx, x0, y0, sx, sy) + bg
        return mod[opt_ap] - y_obs

    p0 = [float(np.max(y_obs)), 2.35, 1.75, 0.7, 0.7, 0.0]
    lb = [1e3, 1.0, 0.5, 0.25, 0.25, -2000.0]
    ub = [5e5, 4.0, 3.5, 3.0, 3.0, 2000.0]
    r = least_squares(res, p0, bounds=(lb, ub))
    return r.x  # amp, x0, y0, sx, sy, bg


def measure_detrended_diff(t, q, img, opt_ap, tc_val, half_d=HALF_D):
    """Linear per-pixel detrend in 0.25 <= |t - tc_val| <= 1.5 d, evaluate at tc_val."""
    dt = t - tc_val
    m_base = np.isfinite(t) & (q == 0) & (np.abs(dt) >= 0.25) & (np.abs(dt) <= 1.5)
    m_in = np.isfinite(t) & (q == 0) & (np.abs(dt) <= half_d)
    if m_base.sum() < 25 or m_in.sum() < 3:
        return None

    ny, nx = img.shape[1], img.shape[2]
    tb = dt[m_base]
    A = np.column_stack([np.ones(len(tb)), tb])
    # Solve A @ [a, b] = img[m_base] for all pixels at once
    Y = img[m_base].reshape(len(tb), ny * nx)
    # Mask columns with any NaNs
    fin = np.isfinite(Y).all(axis=0)
    I_model = np.full((ny, nx), np.nan)
    coef, *_ = np.linalg.lstsq(A, Y[:, fin], rcond=None)
    I_model.reshape(-1)[fin] = coef[0]  # evaluated at dt = 0 (t = tc_val)

    I_dur = np.nanmean(img[m_in], axis=0)
    D_detrend = I_model - I_dur  # positive = dimmed

    # Centroids
    yy, xx = np.mgrid[0:ny, 0:nx]
    z_dir = np.where(opt_ap & np.isfinite(I_model), np.clip(I_model, 0, None), 0.0)
    cx_dir = float((z_dir * xx).sum() / max(z_dir.sum(), 1e-9))
    cy_dir = float((z_dir * yy).sum() / max(z_dir.sum(), 1e-9))

    z_diff = np.where(opt_ap & np.isfinite(D_detrend), np.clip(D_detrend, 0, None), 0.0)
    if z_diff.sum() <= 0:
        cx_diff, cy_diff, off_pix = np.nan, np.nan, np.nan
    else:
        cx_diff = float((z_diff * xx).sum() / z_diff.sum())
        cy_diff = float((z_diff * yy).sum() / z_diff.sum())
        off_pix = float(np.hypot(cx_diff - cx_dir, cy_diff - cy_dir))

    return dict(
        n_base=int(m_base.sum()), n_in=int(m_in.sum()),
        I_direct=I_model, D_detrend=D_detrend,
        cx_dir=cx_dir, cy_dir=cy_dir, cx_diff=cx_diff, cy_diff=cy_diff,
        off_pix=off_pix
    )


def fit_3_models(I_direct, D_detrend, opt_ap):
    ny, nx = I_direct.shape
    amp, x0, y0, sx, sy, bg = fit_direct_psf(I_direct, opt_ap)
    psf_dir = amp * pix_gauss_2d(ny, nx, x0, y0, sx, sy)
    eps = 1e-4
    dI_dx = amp * (pix_gauss_2d(ny, nx, x0 + eps, y0, sx, sy) - pix_gauss_2d(ny, nx, x0 - eps, y0, sx, sy)) / (2 * eps)
    dI_dy = amp * (pix_gauss_2d(ny, nx, x0, y0 + eps, sx, sy) - pix_gauss_2d(ny, nx, x0, y0 - eps, sx, sy)) / (2 * eps)
    psf_21 = pix_gauss_2d(ny, nx, 2.0, 1.0, sx, sy)

    y = D_detrend[opt_ap]
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))

    def metrics(y_hat):
        res = y - y_hat
        rms = float(np.sqrt(np.mean(res ** 2)))
        r2 = float(1.0 - np.sum(res ** 2) / ss_tot) if ss_tot > 0 else np.nan
        return r2, rms

    # (a) Pure on-target transit: f * I_direct
    x_a = I_direct[opt_ap]
    f_a = float(np.dot(x_a, y) / np.dot(x_a, x_a))
    r2_a, rms_a = metrics(f_a * x_a)

    # (b) Pure background source at (2, 1)
    x_b = psf_21[opt_ap]
    A_b = float(np.dot(x_b, y) / np.dot(x_b, x_b))
    r2_b, rms_b = metrics(A_b * x_b)

    # (c) f * I_direct + dx * dI/dx + dy * dI/dy
    # Note: if star shifts by (+dx, +dy), I(x - dx, y - dy) ≈ I - dx*dI/dx - dy*dI/dy,
    # so D_detrend = I_base - I_dur ≈ f*I + (f_shift_dx)*dI/dx + (f_shift_dy)*dI/dy
    X_c = np.column_stack([I_direct[opt_ap], dI_dx[opt_ap], dI_dy[opt_ap]])
    beta_c, *_ = np.linalg.lstsq(X_c, y, rcond=None)
    r2_c, rms_c = metrics(X_c @ beta_c)

    return dict(
        psf_params=(amp, x0, y0, sx, sy),
        a=dict(f_ppm=f_a * 1e6, R2=r2_a, RMS=rms_a),
        b=dict(A_bg=A_b, R2=r2_b, RMS=rms_b),
        c=dict(f_ppm=float(beta_c[0]) * 1e6, dx_coef=float(beta_c[1]), dy_coef=float(beta_c[2]),
               shift_coef_pix=float(np.hypot(beta_c[1], beta_c[2])), R2=r2_c, RMS=rms_c),
    )


def run_part2():
    print("\n=== PART 2: TIME-DETRENDED DIFF IMAGE + 3 MODELS + 100 NULL WINDOWS ===")
    with fits.open(TPF_PATH) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        q = d["QUALITY"].astype(int)
        fl = d["FLUX"].astype(float)
        bkg = d["FLUX_BKG"].astype(float)
        ap = h[2].data

    img = fl - np.nan_to_num(bkg)
    opt_ap = (ap & 2) > 0

    m0 = measure_detrended_diff(t, q, img, opt_ap, TC, HALF_D)
    print(f"Event @ {TC} BKJD: n_base={m0['n_base']}, n_in={m0['n_in']}")
    print(f"Direct centroid: ({m0['cx_dir']:.4f}, {m0['cy_dir']:.4f})")
    print(f"Clipped>0 D_detrend centroid: ({m0['cx_diff']:.4f}, {m0['cy_diff']:.4f}), "
          f"offset = {m0['off_pix']:.4f} pix ({m0['off_pix']*3.98:.3f} arcsec)")

    print("\nD_detrend (e-/s, y=4..0, x=0..5):")
    for y in range(4, -1, -1):
        print(f"  y={y}: " + " ".join(f"{m0['D_detrend'][y, x]:+8.2f}" if np.isfinite(m0['D_detrend'][y, x]) else "     nan" for x in range(6)))

    mods = fit_3_models(m0["I_direct"], m0["D_detrend"], opt_ap)
    amp, x0, y0, sx, sy = mods["psf_params"]
    print(f"\nDirect 2D Gaussian PSF fit: amp={amp:.1f}, x0={x0:.3f}, y0={y0:.3f}, sx={sx:.3f}, sy={sy:.3f}")
    print(f"  Model (a) Pure on-target (f*I_dir)         : f={mods['a']['f_ppm']:+.1f} ppm, R2={mods['a']['R2']:.4f}, RMS={mods['a']['RMS']:.2f} e-/s")
    print(f"  Model (b) Pure BG source at (2, 1)         : A={mods['b']['A_bg']:+.1f} e-/s, R2={mods['b']['R2']:.4f}, RMS={mods['b']['RMS']:.2f} e-/s")
    print(f"  Model (c) f*I_dir + dx*dI/dx + dy*dI/dy    : f={mods['c']['f_ppm']:+.1f} ppm, "
          f"dx={mods['c']['dx_coef']:+.5f}, dy={mods['c']['dy_coef']:+.5f} (|d|={mods['c']['shift_coef_pix']:.5f} pix), "
          f"R2={mods['c']['R2']:.4f}, RMS={mods['c']['RMS']:.2f} e-/s")

    # 100 random event-free Q13 windows
    rng = np.random.default_rng(20261229)
    valid_t = t[np.isfinite(t) & (q == 0) & (np.abs(t - TC) > 2.0) & (t > np.nanmin(t) + 1.5) & (t < np.nanmax(t) - 1.5)]
    null_offs = []
    null_shifts = []
    tries = 0
    while len(null_offs) < 100 and tries < 1000:
        tries += 1
        tr = float(rng.choice(valid_t))
        mr = measure_detrended_diff(t, q, img, opt_ap, tr, HALF_D)
        if mr is None or mr["n_in"] < 5 or not np.isfinite(mr["off_pix"]):
            continue
        m_r = fit_3_models(mr["I_direct"], mr["D_detrend"], opt_ap)
        null_offs.append(mr["off_pix"])
        null_shifts.append(m_r["c"]["shift_coef_pix"])

    null_offs = np.array(null_offs)
    null_shifts = np.array(null_shifts)
    print(f"\n--- 100 Random Event-Free Q13 Null Windows (n={len(null_offs)}) ---")
    print("Clipped>0 centroid offset (pix):")
    for lbl, val in [("median", np.median(null_offs)), ("90th", np.percentile(null_offs, 90)),
                     ("95th", np.percentile(null_offs, 95)), ("99th", np.percentile(null_offs, 99)),
                     ("1244.11_BKJD", m0["off_pix"])]:
        print(f"  {lbl:14s}: {val:.4f} pix ({val*3.98:.3f} arcsec)")
    print("PSF shift magnitude |dx, dy| (Model c, pix):")
    for lbl, val in [("median", np.median(null_shifts)), ("90th", np.percentile(null_shifts, 90)),
                     ("95th", np.percentile(null_shifts, 95)), ("99th", np.percentile(null_shifts, 99)),
                     ("1244.11_BKJD", mods["c"]["shift_coef_pix"])]:
        print(f"  {lbl:14s}: {val:.5f} pix")


# =====================================================================
# PART 3: FULL-MISSION (Q0-Q17) DIP & SPIKE SYMMETRY COUNT
# =====================================================================
def run_part3():
    print("\n=== PART 3: FULL-MISSION (Q0-Q17) DIP (<= -600 ppm) & SPIKE (>= +600 ppm) SYMMETRY ===")
    files = sorted(f for f in os.listdir(LLC_DIR) if f.endswith("_llc.fits"))
    rows = []
    for fn in files:
        with fits.open(os.path.join(LLC_DIR, fn)) as h:
            q_num = h[0].header.get("QUARTER", -1)
            d = h[1].data
            t = d["TIME"].astype(float)
            sap = d["SAP_FLUX"].astype(float)
            pdc = d["PDCSAP_FLUX"].astype(float)
            qual = d["SAP_QUALITY"].astype(int)
            ok_p = np.isfinite(t) & np.isfinite(pdc) & (qual == 0)
            ok_s = np.isfinite(t) & np.isfinite(sap) & (qual == 0)
            med_p = np.nanmedian(pdc[ok_p])
            med_s = np.nanmedian(sap[ok_s])
            for ti, si, pi, qi in zip(t, sap, pdc, qual):
                if np.isfinite(ti) and qi == 0 and np.isfinite(pi) and np.isfinite(si):
                    rows.append((ti, q_num, (si / med_s - 1.0) * 1e6, (pi / med_p - 1.0) * 1e6))

    df = pd.DataFrame(rows, columns=["t", "quarter", "sap_ppm", "pdc_ppm"]).sort_values("t").reset_index(drop=True)
    # Mask known Kepler-1027 b transits (+-2.5 h)
    ph = ((df["t"] - KNOWN_T0) / KNOWN_P) % 1.0
    ph = np.minimum(ph, 1.0 - ph)
    df = df[ph * KNOWN_P > (2.5 / 24.0)].reset_index(drop=True)

    # Identify gaps > 0.25 d
    t = df["t"].values
    dt_all = np.diff(t)
    gap_times = np.concatenate([t[:-1][dt_all > 0.25], t[1:][dt_all > 0.25]])
    seg_id = np.cumsum(np.diff(t, prepend=t[0]) > 0.25)

    pdc_dt = np.full(len(df), np.nan)
    sap_dt = np.full(len(df), np.nan)
    for sid in np.unique(seg_id):
        m = seg_id == sid
        if m.sum() < 20:
            continue
        ts = t[m]
        for col, out_arr in [("pdc_ppm", pdc_dt), ("sap_ppm", sap_dt)]:
            ys = df.loc[m, col].values
            # Iterative 3-sigma clip during trend fit so dips/spikes >=600 ppm are not absorbed
            med0 = np.median(ys)
            mad0 = 1.4826 * np.median(np.abs(ys - med0))
            fit_m = np.abs(ys - med0) < max(3.5 * mad0, 400.0)
            yi = np.interp(ts, ts[fit_m], ys[fit_m]) if fit_m.sum() >= 10 else ys
            win = min(101, (m.sum() // 2) * 2 - 1)
            tr = savgol_filter(yi, window_length=win, polyorder=2, mode="interp") if win >= 7 else np.median(yi)
            out_arr[m] = ys - tr

    df["pdc_dt"] = pdc_dt
    df["sap_dt"] = sap_dt
    df = df.dropna(subset=["pdc_dt", "sap_dt"]).reset_index(drop=True)
    t = df["t"].values
    pdc_y = df["pdc_dt"].values
    sap_y = df["sap_dt"].values
    q_arr = df["quarter"].values

    for box_h in (4.0, 4.5, 5.0):
        half_b = 0.5 * box_h / 24.0
        grid_t = np.arange(t.min() + half_b, t.max() - half_b, 0.02)
        raw_hits = []
        for tc_g in grid_t:
            i0 = np.searchsorted(t, tc_g - half_b)
            i1 = np.searchsorted(t, tc_g + half_b)
            n_in = i1 - i0
            if n_in < 3:
                continue
            amp_p = float(np.mean(pdc_y[i0:i1]))  # negative = dip, positive = spike
            if abs(amp_p) >= 600.0:
                amp_s = float(np.mean(sap_y[i0:i1]))
                dist_gap = float(np.min(np.abs(gap_times - tc_g))) if len(gap_times) else np.nan
                raw_hits.append(dict(
                    time=round(float(tc_g), 4), quarter=int(q_arr[(i0 + i1) // 2]),
                    pdc_amp_ppm=round(amp_p, 1), sap_amp_ppm=round(amp_s, 1),
                    n_in=int(n_in), dist_gap_d=round(dist_gap, 3),
                    in_both=bool(np.sign(amp_p) == np.sign(amp_s) and abs(amp_s) >= 400.0)
                ))
        # Deduplicate separately for dips and spikes (>0.5 d)
        dedup = []
        for sign_lbl, cond in [("DIP", lambda r: r["pdc_amp_ppm"] <= -600.0), ("SPIKE", lambda r: r["pdc_amp_ppm"] >= 600.0)]:
            sub = sorted([r for r in raw_hits if cond(r)], key=lambda r: -abs(r["pdc_amp_ppm"]))
            kept = []
            for r in sub:
                if all(abs(r["time"] - k["time"]) > 0.5 for k in kept):
                    r["type"] = sign_lbl
                    kept.append(r)
            dedup.extend(kept)
        hdf = pd.DataFrame(dedup)
        n_dip = (hdf["type"] == "DIP").sum() if len(hdf) else 0
        n_spk = (hdf["type"] == "SPIKE").sum() if len(hdf) else 0
        print(f"\nBox = {box_h:.1f} h: total_dips(<= -600 ppm) = {n_dip}, total_spikes(>= +600 ppm) = {n_spk}")
        if len(hdf):
            print(hdf[["type", "time", "quarter", "pdc_amp_ppm", "sap_amp_ppm", "n_in", "dist_gap_d", "in_both"]]
                  .sort_values(["type", "time"]).to_string(index=False))


if __name__ == "__main__":
    run_part1()
    run_part2()
    run_part3()
