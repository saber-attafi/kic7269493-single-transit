"""
Diagnostic script for KIC 7269493 Q13 around t_c = 1244.11 BKJD (dur = 3.92 h):
1. Pixel-by-pixel difference image (mean & median; with & without qual=8192 at 1244.183) + PNG.
2. Raw SAP_FLUX plot with error bars + smeared U-vs-V (box vs triangle) fit with & without 1244.183.
3. v3 selection funnel counts & v2_events.csv check.
"""
import os
import numpy as np
import pandas as pd
import astropy.io.fits as fits
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TPF_PATH = "/tmp/tpf/kplr007269493-2012179063303_lpd-targ.fits.gz"
LLC_PATH = "/tmp/lc/007269493/kplr007269493-2012179063303_llc.fits"
OUT_DIR = "/home/antigravity/planet_search/results"
TC = 1244.11
DUR_H = 3.92
DUR_D = DUR_H / 24.0
HALF_D = 0.5 * DUR_D
CAD_D = 29.424 / 1440.0  # Kepler long cadence ~0.020433 d


def print_grid(title, arr):
    print(f"\n{title} (shape {arr.shape}, y=top->bottom, x=left->right):")
    ny, nx = arr.shape
    hdr = "      " + " ".join(f"   x={x:<4d}" for x in range(nx))
    print(hdr)
    for y in range(ny - 1, -1, -1):
        vals = " ".join(f"{arr[y, x]:+9.2f}" if np.isfinite(arr[y, x]) else "      nan" for x in range(nx))
        print(f"  y={y}: {vals}")


def centroid_xy(img, mask):
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    z = np.where(mask & np.isfinite(img), img, 0.0)
    s = z.sum()
    if abs(s) < 1e-9:
        return np.nan, np.nan
    return float((z * xx).sum() / s), float((z * yy).sum() / s)


def run_diff_images():
    print("=== 1. PIXEL-BY-PIXEL DIFFERENCE IMAGE (Q13 TPF) ===")
    with fits.open(TPF_PATH) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        q = d["QUALITY"].astype(int)
        fl = d["FLUX"].astype(float)
        bkg = d["FLUX_BKG"].astype(float)
        ap = h[2].data

    img = fl - np.nan_to_num(bkg)
    in_stamp = (ap & 1) > 0
    opt_ap = (ap & 2) > 0

    # Symmetric local baseline 0.5..1.5 d away, excluding flagged cadences (q == 0)
    dt = t - TC
    m_base = np.isfinite(t) & (q == 0) & (np.abs(dt) >= 0.5) & (np.abs(dt) <= 1.5)
    m_dur_q0 = np.isfinite(t) & (q == 0) & (np.abs(dt) <= HALF_D)
    m_dur_with8192 = np.isfinite(t) & ((q == 0) | (q == 8192)) & (np.abs(dt) <= HALF_D)

    print(f"Baseline (0.5<=|t-tc|<=1.5 d, q==0): n={m_base.sum()} "
          f"(before: {(m_base & (dt < 0)).sum()}, after: {(m_base & (dt > 0)).sum()})")
    print(f"During (|t-tc|<={HALF_D:.4f} d): n(q==0)={m_dur_q0.sum()}, n(q==0|8192)={m_dur_with8192.sum()}")

    direct_mean = np.nanmean(img[m_base], axis=0)
    direct_med = np.nanmedian(img[m_base], axis=0)
    cx_dir, cy_dir = centroid_xy(direct_mean, opt_ap)
    cx_dir_m, cy_dir_m = centroid_xy(direct_med, opt_ap)
    pk_dir = np.unravel_index(np.nanargmax(np.where(in_stamp, direct_mean, -np.inf)), direct_mean.shape)

    print_grid("Direct Image (mean baseline, e-/s)", direct_mean)
    print(f"Direct peak pixel (y,x)={pk_dir} -> (x={pk_dir[1]}, y={pk_dir[0]}), "
          f"flux-weighted centroid (opt_ap): x={cx_dir:.4f}, y={cy_dir:.4f}")

    figs_data = {}
    for label, m_in in [("WITH_1244.183_q8192", m_dur_with8192), ("EXCL_1244.183_q0_only", m_dur_q0)]:
        diff_mean = direct_mean - np.nanmean(img[m_in], axis=0)  # before/after - during (positive = dimmed)
        diff_med = direct_med - np.nanmedian(img[m_in], axis=0)

        pk_m = np.unravel_index(np.nanargmax(np.where(in_stamp, diff_mean, -np.inf)), diff_mean.shape)
        pk_med = np.unravel_index(np.nanargmax(np.where(in_stamp, diff_med, -np.inf)), diff_med.shape)
        cx_diff, cy_diff = centroid_xy(diff_mean, opt_ap)
        cx_diff_m, cy_diff_m = centroid_xy(diff_med, opt_ap)

        off_mean = float(np.hypot(cx_diff - cx_dir, cy_diff - cy_dir))
        off_med = float(np.hypot(cx_diff_m - cx_dir_m, cy_diff_m - cy_dir_m))

        print_grid(f"Difference Image MEAN (base - during) [{label}]", diff_mean)
        print(f"  MEAN peak (x,y)=({pk_m[1]}, {pk_m[0]}), val={diff_mean[pk_m]:+.2f} e-/s | "
              f"diff centroid=({cx_diff:.4f}, {cy_diff:.4f}), offset vs direct={off_mean:.4f} pix "
              f"({off_mean*3.98:.3f} arcsec)")

        print_grid(f"Difference Image MEDIAN (base - during) [{label}]", diff_med)
        print(f"  MEDIAN peak (x,y)=({pk_med[1]}, {pk_med[0]}), val={diff_med[pk_med]:+.2f} e-/s | "
              f"diff centroid=({cx_diff_m:.4f}, {cy_diff_m:.4f}), offset vs direct={off_med:.4f} pix "
              f"({off_med*3.98:.3f} arcsec)")
        figs_data[label] = (diff_mean, diff_med, cx_diff, cy_diff)

    # Save PNG comparing Direct vs Difference images
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), constrained_layout=True)
    panels = [
        ("Direct Image (mean baseline)", direct_mean, cx_dir, cy_dir, "viridis"),
        ("Diff (base - during) WITH 1244.183", figs_data["WITH_1244.183_q8192"][0],
         figs_data["WITH_1244.183_q8192"][2], figs_data["WITH_1244.183_q8192"][3], "inferno"),
        ("Diff (base - during) q==0 ONLY", figs_data["EXCL_1244.183_q0_only"][0],
         figs_data["EXCL_1244.183_q0_only"][2], figs_data["EXCL_1244.183_q0_only"][3], "inferno"),
    ]
    for ax, (title, arr, cx, cy, cmap) in zip(axes, panels):
        im = ax.imshow(arr, origin="lower", cmap=cmap)
        # Overlay opt_ap outline
        for y in range(opt_ap.shape[0]):
            for x in range(opt_ap.shape[1]):
                if opt_ap[y, x]:
                    ax.add_patch(plt.Rectangle((x - 0.5, y - 0.5), 1, 1, fill=False, edgecolor="cyan", lw=1.0, alpha=0.8))
        ax.plot(cx_dir, cy_dir, "wo", ms=7, mec="k", label="Direct cent")
        if "Diff" in title:
            ax.plot(cx, cy, "r+", ms=10, mew=2, label="Diff cent")
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Pixel X")
        ax.set_ylabel("Pixel Y")
        ax.legend(loc="upper right", fontsize=8)
        fig.colorbar(im, ax=ax, shrink=0.82, label="e-/s")
    out_png = os.path.join(OUT_DIR, "kic7269493_diff_img.png")
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"\nSaved difference-image PNG: {out_png}")


def smeared_model(t_obs, tc, dur_d, depth, c0, c1, shape="U", n_sub=15):
    """Evaluate 29.4-min long-cadence smeared Box (U) or Triangle (V) model."""
    offsets = np.linspace(-0.5 * CAD_D, 0.5 * CAD_D, n_sub)
    t_sub = t_obs[:, None] + offsets[None, :]
    dt = np.abs(t_sub - tc)
    h = 0.5 * dur_d
    if shape == "U":
        # Pure box (flat bottom) convolved with 29.4-min integration
        dip = np.where(dt <= h, -depth, 0.0)
    else:
        # Pure triangle (V-shape: T23=0, linear ingress/egress from 0 at h to -depth at 0)
        dip = -depth * np.clip(1.0 - dt / max(h, 1e-6), 0.0, 1.0)
    dip_avg = np.mean(dip, axis=1)
    return c0 + c1 * (t_obs - tc) + dip_avg


def fit_uv(t, y, yerr, shape="U"):
    def resid(p):
        tc, dur_d, depth, c0, c1 = p
        mod = smeared_model(t, tc, dur_d, depth, c0, c1, shape=shape, n_sub=15)
        return (y - mod) / yerr

    p0 = [TC, DUR_D, 750.0, float(np.median(y)), 0.0]
    lb = [TC - 0.08, 1.5 / 24.0, 50.0, -5000.0, -5000.0]
    ub = [TC + 0.08, 10.0 / 24.0, 5000.0, 5000.0, 5000.0]
    res = least_squares(resid, p0, bounds=(lb, ub), xtol=1e-10, ftol=1e-10)
    chi2 = float(np.sum(res.fun ** 2))
    k = len(p0)
    n = len(t)
    bic = chi2 + k * np.log(n)
    return dict(shape=shape, tc=float(res.x[0]), dur_h=float(res.x[1] * 24.0),
                depth_ppm=float(res.x[2]), c0=float(res.x[3]), c1=float(res.x[4]),
                chi2=chi2, dof=n - k, bic=float(bic), n=n)


def run_sap_and_uv():
    print("\n=== 2. RAW SAP PLOT & SMEARED U-vs-V FIT ===")
    with fits.open(LLC_PATH) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        sap = d["SAP_FLUX"].astype(float)
        sap_err = d["SAP_FLUX_ERR"].astype(float)
        q = d["SAP_QUALITY"].astype(int)

    ok_q = np.isfinite(t) & np.isfinite(sap) & np.isfinite(sap_err) & (q == 0)
    med_q = np.nanmedian(sap[ok_q])

    m_win = np.isfinite(t) & np.isfinite(sap) & (np.abs(t - TC) <= 0.5)
    t_w = t[m_win]
    y_w = (sap[m_win] / med_q - 1.0) * 1e6
    e_w = (sap_err[m_win] / med_q) * 1e6
    q_w = q[m_win]

    # Estimate empirical scatter outside transit for realistic per-point error check
    m_out = (np.abs(t_w - TC) > 0.20) & (q_w == 0)
    emp_sig = 1.4826 * np.median(np.abs(y_w[m_out] - np.median(y_w[m_out])))
    print(f"Window [tc+-0.5d]: n_total={len(t_w)}, n_q0={(q_w==0).sum()}, "
          f"formal SAP_ERR_med={np.median(e_w):.1f} ppm, empirical_MAD={emp_sig:.1f} ppm")

    uv_results = []
    fit_curves = {}
    for label, mask in [
        ("WITH_1244.183 (q==0 or 8192)", (q_w == 0) | (q_w == 8192)),
        ("EXCL_1244.183 (q==0 only)", (q_w == 0)),
    ]:
        tf, yf, ef = t_w[mask], y_w[mask], e_w[mask]
        n_in_win = int((np.abs(tf - TC) <= HALF_D).sum())
        ru = fit_uv(tf, yf, ef, shape="U")
        rv = fit_uv(tf, yf, ef, shape="V")
        dchi2 = rv["chi2"] - ru["chi2"]  # positive => U fits better than V
        dbic = rv["bic"] - ru["bic"]
        print(f"\n[{label}] n_total={len(tf)}, n_in(|t-tc|<={HALF_D:.4f}d)={n_in_win}")
        print(f"  U (smeared box)     : tc={ru['tc']:.5f}, dur={ru['dur_h']:.2f}h, depth={ru['depth_ppm']:.1f} ppm, chi2={ru['chi2']:.2f} (dof={ru['dof']}), BIC={ru['bic']:.2f}")
        print(f"  V (smeared triangle): tc={rv['tc']:.5f}, dur={rv['dur_h']:.2f}h, depth={rv['depth_ppm']:.1f} ppm, chi2={rv['chi2']:.2f} (dof={rv['dof']}), BIC={rv['bic']:.2f}")
        print(f"  Delta_chi2 (V - U) = {dchi2:+.3f},  Delta_BIC (V - U) = {dbic:+.3f}")
        uv_results.append((label, ru, rv, dchi2, dbic, n_in_win))
        fit_curves[label] = (ru, rv)

    # Plot Raw SAP_FLUX in t_c +- 0.5 d with error bars + U/V fits
    fig, ax = plt.subplots(figsize=(10, 4.8), constrained_layout=True)
    m0 = q_w == 0
    m8192 = q_w == 8192
    m_other = (q_w != 0) & (q_w != 8192)
    ax.errorbar(t_w[m0] - TC, sap[m_win][m0], yerr=sap_err[m_win][m0], fmt="o", ms=4.5,
                color="black", ecolor="gray", elinewidth=1, capsize=2, label="SAP_FLUX (qual=0)")
    if m8192.any():
        ax.errorbar(t_w[m8192] - TC, sap[m_win][m8192], yerr=sap_err[m_win][m8192], fmt="s", ms=6.5,
                    color="red", ecolor="red", elinewidth=1.2, capsize=2.5, label="qual=8192 (incl. 1244.183)")
    if m_other.any():
        ax.errorbar(t_w[m_other] - TC, sap[m_win][m_other], yerr=sap_err[m_win][m_other], fmt="^", ms=5.5,
                    color="orange", ecolor="orange", elinewidth=1, capsize=2, label="other qual!=0")

    t_grid = np.linspace(TC - 0.5, TC + 0.5, 400)
    ru_ex, rv_ex = fit_curves["EXCL_1244.183 (q==0 only)"]
    y_u = med_q * (1.0 + smeared_model(t_grid, ru_ex["tc"], ru_ex["dur_h"] / 24.0, ru_ex["depth_ppm"], ru_ex["c0"], ru_ex["c1"], "U") * 1e-6)
    y_v = med_q * (1.0 + smeared_model(t_grid, rv_ex["tc"], rv_ex["dur_h"] / 24.0, rv_ex["depth_ppm"], rv_ex["c0"], rv_ex["c1"], "V") * 1e-6)
    ax.plot(t_grid - TC, y_u, "-", color="tab:blue", lw=2, label=f"Smeared U-box (q=0, dur={ru_ex['dur_h']:.2f}h)")
    ax.plot(t_grid - TC, y_v, "--", color="tab:green", lw=2, label=f"Smeared V-tri (q=0, dur={rv_ex['dur_h']:.2f}h)")
    ax.axvline(1244.183 - TC, color="red", ls=":", alpha=0.5)
    ax.set_xlabel("t - 1244.11 (BKJD days)")
    ax.set_ylabel("Raw SAP_FLUX (e-/s)")
    ax.set_title("KIC 7269493 Q13 Raw SAP_FLUX around 1244.11 BKJD (BJD 2456077.11)")
    ax.legend(loc="lower right", fontsize=8.5)
    out_png = os.path.join(OUT_DIR, "kic7269493_sap_uv.png")
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"Saved SAP U-vs-V PNG: {out_png}")


if __name__ == "__main__":
    run_diff_images()
    run_sap_and_uv()
