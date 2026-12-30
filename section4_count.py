#!/usr/bin/env python3
"""
section4_count.py -- Section 4 testable-target COUNT pipeline (K2 and Prime Kepler).
Strictly timing, geometry, orbital covariance, and TPF mask/cadence metadata only.
Allowed TPF inputs: TIME, QUALITY, aperture HDU (index 2) + WCS only.
"""
import argparse
import datetime
import hashlib
import io
import json
import math
import os
import pickle
import re
import time
import urllib.error
import urllib.parse
import urllib.request

from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from astroquery.gaia import Gaia

BASE_DIR = "/home/antigravity/slb_count"
DATA_DIR = os.path.join(BASE_DIR, "data")
CHECKPOINT_DIR = os.path.join(BASE_DIR, "checkpoints")
TPF_CACHE_DIR = os.path.join(BASE_DIR, "tpf_cache")
KNOWN_ISSUES_DIR = os.path.join(BASE_DIR, "known_issues")
BIT_INDEX_JSON = os.path.join(BASE_DIR, "bit_index_params.json")

GAIA_DR4_REF_EPOCH_JD_TCB = 2457936.875  # J2017.5 (TCB)
BKJD_OFFSET = 2454833.0
WINDOW_HALF_DAYS = 3.5 * 12.0 / 24.0  # 3.5 * 12h = 1.75 d
CADENCE_DAYS = 29.424 / 1440.0  # Kepler/K2 long cadence (~29.424 min)
N_MC_DRAWS = 5000
RNG_SEED = 20261229

# K2/Kepler mission approximate BKJD spans used only to bracket conjunction integer n
SURVEY_BKJD_BOUNDS = {
    "k2": (1930.0, 3600.0),      # 2014-04 to 2018-11
    "kepler": (120.0, 1600.0),   # 2009-05 to 2013-05
}


def log(msg):
    ts = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def tcb_rel_to_bkjd(dt_days):
    """Convert Gaia DR4 time relative to J2017.5 (TCB) to BKJD = BJD_TDB - 2454833.0."""
    jd_tcb = GAIA_DR4_REF_EPOCH_JD_TCB + np.asarray(dt_days, dtype=np.float64)
    t_tcb = Time(jd_tcb, format="jd", scale="tcb")
    return t_tcb.tdb.jd - BKJD_OFFSET


def load_scrub_ids():
    path = os.path.join(KNOWN_ISSUES_DIR, "all_scrub_source_ids.txt")
    with open(path, "r") as f:
        return {int(line.strip()) for line in f if line.strip()}


def load_bit_index_params():
    with open(BIT_INDEX_JSON, "r") as f:
        return json.load(f)


def derive_inc_from_thiele_innes(A, B, F, G):
    """
    Derive orbital inclination (radians) from Thiele-Innes constants A, B, F, G
    following standard Binnendijk / Gaia DR4 equations.
    """
    u_val = 0.5 * (A * A + B * B + F * F + G * G)
    v_val = A * G - B * F
    disc = u_val * u_val - v_val * v_val
    if not np.isfinite(disc) or disc < 0:
        disc = 0.0
    a_sq = u_val + math.sqrt(disc)
    if a_sq <= 0 or not np.isfinite(a_sq):
        return np.nan
    cos_i = v_val / a_sq
    cos_i = max(-1.0, min(1.0, cos_i))
    return math.acos(cos_i)


def solve_kepler_E(M, e, max_iter=15):
    """Vectorized Newton-Raphson solver for M = E - e * sin(E)."""
    M = np.asarray(M, dtype=np.float64)
    e = np.asarray(e, dtype=np.float64)
    E = np.where(e < 0.8, M, np.pi)
    for _ in range(max_iter):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        dE = f / np.where(np.abs(fp) > 1e-12, fp, 1e-12)
        E = E - dE
        if np.max(np.abs(dE)) < 1e-11:
            break
    return E


def true_anomaly_to_mean_anomaly(nu, e):
    """Convert true anomaly nu (rad) and eccentricity e [0,1) to mean anomaly M (rad)."""
    nu = np.asarray(nu, dtype=np.float64)
    e = np.asarray(e, dtype=np.float64)
    s = np.sqrt(np.maximum(0.0, 1.0 - e * e)) * np.sin(nu)
    c = e + np.cos(nu)
    E = np.arctan2(s, c)
    return E - e * np.sin(E)


def conj_time_rel_from_campbell(period, t_peri_rel, e, omega_deg, which):
    """
    Compute conjunction epoch relative to ref_epoch.
    which=0: nu = pi/2 - omega
    which=1: nu = 3*pi/2 - omega
    """
    omega = np.deg2rad(omega_deg)
    nu = (0.5 * np.pi - omega) if which == 0 else (1.5 * np.pi - omega)
    M = true_anomaly_to_mean_anomaly(nu, e)
    # Wrap M into [-pi, pi] for nearest cycle around t_periastron
    M = (M + np.pi) % (2.0 * np.pi) - np.pi
    return t_peri_rel + (M / (2.0 * np.pi)) * period


def verify_live_schema(bit_index_params):
    """Query TAP_SCHEMA.columns for gaiadr4.nss_two_body_orbit and log required fields."""
    log("Querying live TAP_SCHEMA.columns for gaiadr4.nss_two_body_orbit...")
    q = (
        "SELECT column_name, datatype, unit, description "
        "FROM TAP_SCHEMA.columns "
        "WHERE table_name = 'gaiadr4.nss_two_body_orbit'"
    )
    job = Gaia.launch_job_async(q)
    res = job.get_results()
    df = res.to_pandas()
    cols_present = set(df["column_name"].astype(str))
    target_cols = [
        "period",
        "period_error",
        "t_periastron",
        "t_periastron_error",
        "eclipse_time_primary",
        "eclipse_time_primary_error",
        "eclipse_time_secondary",
        "eclipse_time_secondary_error",
        "correlations",
        "bit_index",
        "inclination",
        "inclination_error",
        "eccentricity",
        "eccentricity_error",
        "arg_periastron",
        "arg_periastron_error",
        "a_thiele_innes",
        "b_thiele_innes",
        "f_thiele_innes",
        "g_thiele_innes",
        "a_thiele_innes_error",
        "b_thiele_innes_error",
        "f_thiele_innes_error",
        "g_thiele_innes_error",
        "ecosw",
        "esinw",
        "ecosw_error",
        "esinw_error",
    ]
    log("=== LIVE SCHEMA REPORT (gaiadr4.nss_two_body_orbit) ===")
    schema_summary = {}
    for c in target_cols:
        sub = df[df["column_name"] == c]
        if len(sub) == 0:
            log(f"  MISSING: {c}")
            schema_summary[c] = None
        else:
            r = sub.iloc[0]
            info = {
                "datatype": str(r["datatype"]),
                "unit": str(r["unit"]),
                "description": str(r["description"]),
            }
            schema_summary[c] = info
            log(f"  {c} | {info['datatype']} | unit={info['unit']} | {info['description'][:160]}")

    # Verify correlations description matches column-major upper triangle + bit_index ordering
    if "correlations" not in cols_present or "bit_index" not in cols_present:
        raise RuntimeError("ABORT: correlations or bit_index missing from live schema!")
    corr_desc = schema_summary["correlations"]["description"].lower()
    if "upper triangle" not in corr_desc or "column-major" not in corr_desc:
        raise RuntimeError(f"ABORT: Cannot verify correlations order from live schema: {corr_desc}")
    if len(bit_index_params) < 10:
        raise RuntimeError("ABORT: bit_index_params.json incomplete!")
    log("Verified correlations ordering: upper triangle, column-major, indexed by bit_index.")

    schema_summary["all_columns_count"] = len(cols_present)
    schema_summary["verified_at_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    with open(os.path.join(BASE_DIR, "live_schema_report.json"), "w") as f:
        json.dump(schema_summary, f, indent=2)
    return cols_present


def run_async_tap_with_retry(query, upload_table=None, upload_name=None, max_retries=6):
    for attempt in range(max_retries):
        try:
            if upload_table is not None:
                job = Gaia.launch_job_async(
                    query,
                    upload_resource=upload_table,
                    upload_table_name=upload_name,
                )
            else:
                job = Gaia.launch_job_async(query)
            return job.get_results()
        except Exception as e:
            if attempt == max_retries - 1:
                raise
            wait = min(120, 5 * (2 ** attempt))
            log(f"TAP retry {attempt + 1}/{max_retries} after error: {e} (sleeping {wait}s)")
            time.sleep(wait)


def fetch_nss_chunked(survey, source_ids, cols_present, chunk_size=10000):
    ckpt_dir = os.path.join(CHECKPOINT_DIR, survey, "nss_chunks")
    os.makedirs(ckpt_dir, exist_ok=True)
    source_ids = sorted(set(int(s) for s in source_ids))
    n_chunks = (len(source_ids) + chunk_size - 1) // chunk_size
    log(f"[{survey}] Querying gaiadr4.nss_two_body_orbit for {len(source_ids)} unique source_ids in {n_chunks} chunks (size={chunk_size})")

    wanted = [
        "source_id", "solution_id", "solution_type", "subtype",
        "period", "period_error",
        "t_periastron", "t_periastron_error",
        "eccentricity", "eccentricity_error",
        "arg_periastron", "arg_periastron_error",
        "inclination", "inclination_error",
        "a_thiele_innes", "a_thiele_innes_error",
        "b_thiele_innes", "b_thiele_innes_error",
        "f_thiele_innes", "f_thiele_innes_error",
        "g_thiele_innes", "g_thiele_innes_error",
        "ecosw", "ecosw_error",
        "esinw", "esinw_error",
        "eclipse_time_primary", "eclipse_time_primary_error",
        "eclipse_time_secondary", "eclipse_time_secondary_error",
        "bit_index", "correlations", "flags",
    ]
    select_cols = [c for c in wanted if c in cols_present]
    col_sql = ", ".join(f"n.{c}" for c in select_cols)

    dfs = []
    for i in range(n_chunks):
        ckpt_path = os.path.join(ckpt_dir, f"chunk_{i:04d}.pkl")
        if os.path.exists(ckpt_path):
            with open(ckpt_path, "rb") as f:
                cdf = pickle.load(f)
            dfs.append(cdf)
            log(f"  chunk {i+1}/{n_chunks}: loaded from checkpoint ({len(cdf)} rows)")
            continue
        batch = source_ids[i * chunk_size : (i + 1) * chunk_size]
        tbl = Table({"source_id": np.array(batch, dtype=np.int64)})
        q = f"""
        SELECT {col_sql}
        FROM gaiadr4.nss_two_body_orbit AS n
        JOIN tap_upload.src_batch AS u
          ON n.source_id = u.source_id
        """
        res = run_async_tap_with_retry(q, upload_table=tbl, upload_name="src_batch")
        # Convert array column correlations safely to list/object before DataFrame
        data_dict = {}
        for cname in res.colnames:
            col = res[cname]
            if cname == "correlations":
                vals = []
                for v in col:
                    if v is None or np.ma.is_masked(v) and np.all(np.ma.getmaskarray(v)):
                        vals.append(None)
                    else:
                        arr = np.ma.filled(v, np.nan).astype(np.float64)
                        vals.append(arr)
                data_dict[cname] = vals
            else:
                if hasattr(col, "filled"):
                    if np.issubdtype(col.dtype, np.floating):
                        data_dict[cname] = col.filled(np.nan)
                    elif np.issubdtype(col.dtype, np.integer):
                        data_dict[cname] = col.filled(-999999)
                    else:
                        data_dict[cname] = col.filled("")
                else:
                    data_dict[cname] = np.asarray(col)
        cdf = pd.DataFrame(data_dict)
        with open(ckpt_path, "wb") as f:
            pickle.dump(cdf, f)
        dfs.append(cdf)
        log(f"  chunk {i+1}/{n_chunks}: fetched {len(cdf)} rows")

    if not dfs:
        return pd.DataFrame(columns=select_cols)
    return pd.concat(dfs, ignore_index=True)


def reconstruct_active_corr_matrix(row, param_names, target_params):
    """
    Build the full correlation matrix for `param_names` from Gaia DR4 `correlations`
    (upper triangle, column-major ordered) and `bit_index` (M+1 bits, MSB=1, LSB=last param).
    Extract the submatrix for `target_params` that are active (fitted) and have finite errors.
    Returns (active_names, corr_sub, status_msg).
    """
    M = len(param_names)
    corr_vec = row["correlations"]
    if corr_vec is None or len(corr_vec) == 0:
        return None, None, "missing_correlations"
    expected_len = M * (M - 1) // 2
    if len(corr_vec) != expected_len:
        return None, None, f"corr_len_mismatch_{len(corr_vec)}_vs_{expected_len}"

    bit_index = int(row["bit_index"])
    if bit_index < 0:
        return None, None, "invalid_bit_index"

    # Reconstruct full M x M correlation matrix (column-major upper triangle)
    full_corr = np.eye(M, dtype=np.float64)
    idx = 0
    for j in range(1, M):
        for i in range(j):
            val = float(corr_vec[idx])
            full_corr[i, j] = val
            full_corr[j, i] = val
            idx += 1

    # Check bit_index mask: bit (M-1-k) corresponds to param_names[k]
    fitted_mask = [(bit_index >> (M - 1 - k)) & 1 == 1 for k in range(M)]
    sub_indices = []
    sub_names = []
    for p in target_params:
        if p in param_names:
            k = param_names.index(p)
            if fitted_mask[k]:
                sub_indices.append(k)
                sub_names.append(p)
    if not sub_names:
        return None, None, "no_target_params_fitted"

    sub_corr = full_corr[np.ix_(sub_indices, sub_indices)].copy()
    if not np.all(np.isfinite(sub_corr)):
        return None, None, "non_finite_sub_corr"
    # Verify positive definiteness on the correlation matrix
    eigvals = np.linalg.eigvalsh(sub_corr)
    if np.min(eigvals) <= 0:
        return None, None, "non_positive_definite"
    return sub_names, sub_corr, "ok"


def sample_conjunctions_mc(row, category, bit_index_params, bkjd_lo, bkjd_hi, rng):
    """
    Generate N_MC_DRAWS=5000 Monte Carlo conjunction epochs (in BKJD) for BOTH conjunctions
    (primary/secondary or nu=pi/2-omega / 3*pi/2-omega) within [bkjd_lo, bkjd_hi].
    Returns (ok_bool, status_msg, conj_events_list)
      where each event in conj_events_list is dict:
        kind ('primary'|'secondary'|'sup'|'inf'), n_cycle, t_nom_bkjd, sigma_T_days, mc_bkjd (array)
    """
    period = float(row["period"])
    period_err = float(row.get("period_error", np.nan))
    if not (np.isfinite(period) and period > 20.0):
        return False, "bad_period", []

    stype = str(row["solution_type"])
    param_names = bit_index_params.get(stype)
    if param_names is None:
        return False, f"unknown_solution_type_{stype}", []

    events = []

    if category == "eclipse_time_only_no_inc" or (
        np.isfinite(row.get("eclipse_time_primary", np.nan))
        and stype.startswith("Eclipsing")
    ):
        # Eclipse solutions: eclipse_time_primary/secondary + n * period
        # Check covariance PD for fitted eclipse model parameters (t_periastron, ecosw, esinw, inclination)
        e_targets = ["t_periastron", "ecosw", "esinw", "inclination"]
        sub_names, sub_corr, status = reconstruct_active_corr_matrix(row, param_names, e_targets)
        if status != "ok":
            return False, status, []
        if not (np.isfinite(period_err) and period_err >= 0):
            return False, "bad_period_error", []

        means = []
        stds = []
        for p in sub_names:
            val = float(row.get(p, np.nan))
            err = float(row.get(f"{p}_error", np.nan))
            if not (np.isfinite(val) and np.isfinite(err) and err >= 0):
                return False, f"bad_val_or_err_{p}", []
            means.append(val)
            stds.append(err)
        means = np.array(means, dtype=np.float64)
        stds = np.array(stds, dtype=np.float64)
        L = np.linalg.cholesky(sub_corr)
        z = rng.standard_normal((N_MC_DRAWS, len(sub_names)))
        draws = means + (z @ L.T) * stds

        dt_tp = (
            draws[:, sub_names.index("t_periastron")] - float(row["t_periastron"])
            if "t_periastron" in sub_names
            else np.zeros(N_MC_DRAWS)
        )
        # Approximate phase-shift perturbation from (ecosw, esinw) uncertainties around nominal conjunction
        if "ecosw" in sub_names and "esinw" in sub_names:
            ec_d = draws[:, sub_names.index("ecosw")]
            es_d = draws[:, sub_names.index("esinw")]
            e_d = np.clip(np.hypot(ec_d, es_d), 0.0, 0.9999)
            w_d = np.degrees(np.arctan2(es_d, ec_d))
            ec_0 = float(row["ecosw"])
            es_0 = float(row["esinw"])
            e_0 = float(np.clip(np.hypot(ec_0, es_0), 0.0, 0.9999))
            w_0 = float(np.degrees(np.arctan2(es_0, ec_0)))
        else:
            e_d = w_d = e_0 = w_0 = None

        p_mc = rng.normal(period, period_err, size=N_MC_DRAWS)
        if np.any(p_mc <= 0):
            return False, "non_positive_mc_period", []

        for label, col_t, which in [
            ("primary", "eclipse_time_primary", 0),
            ("secondary", "eclipse_time_secondary", 1),
        ]:
            t0_rel = float(row.get(col_t, np.nan))
            if not np.isfinite(t0_rel):
                continue
            if e_d is not None:
                dt_phase = conj_time_rel_from_campbell(p_mc, 0.0, e_d, w_d, which) - float(
                    conj_time_rel_from_campbell(period, 0.0, e_0, w_0, which)
                )
                # Wrap phase difference to [-P/2, P/2]
                dt_phase = (dt_phase + 0.5 * period) % period - 0.5 * period
            else:
                dt_phase = np.zeros(N_MC_DRAWS)
            t0_mc_rel = t0_rel + dt_tp + dt_phase
            t0_nom_bkjd = float(tcb_rel_to_bkjd(t0_rel))
            n_min = int(math.floor((bkjd_lo - t0_nom_bkjd) / period)) - 1
            n_max = int(math.ceil((bkjd_hi - t0_nom_bkjd) / period)) + 1
            for n in range(n_min, n_max + 1):
                t_nom_rel = t0_rel + n * period
                t_nom_bkjd = float(tcb_rel_to_bkjd(t_nom_rel))
                if bkjd_lo <= t_nom_bkjd <= bkjd_hi:
                    mc_rel = t0_mc_rel + n * (p_mc - period) + n * period
                    mc_bkjd = tcb_rel_to_bkjd(mc_rel)
                    sigma_t = float(np.std(mc_bkjd, ddof=1))
                    events.append({
                        "kind": label,
                        "n_cycle": int(n),
                        "t_nom_bkjd": t_nom_bkjd,
                        "sigma_T_days": sigma_t,
                        "mc_bkjd": mc_bkjd,
                    })
        if not events:
            return True, "no_conj_in_mission_span", []
        return True, "ok", events

    # Astrometric / Spectroscopic Campbell (or Thiele-Innes OrbitalAlternative which also has Campbell cols)
    c_targets = ["period", "t_periastron", "eccentricity", "arg_periastron"]
    sub_names, sub_corr, status = reconstruct_active_corr_matrix(row, param_names, c_targets)
    if status != "ok":
        return False, status, []

    means = []
    stds = []
    for p in sub_names:
        val = float(row.get(p, np.nan))
        err = float(row.get(f"{p}_error", np.nan))
        if not (np.isfinite(val) and np.isfinite(err) and err >= 0):
            return False, f"bad_val_or_err_{p}", []
        means.append(val)
        stds.append(err)
    means = np.array(means, dtype=np.float64)
    stds = np.array(stds, dtype=np.float64)
    cov = np.outer(stds, stds) * sub_corr
    # Check covariance PD explicitly (even if a std is 0, catch negative eigenvalues)
    eigvals = np.linalg.eigvalsh(cov)
    if np.min(eigvals) < -1e-15:
        return False, "non_positive_definite_cov", []
    # Use Cholesky on correlation matrix (guaranteed PD above)
    L = np.linalg.cholesky(sub_corr)
    z = rng.standard_normal((N_MC_DRAWS, len(sub_names)))
    draws = means + (z @ L.T) * stds

    p_draws = draws[:, sub_names.index("period")] if "period" in sub_names else np.full(N_MC_DRAWS, period)
    tp_draws = draws[:, sub_names.index("t_periastron")] if "t_periastron" in sub_names else np.full(N_MC_DRAWS, float(row["t_periastron"]))
    if "eccentricity" in sub_names:
        e_draws = np.clip(draws[:, sub_names.index("eccentricity")], 0.0, 0.9999)
    else:
        e_val = float(row.get("eccentricity", 0.0))
        e_draws = np.full(N_MC_DRAWS, 0.0 if not np.isfinite(e_val) else np.clip(e_val, 0.0, 0.9999))
    if "arg_periastron" in sub_names:
        w_draws = draws[:, sub_names.index("arg_periastron")]
    else:
        w_val = float(row.get("arg_periastron", 0.0))
        w_draws = np.full(N_MC_DRAWS, 0.0 if not np.isfinite(w_val) else w_val)

    e_nom = 0.0 if not np.isfinite(row.get("eccentricity", np.nan)) else float(row["eccentricity"])
    w_nom = 0.0 if not np.isfinite(row.get("arg_periastron", np.nan)) else float(row["arg_periastron"])
    tp_nom = float(row["t_periastron"])
    if not np.isfinite(tp_nom):
        return False, "bad_t_periastron", []

    for which, label in [(0, "conj_a"), (1, "conj_b")]:
        t0_nom_rel = float(conj_time_rel_from_campbell(period, tp_nom, e_nom, w_nom, which))
        t0_mc_rel = conj_time_rel_from_campbell(p_draws, tp_draws, e_draws, w_draws, which)
        t0_nom_bkjd = float(tcb_rel_to_bkjd(t0_nom_rel))
        n_min = int(math.floor((bkjd_lo - t0_nom_bkjd) / period)) - 1
        n_max = int(math.ceil((bkjd_hi - t0_nom_bkjd) / period)) + 1
        for n in range(n_min, n_max + 1):
            t_nom_rel = t0_nom_rel + n * period
            t_nom_bkjd = float(tcb_rel_to_bkjd(t_nom_rel))
            if bkjd_lo <= t_nom_bkjd <= bkjd_hi:
                mc_rel = t0_mc_rel + n * p_draws
                mc_bkjd = tcb_rel_to_bkjd(mc_rel)
                sigma_t = float(np.std(mc_bkjd, ddof=1))
                events.append({
                    "kind": label,
                    "n_cycle": int(n),
                    "t_nom_bkjd": t_nom_bkjd,
                    "sigma_T_days": sigma_t,
                    "mc_bkjd": mc_bkjd,
                })

    if not events:
        return True, "no_conj_in_mission_span", []
    return True, "ok", events


def _urlopen_retry(url, timeout=60, retries=5):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-section4-count/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404 or attempt == retries - 1:
                raise
            time.sleep(min(20, 2 ** attempt))
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(min(20, 2 ** attempt))


def list_kepler_tpfs(kepid):
    pre = f"{int(kepid) // 100000:04d}"
    base_url = f"https://archive.stsci.edu/missions/kepler/target_pixel_files/{pre}/{int(kepid):09d}/"
    try:
        html = _urlopen_retry(base_url, timeout=30, retries=3).decode("utf-8", "ignore")
    except Exception:
        return []
    files = sorted(set(re.findall(rf"kplr{int(kepid):09d}-\d+_lpd-targ\.fits\.gz", html)))
    return [(base_url + fn, fn) for fn in files]


def list_k2_tpfs(epic):
    """Query MAST API for K2 TPF download URLs for an EPIC ID."""
    payload = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "params": {
            "columns": "dataURL,obs_id,t_min,t_max",
            "filters": [
                {"paramName": "obs_collection", "values": ["K2"]},
                {"paramName": "target_name", "values": [f"ktwo{int(epic):09d}"]},
                {"paramName": "dataproduct_type", "values": ["timeseries"]},
            ],
        },
    }
    url = "https://mast.stsci.edu/api/v0/invoke?request=" + urllib.parse.quote(json.dumps(payload))
    try:
        raw = _urlopen_retry(url, timeout=30, retries=3)
        obj = json.loads(raw.decode("utf-8"))
        data = obj.get("data", [])
    except Exception:
        return []
    out = []
    for row in data:
        obs_id = row.get("obs_id", "")
        # Retrieve product list for each K2 obs_id to find lpd-targ.fits.gz
        prod_payload = {
            "service": "Mast.Caom.Products",
            "format": "json",
            "params": {"obsid": str(row.get("obsid", ""))} if "obsid" in row else {"obs_id": obs_id},
        }
        # Prefer direct MAST download for standard K2 TPF filename pattern from obs_id
        m = re.search(r"ktwo(\d{9})-c(\d{2,3})", obs_id)
        if m:
            eid, camp_str = m.group(1), m.group(2)
            camp_int = int(camp_str)
            if camp_int == 10:
                c_variants = [("c101", "c101"), ("c102", "c102")]
            elif camp_int == 11:
                c_variants = [("c111", "c111"), ("c112", "c112")]
            else:
                dir_c = f"c{camp_int}"
                file_c = f"c{camp_int:02d}"
                c_variants = [(dir_c, file_c)]
            for dir_c, file_c in c_variants:
                fn = f"ktwo{eid}-{file_c}_lpd-targ.fits.gz"
                dl_url = f"https://archive.stsci.edu/missions/k2/target_pixel_files/{dir_c}/{eid[:4]}00000/{eid[4:6]}000/{fn}"
                out.append((dl_url, fn))
    # Dedupe preserving order
    seen = set()
    uniq = []
    for u_item, fn in out:
        if fn not in seen:
            seen.add(fn)
            uniq.append((u_item, fn))
    return uniq


def download_tpf_file(url, fname, survey):
    sdir = os.path.join(TPF_CACHE_DIR, survey)
    os.makedirs(sdir, exist_ok=True)
    path = os.path.join(sdir, fname)
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return path
    data = _urlopen_retry(url, timeout=60, retries=3)
    with open(path, "wb") as f:
        f.write(data)
    return path


def read_tpf_metadata_only(tpf_path):
    """
    Strictly reads TIME, QUALITY, aperture HDU (index 2) + WCS only.
    Never reads any photometric intensity column.
    """
    with fits.open(tpf_path, memmap=False) as hdul:
        hdr0 = hdul[0].header
        d = hdul[1].data
        t = np.asarray(d["TIME"], dtype=np.float64)
        q = np.asarray(d["QUALITY"], dtype=np.int64)
        ap = np.asarray(hdul[2].data)
        wcs = WCS(hdul[2].header)
        quarter = hdr0.get("QUARTER", hdr0.get("CAMPAIGN", -1))
    valid_t = np.isfinite(t)
    if not np.any(valid_t):
        return None
    t_med_bkjd = float(np.median(t[valid_t]))
    t_obs_epoch = Time(t_med_bkjd + BKJD_OFFSET, format="jd", scale="tdb")
    return {
        "quarter": int(quarter) if quarter is not None else -1,
        "t": t[valid_t],
        "q": q[valid_t],
        "ap": ap,
        "wcs": wcs,
        "t_min": float(np.min(t[valid_t])),
        "t_max": float(np.max(t[valid_t])),
        "obs_epoch_tdb": t_obs_epoch,
    }


def propagate_ra_dec_to_epoch(ra, dec, pmra, pmdec, obs_epoch_tdb):
    """Propagate Gaia DR4 (ra, dec) from J2017.5 (TCB) to obs_epoch_tdb using pmra, pmdec."""
    pm_ra_val = 0.0 if not np.isfinite(pmra) else float(pmra)
    pm_dec_val = 0.0 if not np.isfinite(pmdec) else float(pmdec)
    t_ref = Time(GAIA_DR4_REF_EPOCH_JD_TCB, format="jd", scale="tcb")
    sc = SkyCoord(
        ra=float(ra) * u.deg,
        dec=float(dec) * u.deg,
        pm_ra_cosdec=pm_ra_val * u.mas / u.yr,
        pm_dec=pm_dec_val * u.mas / u.yr,
        obstime=t_ref,
        frame="icrs",
    )
    sc_obs = sc.apply_space_motion(new_obstime=obs_epoch_tdb)
    return float(sc_obs.ra.deg), float(sc_obs.dec.deg)


def check_in_tpf_mask(ra_obs, dec_obs, meta):
    ap = meta["ap"]
    ny, nx = ap.shape
    in_stamp = (ap & 1) > 0
    xp, yp = meta["wcs"].world_to_pixel_values(ra_obs, dec_obs)
    xp, yp = float(xp), float(yp)
    ix, iy = int(round(xp)), int(round(yp))
    return (0 <= ix < nx) and (0 <= iy < ny) and bool(in_stamp[iy, ix])


def evaluate_event_on_tpf(ev, meta):
    """
    Evaluate coverage_ge_50pct and prob_in_window_ge_90pct for a single conjunction event
    against a single TPF's (TIME, QUALITY) arrays.
    """
    t = meta["t"]
    q = meta["q"]
    t_nom = ev["t_nom_bkjd"]
    w_lo = t_nom - WINDOW_HALF_DAYS
    w_hi = t_nom + WINDOW_HALF_DAYS
    in_win = (t >= w_lo) & (t <= w_hi)
    n_win = int(np.sum(in_win))
    if n_win == 0:
        return 0.0, 0.0
    n_good = int(np.sum(in_win & (q == 0)))
    expected = max(1.0, (2.0 * WINDOW_HALF_DAYS) / CADENCE_DAYS)
    cov_frac = min(1.0, n_good / expected)

    # Observed good-coverage window: any MC draw within +/- 0.5*CADENCE_DAYS of a QUALITY==0 timestamp
    t_good = np.sort(t[in_win & (q == 0)])
    if len(t_good) == 0:
        return cov_frac, 0.0
    mc = ev["mc_bkjd"]
    idx = np.searchsorted(t_good, mc)
    d_left = np.where(idx > 0, np.abs(mc - t_good[np.maximum(idx - 1, 0)]), np.inf)
    d_right = np.where(idx < len(t_good), np.abs(t_good[np.minimum(idx, len(t_good) - 1)] - mc), np.inf)
    d_min = np.minimum(d_left, d_right)
    prob_in_win = float(np.mean(d_min <= 0.5 * CADENCE_DAYS))
    return cov_frac, prob_in_win


def run_survey(survey, bit_index_params):
    t_start = time.time()
    fits_path = os.path.join(DATA_DIR, f"{survey}_dr4_20arcsec.fits")
    id_col = "epic_number" if survey == "k2" else "kepid"
    if not os.path.exists(fits_path):
        raise FileNotFoundError(f"Missing crossmatch FITS: {fits_path}")

    funnel = {
        "survey": survey,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "crossmatch_fits": fits_path,
    }

    # --- STEP 1: Stream crossmatch FITS with memmap=True ---
    log(f"[{survey}] Step 1: Streaming {fits_path} with memmap=True...")
    scrub_ids = load_scrub_ids()
    kept_chunks = []
    n_total_rows = 0
    n_after_mag_sep = 0
    n_after_scrub = 0
    n_after_nss_flag = 0
    step = 200000
    with fits.open(fits_path, memmap=True) as hdul:
        hdr = hdul[1].header
        n_total_rows = int(hdr["NAXIS2"])
        data = hdul[1].data
        for i0 in range(0, n_total_rows, step):
            i1 = min(n_total_rows, i0 + step)
            sl = data[i0:i1]
            gmag = np.asarray(sl["phot_g_mean_mag"], dtype=np.float64)
            ang = np.asarray(sl["ang_dist"], dtype=np.float64)
            mask = (gmag > 14.5) | ((ang >= 4.0) & (ang <= 20.0))
            n_after_mag_sep += int(np.sum(mask))
            if not np.any(mask):
                continue
            sids = np.asarray(sl["source_id"][mask], dtype=np.int64)
            not_scrub = np.array([int(s) not in scrub_ids for s in sids], dtype=bool)
            n_after_scrub += int(np.sum(not_scrub))
            if not np.any(not_scrub):
                continue
            idx_keep = np.where(mask)[0][not_scrub]
            # Check nss_tables column if present to narrow TAP upload size safely
            nss_tabs = sl["nss_tables"][idx_keep]
            has_two_body = np.array(
                ["two_body_orbit" in {t.strip() for t in str(x).split(",")} for x in nss_tabs],
                dtype=bool,
            )
            n_after_nss_flag += int(np.sum(has_two_body))
            if not np.any(has_two_body):
                continue
            idx_final = idx_keep[has_two_body]
            chunk_df = pd.DataFrame({
                "target_id": np.asarray(sl[id_col][idx_final], dtype=np.int64),
                "source_id": np.asarray(sl["source_id"][idx_final], dtype=np.int64),
                "ra": np.asarray(sl["ra"][idx_final], dtype=np.float64),
                "dec": np.asarray(sl["dec"][idx_final], dtype=np.float64),
                "pmra": np.asarray(sl["pmra"][idx_final], dtype=np.float64),
                "pmdec": np.asarray(sl["pmdec"][idx_final], dtype=np.float64),
                "phot_g_mean_mag": np.asarray(sl["phot_g_mean_mag"][idx_final], dtype=np.float64),
                "ang_dist": np.asarray(sl["ang_dist"][idx_final], dtype=np.float64),
                "in_1to1": np.asarray(sl["in_1to1"][idx_final], dtype=bool),
                "nss_solution_types": [str(x) for x in sl["nss_solution_types"][idx_final]],
            })
            kept_chunks.append(chunk_df)

    xmatch_df = pd.concat(kept_chunks, ignore_index=True) if kept_chunks else pd.DataFrame()
    funnel["step1_total_xmatch_rows"] = n_total_rows
    funnel["step1_after_mag_or_sep_cut"] = n_after_mag_sep
    funnel["step1_after_scrub_list_removal"] = n_after_scrub
    funnel["step1_scrub_removed_rows"] = n_after_mag_sep - n_after_scrub
    funnel["step1_after_has_nss_two_body_orbit"] = n_after_nss_flag
    funnel["step1_unique_source_ids"] = int(xmatch_df["source_id"].nunique()) if len(xmatch_df) else 0
    log(
        f"[{survey}] Step 1 done: total={n_total_rows}, mag|sep={n_after_mag_sep}, "
        f"after_scrub={n_after_scrub}, has_nss_two_body_orbit={n_after_nss_flag} "
        f"(unique sources={funnel['step1_unique_source_ids']})"
    )

    # --- STEP 2: Verify live schema & async TAP chunked fetch ---
    cols_present = verify_live_schema(bit_index_params)
    nss_df = fetch_nss_chunked(survey, xmatch_df["source_id"].tolist(), cols_present, chunk_size=10000)
    funnel["step2_nss_rows_fetched"] = int(len(nss_df))
    funnel["step2_unique_nss_source_ids"] = int(nss_df["source_id"].nunique()) if len(nss_df) else 0
    log(f"[{survey}] Step 2 done: fetched {len(nss_df)} nss_two_body_orbit rows")

    # Save raw solution_type breakdown
    if len(nss_df):
        funnel["step2_solution_types"] = {str(k): int(v) for k, v in nss_df["solution_type"].value_counts().items()}

    # --- STEP 3: Period > 20 d, |cos i| < 0.05 (Campbell / Thiele-Innes / eclipse_time_only_no_inc) ---
    p_mask = np.isfinite(nss_df["period"]) & (nss_df["period"] > 20.0)
    nss_p = nss_df[p_mask].copy()
    funnel["step3_after_period_gt_20d"] = int(len(nss_p))

    cats = []
    cos_i_vals = []
    for _, row in nss_p.iterrows():
        inc_deg = float(row.get("inclination", np.nan))
        if np.isfinite(inc_deg):
            ci = abs(math.cos(math.radians(inc_deg)))
            cos_i_vals.append(ci)
            if ci < 0.05:
                cats.append("campbell_inc")
            else:
                cats.append("drop_inc")
            continue
        A = float(row.get("a_thiele_innes", np.nan))
        B = float(row.get("b_thiele_innes", np.nan))
        F = float(row.get("f_thiele_innes", np.nan))
        G = float(row.get("g_thiele_innes", np.nan))
        if all(np.isfinite(x) for x in [A, B, F, G]):
            inc_rad = derive_inc_from_thiele_innes(A, B, F, G)
            if np.isfinite(inc_rad):
                ci = abs(math.cos(inc_rad))
                cos_i_vals.append(ci)
                if ci < 0.05:
                    cats.append("thiele_innes_inc")
                else:
                    cats.append("drop_inc")
                continue
        et1 = float(row.get("eclipse_time_primary", np.nan))
        et2 = float(row.get("eclipse_time_secondary", np.nan))
        if np.isfinite(et1) or np.isfinite(et2):
            cos_i_vals.append(np.nan)
            cats.append("eclipse_time_only_no_inc")
        else:
            cos_i_vals.append(np.nan)
            cats.append("drop_no_inc_no_eclipse_time")

    nss_p["geometry_category"] = cats
    nss_p["abs_cos_i"] = cos_i_vals
    funnel["step3_geometry_breakdown_pre_inc_cut"] = {
        str(k): int(v) for k, v in nss_p["geometry_category"].value_counts().items()
    }
    nss_pass = nss_p[nss_p["geometry_category"].isin(["campbell_inc", "thiele_innes_inc", "eclipse_time_only_no_inc"])].copy()
    funnel["step3_after_geometry_cut"] = int(len(nss_pass))
    funnel["step3_campbell_inc_passed"] = int((nss_pass["geometry_category"] == "campbell_inc").sum())
    funnel["step3_thiele_innes_inc_passed"] = int((nss_pass["geometry_category"] == "thiele_innes_inc").sum())
    funnel["step3_eclipse_time_only_no_inc_passed"] = int((nss_pass["geometry_category"] == "eclipse_time_only_no_inc").sum())
    log(
        f"[{survey}] Step 3 done: period>20d={len(nss_p)}, "
        f"geometry_passed={len(nss_pass)} "
        f"(campbell={funnel['step3_campbell_inc_passed']}, "
        f"TI={funnel['step3_thiele_innes_inc_passed']}, "
        f"eclipse_only_no_inc={funnel['step3_eclipse_time_only_no_inc_passed']})"
    )

    # --- STEP 4 & 5: Conjunction epochs (BKJD via TCB->TDB) + MC covariance propagation ---
    rng = np.random.default_rng(RNG_SEED)
    bkjd_lo, bkjd_hi = SURVEY_BKJD_BOUNDS[survey]
    drop_reasons = {}
    cand_records = []
    # Deduplicate target_id + source_id map from xmatch
    xmatch_by_src = xmatch_df.groupby("source_id")

    for _, row in nss_pass.iterrows():
        sid = int(row["source_id"])
        cat = str(row["geometry_category"])
        ok, status, events = sample_conjunctions_mc(row, cat, bit_index_params, bkjd_lo, bkjd_hi, rng)
        if not ok:
            drop_reasons[status] = drop_reasons.get(status, 0) + 1
            continue
        if not events:
            drop_reasons["no_conj_in_mission_span"] = drop_reasons.get("no_conj_in_mission_span", 0) + 1
            continue
        # Pair with each target_id in crossmatch (usually 1, sometimes multiple nearby)
        if sid not in xmatch_by_src.groups:
            continue
        xm_rows = xmatch_by_src.get_group(sid)
        for _, xrow in xm_rows.iterrows():
            cand_records.append({
                "target_id": int(xrow["target_id"]),
                "source_id": sid,
                "solution_id": int(row["solution_id"]),
                "solution_type": str(row["solution_type"]),
                "geometry_category": cat,
                "period": float(row["period"]),
                "abs_cos_i": float(row["abs_cos_i"]) if np.isfinite(row["abs_cos_i"]) else np.nan,
                "ra": float(xrow["ra"]),
                "dec": float(xrow["dec"]),
                "pmra": float(xrow["pmra"]),
                "pmdec": float(xrow["pmdec"]),
                "phot_g_mean_mag": float(xrow["phot_g_mean_mag"]),
                "ang_dist": float(xrow["ang_dist"]),
                "events": events,
            })

    funnel["step4_5_drop_reasons"] = drop_reasons
    funnel["step4_5_dropped_non_pd_total"] = int(sum(v for k, v in drop_reasons.items() if "positive_definite" in k))
    funnel["step4_5_candidates_with_mc_conj"] = int(len(cand_records))
    funnel["step4_5_unique_target_ids"] = int(len({c["target_id"] for c in cand_records}))
    log(
        f"[{survey}] Step 4 & 5 done: candidates={len(cand_records)} "
        f"(unique targets={funnel['step4_5_unique_target_ids']}), drop_reasons={drop_reasons}"
    )

    # --- STEP 6: Download TPFs (TIME, QUALITY, aperture HDU + WCS only) & evaluate 4 flags ---
    log(f"[{survey}] Step 6: Checking TPF availability and evaluating 4 flags for {len(cand_records)} pairs...")
    tpf_meta_cache = {}
    out_rows = []
    n_tpf_found = 0
    for idx_c, rec in enumerate(cand_records):
        tid = rec["target_id"]
        if tid not in tpf_meta_cache:
            meta_ckpt_dir = os.path.join(CHECKPOINT_DIR, survey, "tpf_meta")
            os.makedirs(meta_ckpt_dir, exist_ok=True)
            meta_ckpt_path = os.path.join(meta_ckpt_dir, f"{tid}.pkl")
            if os.path.exists(meta_ckpt_path):
                with open(meta_ckpt_path, "rb") as mf:
                    tpf_meta_cache[tid] = pickle.load(mf)
            else:
                if survey == "k2":
                    tpf_list = list_k2_tpfs(tid)
                else:
                    tpf_list = list_kepler_tpfs(tid)
                def _fetch_one(item):
                    dl_url, fn = item
                    try:
                        lp = download_tpf_file(dl_url, fn, survey)
                        return read_tpf_metadata_only(lp)
                    except Exception as e:
                        log(f"  WARN TPF download/read failed for {tid}/{fn}: {e}")
                        return None
                if len(tpf_list) > 1:
                    with ThreadPoolExecutor(max_workers=12) as ex:
                        metas = [m for m in ex.map(_fetch_one, tpf_list) if m is not None]
                else:
                    metas = [m for m in (_fetch_one(x) for x in tpf_list) if m is not None]
                if len(metas) > 0:
                    with open(meta_ckpt_path, "wb") as mf:
                        pickle.dump(metas, mf)
                tpf_meta_cache[tid] = metas
        metas = tpf_meta_cache[tid]
        if metas:
            n_tpf_found += 1

        in_tpf_mask_any = False
        conj_in_span_any = False
        cov_ge_50_any = False
        prob_ge_90_any = False
        testable_any = False

        best_t_n = np.nan
        best_sigma_t = np.inf
        best_cov = 0.0
        best_prob = 0.0
        best_quarter = -1
        best_flags = (False, False, False, False)

        for meta in metas:
            ra_obs, dec_obs = propagate_ra_dec_to_epoch(
                rec["ra"], rec["dec"], rec["pmra"], rec["pmdec"], meta["obs_epoch_tdb"]
            )
            f_mask = check_in_tpf_mask(ra_obs, dec_obs, meta)
            if f_mask:
                in_tpf_mask_any = True
            for ev in rec["events"]:
                f_span = meta["t_min"] <= ev["t_nom_bkjd"] <= meta["t_max"]
                if not f_span:
                    continue
                conj_in_span_any = True
                cov_frac, prob_win = evaluate_event_on_tpf(ev, meta)
                f_cov = cov_frac >= 0.5
                f_prob = prob_win >= 0.9
                if f_cov:
                    cov_ge_50_any = True
                if f_prob:
                    prob_ge_90_any = True
                is_testable = f_mask and f_span and f_cov and f_prob
                if is_testable:
                    testable_any = True
                # Track tightest timing event (prioritizing testable)
                cand_key = (not is_testable, not f_mask, ev["sigma_T_days"])
                best_key = (not (all(best_flags)), not best_flags[0], best_sigma_t)
                if cand_key < best_key:
                    best_t_n = ev["t_nom_bkjd"]
                    best_sigma_t = ev["sigma_T_days"]
                    best_cov = cov_frac
                    best_prob = prob_win
                    best_quarter = meta["quarter"]
                    best_flags = (f_mask, f_span, f_cov, f_prob)

        if np.isnan(best_t_n) and rec["events"]:
            ev0 = min(rec["events"], key=lambda e: e["sigma_T_days"])
            best_t_n = ev0["t_nom_bkjd"]
            best_sigma_t = ev0["sigma_T_days"]

        out_rows.append({
            "target_id": rec["target_id"],
            "source_id": rec["source_id"],
            "solution_id": rec["solution_id"],
            "solution_type": rec["solution_type"],
            "geometry_category": rec["geometry_category"],
            "period_days": rec["period"],
            "abs_cos_i": rec["abs_cos_i"],
            "phot_g_mean_mag": rec["phot_g_mean_mag"],
            "ang_dist_arcsec": rec["ang_dist"],
            "ra_j2017_5": rec["ra"],
            "dec_j2017_5": rec["dec"],
            "pmra_mas_yr": rec["pmra"],
            "pmdec_mas_yr": rec["pmdec"],
            "quarter_or_campaign": best_quarter,
            "t_N_bkjd": best_t_n,
            "sigma_T_days": best_sigma_t if np.isfinite(best_sigma_t) else np.nan,
            "coverage_frac": best_cov,
            "prob_in_window": best_prob,
            "in_tpf_mask": bool(in_tpf_mask_any),
            "conj_in_tpf_span": bool(conj_in_span_any),
            "coverage_ge_50pct": bool(cov_ge_50_any),
            "prob_in_window_ge_90pct": bool(prob_ge_90_any),
            "testable": bool(testable_any),
        })
        if (idx_c + 1) % 25 == 0 or (idx_c + 1) == len(cand_records):
            log(f"  TPF check progress: {idx_c + 1}/{len(cand_records)} (with TPF: {n_tpf_found})")

    res_df = pd.DataFrame(out_rows)
    if len(res_df):
        res_df = res_df.sort_values(["testable", "sigma_T_days", "source_id"], ascending=[False, True, True])
        testable_df = res_df[res_df["testable"]].copy()
    else:
        testable_df = res_df.copy()

    n_testable_rows = int(len(testable_df))
    n_testable_unique_src = int(testable_df["source_id"].nunique()) if len(testable_df) else 0
    verdict = "STOP" if n_testable_unique_src < 10 else "PROCEED"

    funnel["step6_pairs_with_tpf"] = int(n_tpf_found)
    funnel["step6_in_tpf_mask"] = int(res_df["in_tpf_mask"].sum()) if len(res_df) else 0
    funnel["step6_conj_in_tpf_span"] = int(res_df["conj_in_tpf_span"].sum()) if len(res_df) else 0
    funnel["step6_coverage_ge_50pct"] = int(res_df["coverage_ge_50pct"].sum()) if len(res_df) else 0
    funnel["step6_prob_in_window_ge_90pct"] = int(res_df["prob_in_window_ge_90pct"].sum()) if len(res_df) else 0
    funnel["N_testable_pairs"] = n_testable_rows
    funnel["N_testable"] = n_testable_unique_src
    funnel["verdict"] = verdict
    funnel["elapsed_seconds"] = round(time.time() - t_start, 2)

    funnel_path = os.path.join(BASE_DIR, f"{survey}_funnel.json")
    with open(funnel_path, "w") as f:
        json.dump(funnel, f, indent=2)

    all_csv_path = os.path.join(BASE_DIR, f"{survey}_all_evaluated.csv")
    res_df.to_csv(all_csv_path, index=False)

    testable_csv_path = os.path.join(BASE_DIR, f"{survey}_testable_targets.csv")
    testable_df.to_csv(testable_csv_path, index=False)

    log(f"[{survey}] COMPLETE: N_testable={n_testable_unique_src} unique sources ({n_testable_rows} pairs), verdict={verdict}")
    log(f"  Saved {funnel_path}")
    log(f"  Saved {testable_csv_path}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--survey", choices=["k2", "kepler"], required=True)
    args = parser.parse_args()
    bit_index_params = load_bit_index_params()
    run_survey(args.survey, bit_index_params)


if __name__ == "__main__":
    main()
