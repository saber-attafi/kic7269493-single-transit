"""
q13_neighbors_v2.py -- same-channel version of q13_neighbors_7269493.py
Put it in the same folder as the original (it reuses its download and measurement code).
  * comparison stars = nearest KOI hosts on the sky, kept only if their Q13 header
    shows the SAME module and output as the candidate
  * stars with a catalogued transit inside the window are skipped
  * step check on raw SAP (no detrending) and quality flags around the event
"""
import os
import numpy as np
import pandas as pd
import astropy.io.fits as fits
import q13_neighbors_7269493 as Q

HERE = os.path.dirname(os.path.abspath(__file__))
KIC = 7269493
Q13 = "kplr{:09d}-2012179063303_llc.fits"


def has_known_transit(koi, kic):
    for r in koi[(koi.kepid == kic) & koi.koi_period.notna() & koi.koi_time0bk.notna()].itertuples():
        n = round((Q.TC - r.koi_time0bk) / r.koi_period)
        off_h = abs(Q.TC - (r.koi_time0bk + n * r.koi_period)) * 24
        dur = r.koi_duration if np.isfinite(r.koi_duration) else 3.0
        if off_h < (Q.DUR_H + dur) / 2:
            return True
    return False


def raw_levels():
    path = Q.download_llc(KIC, Q13.format(KIC))
    with fits.open(path) as h:
        d = h[1].data
        t = d["TIME"].astype(float)
        sap = d["SAP_FLUX"].astype(float)
        q = d["SAP_QUALITY"].astype(int)
    ok = np.isfinite(t) & np.isfinite(sap) & (q == 0)
    med = np.median(sap[ok])
    print("\nraw SAP, relative to quarter median (a transit returns to its old level):")
    for name, a, b in (("before", -1.0, -0.15), ("during", -Q.HALF_D, Q.HALF_D), ("after", 0.15, 1.0)):
        m = ok & (t >= Q.TC + a) & (t <= Q.TC + b)
        v = (np.median(sap[m]) / med - 1) * 1e6 if m.any() else np.nan
        print(f"  {name:7s}{v:+9.0f} ppm  (n={int(m.sum())})")
    bad = np.isfinite(t) & (np.abs(t - Q.TC) < 1.0) & (q != 0)
    print("quality flags within 1 d:", [(round(float(a), 2), int(b)) for a, b in zip(t[bad], q[bad])] or "none")


def main(n_want=10, radius_deg=0.8):
    koi = pd.read_csv(os.path.join(HERE, "data", "koi_dr25.txt.gz"), sep="\t", low_memory=False)
    me = koi[koi.kepid == KIC].iloc[0]
    h = koi.drop_duplicates("kepid").copy()
    h["sep"] = np.hypot((h.degree_ra - me.degree_ra) * np.cos(np.radians(me.degree_dec)),
                        h.degree_dec - me.degree_dec)
    h = h[(h.kepid != KIC) & (h.sep < radius_deg)].sort_values("sep")
    own = Q.check_one_q13(dict(kepid=KIC, kepoi_name=me.kepoi_name))
    if own["status"] != "ok":
        raise SystemExit(f"candidate not measurable: {own}")
    rows = [dict(own, sep_deg=0.0)]
    for r in h.itertuples():
        if len(rows) > n_want:
            break
        if has_known_transit(koi, r.kepid):
            continue
        res = Q.check_one_q13(dict(kepid=r.kepid, kepoi_name=r.kepoi_name))
        if res["status"] == "ok" and (res["mod"], res["out"]) == (own["mod"], own["out"]):
            rows.append(dict(res, sep_deg=round(r.sep, 3)))
    df = pd.DataFrame(rows)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    df.to_csv(os.path.join(HERE, "results", "q13_same_channel.csv"), index=False)
    print(df.to_string(index=False))
    print(f"\n{len(df) - 1} same-channel neighbours (module {own['mod']}, output {own['out']})")
    raw_levels()


if __name__ == "__main__":
    main()
