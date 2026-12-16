"""
tke_turbulence.py -- HRRR TKE vs. ARM Doppler lidar vertical-velocity variance (w'^2) on the
22 event days (JJA 2023), 07-19 CDT (CDT = UTC-5). Version 2: lidar quality screening built in.

Lidar screening: keep the continuous valid column from the surface up, with SNR >= SNR_MIN and
noise < NOISE_FRAC * w'^2 (or noise not reported); stop at the first failing gate.
Turbulence depth: first height above the profile maximum where the quantity falls below 10% of
that maximum (lowest 3 km). Undetermined if the good lidar signal ends first.
HRRR TKE = 0.5(u'^2+v'^2+w'^2); lidar measures w'^2 only (TKE = 1.5 w'^2 if isotropic).

Outputs (data/derived/):
  tke_turbulence_hourly.csv   one row per day-hour: depths, peaks, magnitudes (also used for timing)
  tke_profiles_composite.csv  median profiles at 10, 13, 16 CDT on a 50-m grid
"""
import glob
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
DATA, DER = ROOT / "data", ROOT / "data" / "derived"
pd.set_option("display.width", 140)

ZMAX, FRAC, ZMIN_LIDAR = 3000.0, 0.10, 90.0
SNR_MIN, NOISE_FRAC = 0.015, 0.5
ZG = np.arange(0, 3001, 50.0)


def depth_and_peak(z, x):
    """(depth, height of maximum, maximum); depth = first height above the max where x < FRAC*max."""
    ok = np.isfinite(z) & np.isfinite(x) & (z <= ZMAX)
    z, x = z[ok], x[ok]
    if z.size < 4 or np.nanmax(x) <= 0:
        return np.nan, np.nan, np.nan
    o = np.argsort(z)
    z, x = z[o], x[o]
    k = int(np.argmax(x))
    xmax = x[k]
    below = np.nonzero(x[k:] < FRAC * xmax)[0]
    if below.size == 0:
        return np.nan, z[k], xmax
    j = k + below[0]
    z0, z1, x0, x1 = z[j - 1], z[j], x[j - 1], x[j]
    d = z1 if x0 == x1 else z0 + (FRAC * xmax - x0) * (z1 - z0) / (x1 - x0)
    return d, z[k], xmax


def clean_column(z, w2, snr, noise):
    ok = np.isfinite(w2) & (snr >= SNR_MIN) & (np.isnan(noise) | (noise < NOISE_FRAC * w2))
    out = np.full_like(w2, np.nan)
    for k in np.argsort(z):
        if z[k] < ZMIN_LIDAR:
            continue
        if not ok[k]:
            break
        out[k] = w2[k]
    return out


def read_wgrib_levels(path, var):
    out = {}
    for line in open(path):
        p = line.strip().split(":")
        if "val=" in line and p[3] == var and p[4].endswith("hybrid level"):
            out[int(p[4].split()[0])] = float(line.rsplit("val=", 1)[1])
    return out


days = {}
for name, kind in (("days_clear.txt", "clear"), ("days_shallow_cu.txt", "shallow_cu")):
    for d in (DATA / "events" / name).read_text().split():
        days[d] = kind
hrrr_csv = pd.read_csv(DER / "hrrr_pblh.csv")
hrrr_csv["day"] = hrrr_csv["day"].astype(str)

rows, prof_h, prof_l = [], [], []
interval = None
for d, kind in sorted(days.items()):
    lf = sorted(glob.glob(str(DATA / "arm" / "sgpdlprofwstats4newsC1.c1" / f"*{d}*")))
    if not lf:
        continue
    ds = xr.open_dataset(lf[0], decode_times=False)
    zl = ds["height"].values.astype(float)
    wv = ds["w_variance"].values.astype(float)
    wv[(wv < 0) | (wv > 50)] = np.nan
    snr = ds["snr"].values.astype(float)
    nz = ds["noise"].values.astype(float) if "noise" in ds else np.full_like(wv, np.nan)
    if "time_bounds" in ds:
        tb = ds["time_bounds"].values
        tc = tb.mean(axis=1) / 3600.0
        interval = np.median(tb[:, 1] - tb[:, 0]) / 60
    else:
        tc = ds["time"].values / 3600.0
    ds.close()

    for fxx in range(0, 13):                                   # 12-24 UTC = 07-19 CDT
        hutc = 12 + fxx
        i = int(np.argmin(np.abs(tc - hutc)))
        if abs(tc[i] - hutc) > 0.5:
            continue
        xl = clean_column(zl, wv[i], snr[i], nz[i])
        dl, pl, ml = depth_and_peak(zl, xl)

        tk = DATA / "hrrr" / d / f"tke_f{fxx:02d}_SGP.txt"
        nat = DATA / "hrrr" / d / f"nat_f{fxx:02d}_SGP.txt"
        sfc = DATA / "hrrr" / d / f"sfc_f{fxx:02d}_SGP.txt"
        dh = ph = mh = np.nan
        if tk.exists() and nat.exists() and sfc.exists():
            tke, hgt = read_wgrib_levels(tk, "TKE"), read_wgrib_levels(nat, "HGT")
            zs = next(float(l.rsplit("val=", 1)[1]) for l in open(sfc) if ":HGT:surface:" in l)
            lev = sorted(set(tke) & set(hgt))
            zh = np.array([hgt[n] - zs for n in lev])
            xh = np.array([tke[n] for n in lev])
            dh, ph, mh = depth_and_peak(zh, xh)
            o = np.argsort(zh)
            prof_h.append({"hcdt": hutc - 5, "x": np.interp(ZG, zh[o], xh[o], left=np.nan, right=np.nan)})
        okl = np.isfinite(xl)
        if okl.sum() > 4:
            prof_l.append({"hcdt": hutc - 5, "x": np.interp(ZG, zl[okl], xl[okl], left=np.nan, right=np.nan)})
        r = hrrr_csv[(hrrr_csv.day == d) & (hrrr_csv.fxx == fxx)]
        rows.append({"day": d, "type": kind, "hcdt": hutc - 5,
                     "lidar_depth": dl, "hrrr_tke_depth": dh, "lidar_peak_z": pl, "hrrr_peak_z": ph,
                     "lidar_max_w2": ml, "hrrr_max_tke": mh,
                     "lidar_top_valid": np.nanmax(np.where(okl, zl, np.nan)) if okl.any() else np.nan,
                     "hrrr_ri25": r.ri25.iloc[0] if len(r) else np.nan,
                     "hrrr_hpbl": r.hpbl_native.iloc[0] if len(r) else np.nan})

t = pd.DataFrame(rows)
t["ratio"] = t.hrrr_max_tke / t.lidar_max_w2
t.to_csv(DER / "tke_turbulence_hourly.csv", index=False)
print(f"lidar averaging interval: {interval:.0f} min" if interval else "lidar averaging interval: n/a")
print(f"day-hours: {len(t)} over {t.day.nunique()} days; lidar depth determined for {t.lidar_depth.notna().sum()}")

per = lambda h: "morning (07-11)" if h < 12 else "midday (12-14)" if h < 15 else "afternoon (15-19)"
t["period"] = t.hcdt.map(per)
cols = ["lidar_depth", "hrrr_tke_depth", "hrrr_ri25", "hrrr_hpbl", "lidar_peak_z", "hrrr_peak_z",
        "lidar_max_w2", "hrrr_max_tke", "ratio", "lidar_top_valid"]
order = ["morning (07-11)", "midday (12-14)", "afternoon (15-19)"]
s = t.groupby("period")[cols].median().reindex(order)
s.loc["all"] = t[cols].median()
s["n_lidar_depth"] = [t[t.period == p].lidar_depth.notna().sum() for p in order] + [t.lidar_depth.notna().sum()]
print("\nMedians (m AGL; w'^2, TKE in m2 s-2)\n")
print(s.round(2).to_string())
dd = (t.hrrr_ri25 - t.lidar_depth).dropna()
if len(dd):
    print(f"\nHRRR bulk-Ri PBLH minus lidar turbulence depth: median {dd.median():.0f} m, "
          f"IQR {dd.quantile(.25):.0f} to {dd.quantile(.75):.0f} m (n={dd.size}); "
          f"r = {t[['lidar_depth', 'hrrr_ri25']].corr().iloc[0, 1]:.2f}")

comp = {"z": ZG}
for h in (10, 13, 16):
    for name, pl in (("hrrr_tke", prof_h), ("lidar_w2", prof_l)):
        arr = np.array([p["x"] for p in pl if p["hcdt"] == h])
        comp[f"{name}_{h:02d}"] = np.nanmedian(arr, axis=0) if len(arr) else np.full(ZG.size, np.nan)
pd.DataFrame(comp).to_csv(DER / "tke_profiles_composite.csv", index=False)
print("\nsaved:", DER / "tke_turbulence_hourly.csv", ",", DER / "tke_profiles_composite.csv")
