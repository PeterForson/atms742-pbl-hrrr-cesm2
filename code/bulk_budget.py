"""
bulk_budget.py -- bulk TKE-budget balance: buoyancy vs. shear over the lowest layers.

The bulk Richardson number is the ratio of the two production terms of the TKE budget in bulk
form: buoyant destruction/production (numerator) over shear production (denominator).
Splitting it shows WHY a profile is stable or mixed. For layers from the reference level z_s
to Z_TOP (200 m and 500 m AGL):
   B = (g / theta_v,s) * (theta_v(Z_TOP) - theta_v,s) * (Z_TOP - z_s)    [m2 s-2]  buoyancy
   S = u(Z_TOP)^2 + v(Z_TOP)^2   (surface wind = 0)                       [m2 s-2]  shear
B > 0: stable stratification suppresses turbulence; B < 0: convective. Ri_b = B / S.
ARM is also computed with a 64 m reference (CESM2's lowest level) for like-for-like comparison.

Climate track: JJA 2001-2014, ARM sondes matched to CESM2 times (00/06/12/18 UTC) vs. CESM2.
Weather track: 22 event days (2023), ARM sondes vs. HRRR at the nearest forecast hour.
Writes data/derived/bulk_budget_climate.csv and bulk_budget_weather.csv.
"""
import glob
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
DATA, DER = ROOT / "data", ROOT / "data" / "derived"
sys.path.insert(0, str(ROOT / "code"))
import pblh as P

pd.set_option("display.width", 150)
TOPS = (200.0, 500.0)
ZREF = 64.0


def terms(z, thv, u, v, z_s, thv_s, ztop):
    z, thv, u, v = (np.asarray(a, float) for a in (z, thv, u, v))
    ok = np.isfinite(z) & np.isfinite(thv) & np.isfinite(u) & np.isfinite(v)
    z, thv, u, v = z[ok], thv[ok], u[ok], v[ok]
    if z.size < 3 or ztop <= z_s or ztop > z.max():
        return np.nan, np.nan
    o = np.argsort(z)
    z, thv, u, v = z[o], thv[o], u[o], v[o]
    tt, ut, vt = (np.interp(ztop, z, x) for x in (thv, u, v))
    return P.G / thv_s * (tt - thv_s) * (ztop - z_s), ut ** 2 + vt ** 2


def all_terms(prof, zref=None):
    z, thv = np.asarray(prof["z"], float), np.asarray(prof["thv"], float)
    z_s, thv_s = prof["z_s"], prof["thv_s"]
    if zref is not None:
        ok = np.isfinite(z) & np.isfinite(thv)
        o = np.argsort(z[ok])
        if not ok.any() or zref < z[ok][o][0]:
            return {}
        thv_s, z_s = np.interp(zref, z[ok][o], thv[ok][o]), zref
    out = {}
    for zt in TOPS:
        b, s = terms(z, thv, prof["u"], prof["v"], z_s, thv_s, zt)
        out[f"B{int(zt)}"], out[f"S{int(zt)}"] = b, s
    return out


# ------------------------------------------------------------------ ARM sondes
SDIR = DATA / "arm" / "sgpsondewnpnC1.b1"
days = set((DATA / "events/days_clear.txt").read_text().split()
           + (DATA / "events/days_shallow_cu.txt").read_text().split())
rows_c, rows_w = [], []
files = sorted(glob.glob(str(SDIR / "*.cdf")))
for i, f in enumerate(files):
    parts = Path(f).name.split(".")
    date, hhmmss = parts[2], parts[3]
    y, m = int(date[:4]), int(date[4:6])
    hutc = int(hhmmss[:2]) + int(hhmmss[2:4]) / 60
    clim = 2001 <= y <= 2014 and 6 <= m <= 8 and abs(hutc - round(hutc / 6) * 6) <= 1.5
    t_cdt = pd.Timestamp(f"{date}T{hhmmss}") - pd.Timedelta(hours=5)
    event = y == 2023 and t_cdt.strftime("%Y%m%d") in days and 6 <= t_cdt.hour <= 20
    if not (clim or event):
        continue
    try:
        s = P.read_sonde(f)
    except Exception:
        continue
    base = all_terms(s)
    if clim:
        slot = int(round(hutc / 6) * 6) % 24
        r64 = {f"{k}_ref64": v for k, v in all_terms(s, ZREF).items()}
        rows_c.append({"source": "ARM", "hour_cdt": (slot - 5) % 24, **base, **r64})
    if event:
        rows_w.append({"source": "ARM", "day": t_cdt.strftime("%Y%m%d"),
                       "hcdt": t_cdt.hour + t_cdt.minute / 60, **base})
    if (i + 1) % 1000 == 0:
        print(f"  sondes scanned: {i + 1}/{len(files)}")

# ------------------------------------------------------------------ CESM2
cds = P.read_cesm2(DATA / "cesm2_sgp")
tt = cds["time"].values
Z, TH, U, V = (cds[k].values for k in ("z", "thv", "u", "v"))
for i, x in enumerate(tt):
    if 2001 <= x.year <= 2014 and 6 <= x.month <= 8:
        prof = dict(z=Z[i], thv=TH[i], u=U[i], v=V[i], z_s=Z[i, 0], thv_s=TH[i, 0])
        rows_c.append({"source": "CESM2", "hour_cdt": (x.hour - 5) % 24, **all_terms(prof)})

# ------------------------------------------------------------------ HRRR (event days, hourly)
for d in sorted(days):
    for fxx in range(13):
        try:
            h = P.read_hrrr(DATA / "hrrr" / d, fxx)
        except Exception:
            continue
        rows_w.append({"source": "HRRR", "day": d, "hcdt": 7 + fxx, **all_terms(h)})

c = pd.DataFrame(rows_c)
w = pd.DataFrame(rows_w)
c.to_csv(DER / "bulk_budget_rows_climate.csv", index=False)
w.to_csv(DER / "bulk_budget_rows_weather.csv", index=False)

# ------------------------------------------------------------------ summaries (medians)
cols = [f"{p}{int(z)}" for z in TOPS for p in ("B", "S")]
summ = c.groupby(["hour_cdt", "source"])[cols].median().unstack("source")
a64 = c[c.source == "ARM"].groupby("hour_cdt")[[f"{k}_ref64" for k in cols]].median()
a64.columns = pd.MultiIndex.from_tuples([(k.replace("_ref64", ""), "ARM_ref64") for k in a64.columns])
summ = pd.concat([summ, a64], axis=1).sort_index(axis=1)
summ.to_csv(DER / "bulk_budget_climate.csv")
n = c.groupby(["hour_cdt", "source"]).size().unstack()
print("\nClimate track (JJA 2001-2014): median bulk buoyancy B and shear S terms (m2 s-2)")
print("n per time:", n.to_dict())
for zt in TOPS:
    k = int(zt)
    t = pd.DataFrame({"ARM B": summ[(f"B{k}", "ARM")], "ARM(64m ref) B": summ[(f"B{k}", "ARM_ref64")],
                      "CESM2 B": summ[(f"B{k}", "CESM2")], "ARM S": summ[(f"S{k}", "ARM")],
                      "CESM2 S": summ[(f"S{k}", "CESM2")]})
    t["ARM Ri"] = t["ARM B"] / t["ARM S"]
    t["CESM2 Ri"] = t["CESM2 B"] / t["CESM2 S"]
    print(f"\n  layer to {k} m AGL")
    print(t.round(2).to_string())

# pair each event-day sonde with HRRR at the nearest forecast hour (same day, within 1 h)
arm_w, hr_w = w[w.source == "ARM"], w[w.source == "HRRR"]
pairs = []
for _, a in arm_w.iterrows():
    hd = hr_w[hr_w.day == a.day]
    if hd.empty:
        continue
    j = (hd.hcdt - a.hcdt).abs().idxmin()
    if abs(hd.hcdt[j] - a.hcdt) <= 1.0:
        pairs.append({"day": a.day, "hcdt": a.hcdt,
                      **{f"ARM_{k}": a[k] for k in cols}, **{f"HRRR_{k}": hd.loc[j, k] for k in cols}})
pw = pd.DataFrame(pairs)
pw["period"] = pd.cut(pw.hcdt, [5.9, 9, 15, 20.1], labels=["morning (~06:30)", "midday (~12:30)", "evening (~18:30)"])
ws = pw.groupby("period")[[f"{s_}_{k}" for k in cols for s_ in ("ARM", "HRRR")]].median()
ws.insert(0, "n", pw.groupby("period").size())
ws.to_csv(DER / "bulk_budget_weather.csv")
print("\nWeather track (2023 event days, sonde-HRRR pairs): median B and S (m2 s-2)")
print(ws.round(2).to_string())
print("\nsaved:", DER / "bulk_budget_climate.csv", ",", DER / "bulk_budget_weather.csv")
