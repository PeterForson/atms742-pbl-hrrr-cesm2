"""
cloud_fraction.py -- shallow-convection comparison via cloud fraction (local time CDT = UTC-5).

Weather track (22 event days, JJA 2023): ARM ceilometer hourly cloud occurrence vs. HRRR
grid-box cloud cover (LCDC low, TCDC total), 07-19 CDT. ARM's fraction over [H, H+1) is
compared with the mean of HRRR's instantaneous values at H and H+1.
Climate track (JJA 2001-2014): ARM ceilometer cloud occurrence vs. CESM2 3-hourly total
cloud (clt) by local hour.
Cloud fractions in %, ARM "low" = cloud base < 3 km or obscuration; "any" = any detected cloud.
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
pd.set_option("display.width", 130)

# ---------------------------------------------------------------- ARM ceilometer (hourly)
cand = [DER / "ceil_hourly_cloud.csv", Path.home() / "data" / "ceil_hourly_cloud.csv"]
cf = next((c for c in cand if c.exists()), None)
if cf is None:
    raise SystemExit("ceil_hourly_cloud.csv not found -- run ceil_hourly.py first")
arm = pd.read_csv(cf, parse_dates=["time_utc"])
arm = arm[arm.n >= 60].copy()                       # hours with enough ceilometer samples
arm["time_cdt"] = arm.time_utc - pd.Timedelta(hours=5)
arm["date"] = arm.time_cdt.dt.strftime("%Y%m%d")
arm["hcdt"] = arm.time_cdt.dt.hour
arm[["frac_any", "frac_low"]] *= 100

# ---------------------------------------------------------------- weather track: HRRR vs ARM
days = {}
for name, kind in (("days_clear.txt", "clear"), ("days_shallow_cu.txt", "shallow_cu")):
    for d in (DATA / "events" / name).read_text().split():
        days[d] = kind

rows = []
for d, kind in days.items():
    for fxx in range(13):
        f = DATA / "hrrr" / d / f"cld_f{fxx:02d}_SGP.txt"
        if not f.exists():
            continue
        vals = {}
        for line in open(f):
            p = line.strip().split(":")
            if "val=" in line:
                vals[(p[3], p[4])] = float(line.rsplit("val=", 1)[1])
        rows.append({"date": d, "type": kind, "hcdt": 7 + fxx,
                     "hrrr_low": vals.get(("LCDC", "low cloud layer"), np.nan),
                     "hrrr_tot": vals.get(("TCDC", "entire atmosphere"), np.nan),
                     "hrrr_bl": vals.get(("TCDC", "boundary layer cloud layer"), np.nan)})
h = pd.DataFrame(rows)
print(f"HRRR cloud files read: {len(h)} hours over {h.date.nunique()} days")

pair = []
for (d, kind), g in h.groupby(["date", "type"]):
    g = g.set_index("hcdt").sort_index()
    for H in range(7, 19):                                   # windows [H, H+1) CDT
        if H in g.index and H + 1 in g.index:
            a = arm[(arm.date == d) & (arm.hcdt == H)]
            if len(a):
                pair.append({"date": d, "type": kind, "hcdt": H,
                             "arm_low": a.frac_low.iloc[0], "arm_any": a.frac_any.iloc[0],
                             "hrrr_low": g.loc[[H, H + 1], "hrrr_low"].mean(),
                             "hrrr_tot": g.loc[[H, H + 1], "hrrr_tot"].mean()})
w = pd.DataFrame(pair)
w.to_csv(DER / "cloud_weather_hourly.csv", index=False)

print("\n1. Event days: mean cloud fraction (%) by local hour, ARM ceilometer vs. HRRR")
for kind in ("clear", "shallow_cu"):
    s = w[w.type == kind].groupby("hcdt")[["arm_low", "hrrr_low", "arm_any", "hrrr_tot"]].mean().round(0)
    print(f"\n  {kind} days (n = {w[w.type == kind].date.nunique()})")
    print(s.T.to_string())
tot = w.groupby("type")[["arm_low", "hrrr_low", "arm_any", "hrrr_tot"]].mean().round(1)
print("\n  daytime mean (07-19 CDT):\n", tot.to_string())

# ---------------------------------------------------------------- climate track: CESM2 vs ARM
try:
    dec = dict(decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
except AttributeError:
    dec = dict(use_cftime=True)
cfile = sorted(glob.glob(str(DATA / "cesm2_sgp" / "clt_3hr_CESM2_*SGP*.nc")))[0]
ds = xr.open_dataset(cfile, **dec)
tt = ds["time"].values
clt = ds["clt"].squeeze().values
hours = np.array([x.hour + x.minute / 60 for x in tt])
sel = np.array([(2001 <= x.year <= 2014) and (6 <= x.month <= 8) for x in tt])
c = pd.DataFrame({"hcdt": ((hours[sel] - 5) % 24), "clt": clt[sel]})
cm = c.groupby("hcdt").clt.mean().round(0)
print(f"\n2. JJA 2001-2014: CESM2 total cloud (clt, {ds['clt'].attrs.get('cell_methods', 'n/a')}), "
      f"n = {sel.sum()} 3-hourly values")
a = arm[arm.time_utc.dt.year.between(2001, 2014) & arm.time_utc.dt.month.between(6, 8)]
am = a.groupby("hcdt")[["frac_any", "frac_low"]].mean()
rows = []
for hc in cm.index:                      # ARM averaged over the 3-h window centred on each CESM2 time
    win = [int(np.floor(hc - 1.5 + k)) % 24 for k in range(3)]
    rows.append({"hcdt": hc, "CESM2 clt": cm[hc],
                 "ARM any": am.loc[am.index.isin(win), "frac_any"].mean(),
                 "ARM low": am.loc[am.index.isin(win), "frac_low"].mean()})
t2 = pd.DataFrame(rows).set_index("hcdt").round(0)
print(t2.to_string())
print(f"   ARM hours used: {len(a)} over {a.date.nunique()} days")
t2.to_csv(DER / "cloud_climate_diurnal.csv")
# ---------------------------------------------------------------- CESM2 daily low cloud (if archived)
lf = sorted(glob.glob(str(DATA / "cesm2_sgp" / "CLDLOW_day_CESM2_*SGP*.nc")))
if lf:
    dl = xr.open_dataset(lf[0], **dec)
    bnd = next((b for b in ("time_bnds", "time_bounds") if b in dl), None)
    t0 = dl[bnd].values[:, 0] if bnd else dl["time"].values
    v = dl["CLDLOW"].squeeze().values * (100.0 if float(np.nanmax(dl["CLDLOW"].values)) <= 1.0 else 1.0)
    sel = np.array([(2001 <= x.year <= 2014) and (6 <= x.month <= 8) for x in t0])
    arm_daily = a.groupby("date").frac_low.mean()                 # ARM daily-mean low cloud (%)
    print(f"\n3. JJA 2001-2014 daily-mean LOW cloud: CESM2 CLDLOW {np.nanmean(v[sel]):.0f}% "
          f"(n = {sel.sum()} days) vs. ARM ceilometer {arm_daily.mean():.0f}% (n = {arm_daily.size} days)")
    pd.DataFrame({"cesm2_cldlow_mean": [np.nanmean(v[sel])], "arm_low_mean": [arm_daily.mean()],
                  "n_cesm2": [sel.sum()], "n_arm": [arm_daily.size]}).to_csv(DER / "cloud_low_daily_mean.csv", index=False)
else:
    print("\n3. CESM2 daily CLDLOW not found (data/cesm2_sgp/CLDLOW_day_CESM2_*SGP*.nc) -- skipped")

# ---------------------------------------------------------------- CESM2 monthly low cloud (JJA mean)
mf = sorted(glob.glob(str(DATA / "cesm2_sgp" / "CLDLOW_mon_CESM2_*SGP*.nc")))
if mf:
    dm = xr.open_dataset(mf[0], **dec)
    bnd = next((b for b in ("time_bnds", "time_bounds") if b in dm), None)
    t0 = dm[bnd].values[:, 0] if bnd else dm["time"].values       # start of each averaging month
    v = dm["CLDLOW"].squeeze().values.astype(float)
    v = v * 100 if np.nanmax(v) <= 1.0 else v
    yrs = np.array([x.year for x in t0]); mon = np.array([x.month for x in t0])
    sel = (yrs >= 2001) & (yrs <= 2014) & (mon >= 6) & (mon <= 8)
    ces_y = pd.Series(v[sel]).groupby(yrs[sel]).mean()
    arm_y = a.groupby(a.time_utc.dt.year).frac_low.mean()
    print(f"\n4. JJA 2001-2014 mean LOW cloud (base/cloud below ~3 km):")
    print(f"   CESM2 CLDLOW (monthly, p > 700 hPa): {np.nanmean(v[sel]):.0f}%  (n = {sel.sum()} months; "
          f"yearly range {ces_y.min():.0f}-{ces_y.max():.0f}%)")
    print(f"   ARM ceilometer low cloud (all hours): {a.frac_low.mean():.0f}%  (n = {len(a)} hours; "
          f"yearly range {arm_y.min():.0f}-{arm_y.max():.0f}%)")
    pd.DataFrame({"cesm2": ces_y, "arm": arm_y}).to_csv(DER / "cloud_low_jja_yearly.csv")
else:
    print("\n4. CESM2 monthly CLDLOW not found -- skipped")

print("\nsaved:", DER / "cloud_weather_hourly.csv", ",", DER / "cloud_climate_diurnal.csv")
