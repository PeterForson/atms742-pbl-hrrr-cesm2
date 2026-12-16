"""
pbl_timing.py -- timing of daytime PBL growth (CDT = UTC-5, heights m AGL, bulk Ri 0.25).

A. Weather track (22 event days, 2023): HRRR hourly bulk-Ri PBL height vs. observed hourly
   turbulence depth from the Doppler lidar (tke_turbulence_hourly.csv). Per day: hour of peak,
   hour when 50% of the daily peak is first reached (t50), and morning growth rate 09->12 CDT.
B. Climate track (JJA 2001-2014): 6-h growth increments 07->13 and 13->19 CDT. ARM: same-day
   sonde pairs launched near 11 and 17 UTC (and 17 and 23 UTC). CESM2: same-day 12->18 and
   18->00(+1) UTC snapshots. Substitute for hourly timing, which CESM2 output cannot resolve.
C. Liu & Liang (2010) benchmark: hour of the peak of the median diurnal cycle (land peak ~15 LT).
Writes data/derived/timing_weather_daily.csv and timing_summary.csv.
"""
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
DER = ROOT / "data" / "derived"
pd.set_option("display.width", 140)


def day_metrics(h, z):
    """Peak hour, t50 (first hour reaching 50% of peak, interpolated), growth 09->12 (m/h)."""
    ok = np.isfinite(z)
    h, z = np.asarray(h, float)[ok], np.asarray(z, float)[ok]
    if h.size < 6:
        return np.nan, np.nan, np.nan
    o = np.argsort(h)
    h, z = h[o], z[o]
    zmax = z.max()
    peak_h = h[np.argmax(z)]
    t50 = np.nan
    for k in range(1, h.size):
        if z[k] >= 0.5 * zmax > z[k - 1]:
            t50 = h[k - 1] + (0.5 * zmax - z[k - 1]) / (z[k] - z[k - 1]) * (h[k] - h[k - 1])
            break
    g = np.nan
    if 9 in h and 12 in h:
        g = (z[h == 12][0] - z[h == 9][0]) / 3.0
    return peak_h, t50, g


# ------------------------------------------------------------------ A. weather track
hr = pd.read_csv(DER / "hrrr_pblh.csv", parse_dates=["time_cdt"])
hr["day"] = hr["day"].astype(str)
hr["hcdt"] = hr.time_cdt.dt.hour
tk = pd.read_csv(DER / "tke_turbulence_hourly.csv")
tk["day"] = tk["day"].astype(str)

rows = []
for d in sorted(hr.day.unique()):
    a = hr[hr.day == d]
    b = tk[tk.day == d]
    ph, th, gh = day_metrics(a.hcdt, a.ri25)
    pl, tl, gl = day_metrics(b.hcdt, b.lidar_depth) if len(b) else (np.nan,) * 3
    rows.append({"day": d, "type": a.type.iloc[0], "hrrr_peak_h": ph, "lidar_peak_h": pl,
                 "hrrr_t50": th, "lidar_t50": tl, "hrrr_growth_9_12": gh, "lidar_growth_9_12": gl,
                 "lidar_valid_hours": int(b.lidar_depth.notna().sum()) if len(b) else 0})
w = pd.DataFrame(rows)
w.to_csv(DER / "timing_weather_daily.csv", index=False)
paired = w.dropna(subset=["hrrr_t50", "lidar_t50"])
print("A. Weather track: timing of PBL growth on event days (CDT)")
print(f"   days with lidar timing: {len(paired)} of {len(w)} (need >= 6 valid lidar hours)")
for lab, c1, c2, unit in [("hour of peak", "hrrr_peak_h", "lidar_peak_h", "h"),
                          ("time to 50% of peak (t50)", "hrrr_t50", "lidar_t50", "h"),
                          ("growth rate 09->12", "hrrr_growth_9_12", "lidar_growth_9_12", "m/h")]:
    dd = (w[c1] - w[c2]).dropna()
    print(f"   {lab:28s} HRRR median {w[c1].median():7.1f}  lidar median {w[c2].median():7.1f}  "
          f"HRRR-lidar median {dd.median() if len(dd) else np.nan:6.1f} {unit} (n={dd.size})")

# ------------------------------------------------------------------ B. climate track
arm = pd.read_csv(DER / "arm_sonde_pblh.csv", parse_dates=["time_utc"])
arm = arm[arm.time_utc.dt.year.between(2001, 2014) & arm.time_utc.dt.month.between(6, 8)].copy()
hh = arm.time_utc.dt.hour + arm.time_utc.dt.minute / 60
arm["slot"] = (np.round(hh / 6) * 6 % 24).astype(int)
arm = arm[np.abs(hh - np.round(hh / 6) * 6) <= 1.5]
arm["date_cdt"] = (arm.time_utc - pd.Timedelta(hours=5)).dt.date
piv = arm.pivot_table(index="date_cdt", columns="slot", values="ri25", aggfunc="median")

ce = pd.read_csv(DER / "cesm2_pblh.csv")
ce["t"] = pd.to_datetime(ce.time_utc.str.slice(0, 16), errors="coerce")
ce["date_cdt"] = (ce.t - pd.Timedelta(hours=5)).dt.date
pc = ce.pivot_table(index="date_cdt", columns="hour_utc", values="ri25", aggfunc="median")

out = []
for lab, s0, s1 in [("07->13 CDT", 12, 18), ("13->19 CDT", 18, 0)]:
    ga = ((piv.get(s1) - piv.get(s0)) / 6).dropna() if s0 in piv and s1 in piv else pd.Series(dtype=float)
    gc = ((pc.get(s1) - pc.get(s0)) / 6).dropna() if s0 in pc and s1 in pc else pd.Series(dtype=float)
    out.append({"window": lab, "ARM n": ga.size, "ARM median (m/h)": ga.median(),
                "ARM IQR": f"{ga.quantile(.25):.0f} to {ga.quantile(.75):.0f}" if ga.size else "",
                "CESM2 n": gc.size, "CESM2 median (m/h)": gc.median(),
                "CESM2 IQR": f"{gc.quantile(.25):.0f} to {gc.quantile(.75):.0f}" if gc.size else ""})
cl = pd.DataFrame(out).set_index("window")
print("\nB. Climate track: same-day 6-h PBL growth (m per hour), JJA 2001-2014")
print(cl.round(0).to_string())

# ------------------------------------------------------------------ C. Liu & Liang benchmark
hmed = hr.groupby("hcdt").ri25.median()
lmed = tk.groupby("hcdt").lidar_depth.median()
amed = arm.assign(hcdt=(arm.slot - 5) % 24).groupby("hcdt").ri25.median()
cmed = ce.groupby("hour_cdt").ri25.median()
print("\nC. Hour of maximum median PBL height (Liu & Liang 2010 land climatology: ~15 LT)")
print(f"   HRRR (hourly, event days): {hmed.idxmax()} CDT ({hmed.max():.0f} m)")
print(f"   Lidar turbulence depth (hourly, event days): "
      f"{lmed.idxmax() if lmed.notna().any() else 'n/a'} CDT")
print(f"   ARM sondes (01/07/13/19 CDT only): {amed.idxmax()} CDT; CESM2 (same 4 times): {cmed.idxmax()} CDT")

summ = pd.concat({"climate_growth": cl}, axis=0)
summ.to_csv(DER / "timing_summary.csv")
print("\nsaved:", DER / "timing_weather_daily.csv", ",", DER / "timing_summary.csv")
