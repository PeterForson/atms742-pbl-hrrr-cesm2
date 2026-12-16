"""
extra_stats.py -- two supporting analyses (Ri_c = 0.25, heights in m AGL).

1. HRRR error statistics: HRRR minus ARM at the times of same-day soundings on the
   22 event days. HRRR (hourly, 07-19 CDT) is interpolated linearly in time to each
   launch; launches up to 1 h outside that window use the nearest hour.
2. Representativeness of 2023: (A) all JJA 2023 soundings vs. JJA 2001-2014, with
   2023 placed among the 14 single-year medians; (B) event days vs. all 2023 days.

    python code/extra_stats.py        (from a notebook: !{sys.executable} ".../code/extra_stats.py")
Tables are printed and saved to data/derived/.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA, DER = ROOT / "data", ROOT / "data" / "derived"
pd.set_option("display.width", 120)

arm = pd.read_csv(DER / "arm_sonde_pblh.csv", parse_dates=["time_utc", "time_cdt"])
hrrr = pd.read_csv(DER / "hrrr_pblh.csv", parse_dates=["time_utc", "time_cdt"])
days = set((DATA / "events/days_clear.txt").read_text().split()
           + (DATA / "events/days_shallow_cu.txt").read_text().split())
arm["day_cdt"] = arm.time_cdt.dt.strftime("%Y%m%d")
arm["h_cdt"] = arm.time_cdt.dt.hour + arm.time_cdt.dt.minute / 60
hrrr["h_cdt"] = hrrr.time_cdt.dt.hour + hrrr.time_cdt.dt.minute / 60


def period(h):
    return "morning (~06:30)" if h < 9 else "midday (~12:30)" if h < 15 else "evening (~18:30)"


# ------------------------------------------------------------ 1. HRRR vs ARM
rows = []
ev = arm[arm.day_cdt.isin(days) & arm.h_cdt.between(6, 20)]
for _, s in ev.iterrows():
    hd = hrrr[hrrr.day == int(s.day_cdt)] if hrrr.day.dtype != object else hrrr[hrrr.day == s.day_cdt]
    hd = hd.sort_values("h_cdt")
    if hd.empty or not np.isfinite(s.ri25):
        continue
    t = s.h_cdt
    if hd.h_cdt.min() <= t <= hd.h_cdt.max():
        h_ri = np.interp(t, hd.h_cdt, hd.ri25)
        h_nat = np.interp(t, hd.h_cdt, hd.hpbl_native)
    else:
        j = (hd.h_cdt - t).abs().idxmin()
        if abs(hd.h_cdt[j] - t) > 1.0:
            continue
        h_ri, h_nat = hd.ri25[j], hd.hpbl_native[j]
    rows.append({"day": s.day_cdt, "period": period(t), "arm": s.ri25,
                 "hrrr_ri": h_ri, "hrrr_hpbl": h_nat})
m = pd.DataFrame(rows)
m["err_ri"] = m.hrrr_ri - m.arm
m["err_hpbl"] = m.hrrr_hpbl - m.arm
m.to_csv(DER / "hrrr_vs_arm_matched.csv", index=False)


def summarize(g):
    return pd.Series({
        "n": len(g),
        "ARM median": g.arm.median(),
        "HRRR median": g.hrrr_ri.median(),
        "median bias": g.err_ri.median(),
        "MAE": g.err_ri.abs().mean(),
        "bias IQR": f"{g.err_ri.quantile(.25):.0f} to {g.err_ri.quantile(.75):.0f}",
        "median rel. bias %": (g.err_ri / g.arm).median() * 100,
        "HPBL median bias": g.err_hpbl.median(),
    })


order = ["morning (~06:30)", "midday (~12:30)", "evening (~18:30)"]
t1 = m.groupby("period").apply(summarize).reindex(order)
t1.loc["all"] = summarize(m)
num = ["ARM median", "HRRR median", "median bias", "MAE", "median rel. bias %", "HPBL median bias"]
t1[num] = t1[num].astype(float).round(0)
t1["n"] = t1["n"].astype(int)
print("\n1. HRRR minus ARM on event days (bulk Ri 0.25, m)\n")
print(t1.to_string())
t1.to_csv(DER / "table_hrrr_vs_arm.csv")

# ------------------------------------------------------------ 2. representativeness
jja = arm[arm.time_utc.dt.month.between(6, 8)].copy()
hh = jja.time_utc.dt.hour + jja.time_utc.dt.minute / 60
jja = jja[np.abs(hh - np.round(hh / 6) * 6) <= 1.5].copy()
jja["slot_cdt"] = ((np.round(hh.loc[jja.index] / 6) * 6 % 24).astype(int) - 5) % 24
jja["year"] = jja.time_utc.dt.year
clim = jja[jja.year.between(2001, 2014)]
y23 = jja[jja.year == 2023]

rows = []
for slot in [1, 7, 13, 19]:
    c, y, e = clim[clim.slot_cdt == slot], y23[y23.slot_cdt == slot], y23[(y23.slot_cdt == slot) & y23.day_cdt.isin(days)]
    yearly = c.groupby("year").ri25.median()
    rows.append({
        "time (CDT)": f"{slot:02d}",
        "2001-14 median": c.ri25.median(),
        "yearly medians range": f"{yearly.min():.0f} to {yearly.max():.0f}",
        "2023 all days": y.ri25.median(),
        "2023 rank among years": f"{int((yearly < y.ri25.median()).sum()) + 1} of {len(yearly) + 1}",
        "2023 event days": e.ri25.median(),
        "n (clim / 2023 / event)": f"{len(c)} / {len(y)} / {len(e)}",
    })
t2 = pd.DataFrame(rows).set_index("time (CDT)")
for col in ["2001-14 median", "2023 all days", "2023 event days"]:
    t2[col] = t2[col].round(0)
print("\n2. Is 2023 representative? Median PBL height (bulk Ri 0.25, m)\n")
print(t2.to_string())
t2.to_csv(DER / "table_2023_representativeness.csv")
print(f"\nsaved: {DER / 'table_hrrr_vs_arm.csv'}, {DER / 'table_2023_representativeness.csv'}")
