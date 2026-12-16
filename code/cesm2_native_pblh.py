"""
cesm2_native_pblh.py -- CESM2's own daily-mean PBL height (CAM PBLH) vs. the common
bulk Richardson diagnostic (Ri_c 0.25, mean of the four 6-hourly values each day),
JJA 2001-2014. Writes data/derived/cesm2_native_vs_ri.csv.
"""
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
DATA, DER = ROOT / "data", ROOT / "data" / "derived"

try:
    dec = dict(decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
except AttributeError:
    dec = dict(use_cftime=True)

nat = xr.open_dataset(DATA / "cesm2_sgp/PBLH_day_CESM2_011_SGP.nc", **dec)
bnd = next((b for b in ("time_bnds", "time_bounds") if b in nat), None)
t0 = nat[bnd].values[:, 0] if bnd else nat["time"].values      # start of each averaging day
native = pd.DataFrame({"date": [f"{x.year:04d}-{x.month:02d}-{x.day:02d}" for x in t0],
                       "pblh_native": nat["PBLH"].squeeze().values})

ours = pd.read_csv(DER / "cesm2_pblh.csv")
ours["date"] = ours.time_utc.str[:10]
daily = ours.groupby("date").agg(ri25=("ri25", "mean"), n=("ri25", "size")).reset_index()
daily = daily[daily.n == 4]                                     # complete days only

m = native.merge(daily, on="date")
m = m[m.date.str[5:7].isin(["06", "07", "08"]) & m.date.str[:4].astype(int).between(2001, 2014)]
m["diff"] = m.pblh_native - m.ri25
m.to_csv(DER / "cesm2_native_vs_ri.csv", index=False)

print(f"time bounds used: {bnd}; JJA 2001-2014 days matched: {len(m)}")
print(f"median daily-mean PBLH  native (CAM): {m.pblh_native.median():.0f} m   bulk Ri 0.25: {m.ri25.median():.0f} m")
print(f"median difference native - Ri: {m['diff'].median():.0f} m  "
      f"(IQR {m['diff'].quantile(.25):.0f} to {m['diff'].quantile(.75):.0f})")
print(f"correlation: {np.corrcoef(m.pblh_native, m.ri25)[0, 1]:.2f}")
print("saved:", DER / "cesm2_native_vs_ri.csv")
