"""Hourly cloud occurrence from ARM SGP ceilometer files -> one small CSV.
low = cloud base < 3 km or full obscuration; any = any cloud base or obscuration.
Uses detection_status (0 clear, 1-3 cloud bases, 4 obscuration) to exclude missing data."""
import glob, os, numpy as np, pandas as pd, xarray as xr
src = f"/glade/derecho/scratch/{os.environ['USER']}/arm/sgpceilC1.b1"
rows = []
for f in sorted(glob.glob(src + "/sgpceilC1.b1.*")):
    try:
        ds = xr.open_dataset(f)
        t = pd.to_datetime(ds["time"].values)
        cbh = ds["first_cbh"].values.astype(float)
        st = ds["detection_status"].values.astype(float) if "detection_status" in ds else np.where(np.isfinite(cbh), 1, 0)
        ok = (st >= 0) & (st <= 5)
        cloud = ok & (st >= 1) & (st <= 4)
        low = ok & ((st == 4) | (cloud & (cbh > 0) & (cbh < 3000)))
        df = pd.DataFrame({"hour": t.floor("h"), "ok": ok, "any": cloud, "low": low})
        g = df[df.ok].groupby("hour")
        out = pd.DataFrame({"n": g.size(), "frac_any": g["any"].mean(), "frac_low": g["low"].mean()})
        rows.append(out)
        ds.close()
    except Exception as e:
        print("skip", os.path.basename(f), e)
res = pd.concat(rows).reset_index().rename(columns={"hour": "time_utc"})
out = os.path.expanduser("~/data/ceil_hourly_cloud.csv")
res.to_csv(out, index=False)
print(f"{len(res)} hourly rows -> {out}")
