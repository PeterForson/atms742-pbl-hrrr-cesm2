"""
compute_all.py -- bulk Richardson PBL height for every dataset; writes CSVs to data/derived/.
    python code/compute_all.py            # all three
    python code/compute_all.py arm hrrr   # a subset

Runs: Ri_c = 0.25 (main), Ri_c = 0.5 (sensitivity), and a common reference height
Z_REF = 64 m (CESM2 mean lowest-level height) for ARM and HRRR.
"""
import glob
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pblh as P

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "derived"
OUT.mkdir(exist_ok=True)
Z_REF = 64.0
CDT = pd.Timedelta(hours=-5)


def runs(prof, z_ref=True):
    """Main and sensitivity PBL heights for one profile dict."""
    args = (prof["z"], prof["thv"], prof["u"], prof["v"], prof["z_s"], prof["thv_s"])
    out = {"ri25": P.pblh_bulk_ri(*args, ric=0.25), "ri50": P.pblh_bulk_ri(*args, ric=0.5)}
    if z_ref:
        out["ri25_z64"] = P.pblh_bulk_ri(*args, ric=0.25, z_ref=Z_REF)
    return out


def do_arm():
    sdir, pdir = DATA / "arm" / "sgpsondewnpnC1.b1", DATA / "arm" / "sgppblhtsonde1mcfarlC1.c1"
    pfiles = {".".join(os.path.basename(f).split(".")[2:4]): f for f in glob.glob(str(pdir / "*.nc"))}
    rows, bad = [], 0
    files = sorted(glob.glob(str(sdir / "*.cdf")))
    for i, f in enumerate(files):
        stamp = ".".join(os.path.basename(f).split(".")[2:4])
        try:
            s = P.read_sonde(f)
            row = {"time_utc": s["time"], **runs(s)}
            if stamp in pfiles:
                row.update({k: v for k, v in P.read_pblht(pfiles[stamp]).items() if k != "time"})
            rows.append(row)
        except Exception:
            bad += 1
        if (i + 1) % 1000 == 0:
            print(f"  ARM: {i + 1}/{len(files)}")
    df = pd.DataFrame(rows)
    df["time_cdt"] = df["time_utc"] + CDT
    df.to_csv(OUT / "arm_sonde_pblh.csv", index=False)
    d = (df["ri25"] - df.get("arm_ri25")).dropna()
    print(f"ARM: {len(df)} soundings ({bad} unreadable) -> {OUT / 'arm_sonde_pblh.csv'}")
    print(f"     ours - ARM (Ri_c 0.25): median {d.median():.0f} m, "
          f"IQR {d.quantile(.25):.0f} to {d.quantile(.75):.0f} m, n = {d.size}")


def do_hrrr():
    ev = DATA / "events"
    kinds = {}
    for name, kind in (("days_clear.txt", "clear"), ("days_shallow_cu.txt", "shallow_cu")):
        for d in open(ev / name).read().split():
            kinds[d] = kind
    rows, bad = [], 0
    for day, kind in sorted(kinds.items()):
        for fxx in range(13):
            try:
                h = P.read_hrrr(DATA / "hrrr" / day, fxx)
                rows.append({"day": day, "type": kind, "fxx": fxx, "time_utc": h["time"],
                             "hpbl_native": h["hpbl"], **runs(h)})
            except Exception:
                bad += 1
    df = pd.DataFrame(rows)
    df["time_cdt"] = df["time_utc"] + CDT
    df.to_csv(OUT / "hrrr_pblh.csv", index=False)
    print(f"HRRR: {len(df)} forecast hours over {df['day'].nunique()} days ({bad} missing) "
          f"-> {OUT / 'hrrr_pblh.csv'}")


def do_cesm2():
    ds = P.read_cesm2(DATA / "cesm2_sgp")
    t = ds["time"].values
    sel = np.array([(2001 <= x.year <= 2014) and (6 <= x.month <= 8) for x in t])
    ds = ds.isel(time=np.nonzero(sel)[0])
    ri25, ri50 = P.cesm2_pblh(ds, ric=0.25), P.cesm2_pblh(ds, ric=0.5)
    t = ds["time"].values
    df = pd.DataFrame({"time_utc": [x.strftime("%Y-%m-%d %H:%M") for x in t],
                       "year": [x.year for x in t], "month": [x.month for x in t],
                       "hour_utc": [x.hour for x in t], "hour_cdt": [(x.hour - 5) % 24 for x in t],
                       "z1": ds["z"].values[:, 0], "ri25": ri25.values, "ri50": ri50.values})
    df.to_csv(OUT / "cesm2_pblh.csv", index=False)
    print(f"CESM2: {len(df)} JJA 2001-2014 time steps -> {OUT / 'cesm2_pblh.csv'}")
    print(df.groupby("hour_cdt")[["ri25", "ri50"]].median().round(0).to_string())


if __name__ == "__main__":
    todo = sys.argv[1:] or ["arm", "hrrr", "cesm2"]
    for name in todo:
        {"arm": do_arm, "hrrr": do_hrrr, "cesm2": do_cesm2}[name]()
