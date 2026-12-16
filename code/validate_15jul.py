"""
validate_15jul.py -- check pblh_bulk_ri() against ARM PBLHT-SONDE (bulk Ri 0.25, 0.5)
for the two 15 July 2023 SGP soundings. Run from the project folder:
    python code/validate_15jul.py
"""
import glob
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pblh as P

ROOT = Path(__file__).resolve().parents[1]
ARM = ROOT / "data" / "arm"

sondes = sorted(glob.glob(str(ARM / "sgpsondewnpnC1.b1" / "*20230715*")))
print(f"{'launch (UTC)':<20}{'ours 0.25':>10}{'ARM 0.25':>10}{'diff':>8}"
      f"{'ours 0.5':>10}{'ARM 0.5':>10}{'diff':>8}   (m AGL)")
for f in sondes:
    stamp = ".".join(os.path.basename(f).split(".")[2:4])          # YYYYMMDD.HHMMSS
    pf = glob.glob(str(ARM / "sgppblhtsonde1mcfarlC1.c1" / f"*{stamp}*"))
    s = P.read_sonde(f)
    ours = [P.pblh_bulk_ri(s["z"], s["thv"], s["u"], s["v"], s["z_s"], s["thv_s"], ric=r)
            for r in (0.25, 0.5)]
    arm = P.read_pblht(pf[0]) if pf else {"arm_ri25": float("nan"), "arm_ri50": float("nan")}
    print(f"{str(s['time']):<20}{ours[0]:>10.0f}{arm['arm_ri25']:>10.0f}{ours[0]-arm['arm_ri25']:>8.0f}"
          f"{ours[1]:>10.0f}{arm['arm_ri50']:>10.0f}{ours[1]-arm['arm_ri50']:>8.0f}")
print("Targets from earlier: ARM 0.25 = ~65 m (11:34 UTC) and ~1,161 m (23:26 UTC).")
