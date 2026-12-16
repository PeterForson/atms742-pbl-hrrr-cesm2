"""
pblh.py -- Bulk Richardson PBL height for ARM sondes, HRRR and CESM2 at ARM SGP.

Method (Vogelezang & Holtslag 1996; Seidel et al. 2012):
    Ri_b(z) = (g/thv_s) * (thv(z) - thv_s) * (z - z_s) / max(u(z)^2 + v(z)^2, wmin^2)
    surface wind = 0, no u* term. PBL height = first height (scanning upward) where
    Ri_b >= Ri_c, linearly interpolated between the bracketing levels. If the first
    level above the reference already exceeds Ri_c, interpolate from Ri_b = 0 at z_s.

Units: z in m AGL, T in K, q in kg/kg, p in hPa, winds in m/s.
"""
import glob
import os
import numpy as np
import pandas as pd
import xarray as xr

G = 9.80665          # m s-2
RD = 287.04          # J kg-1 K-1
KAPPA = 0.2857       # Rd/cp
SGP_ALT = 318.0      # m MSL, ARM SGP C1 sonde site altitude (from sonde `alt`)


# ---------------------------------------------------------------- thermodynamics
def es_bolton(t_c):
    """Saturation vapour pressure over water (hPa), Bolton (1980); t_c in degC."""
    return 6.112 * np.exp(17.67 * t_c / (t_c + 243.5))


def q_from_dewpoint(td_c, p_hpa):
    """Specific humidity (kg/kg) from dew point (degC) and pressure (hPa)."""
    e = es_bolton(td_c)
    return 0.622 * e / (p_hpa - 0.378 * e)


def theta_v(t_k, q, p_hpa):
    """Virtual potential temperature (K)."""
    theta = t_k * (1000.0 / p_hpa) ** KAPPA
    return theta * (1.0 + 0.61 * q)


# ---------------------------------------------------------------- core diagnostic
def pblh_bulk_ri(z, thv, u, v, z_s, thv_s, ric=0.25, wmin=0.1, z_ref=None):
    """
    PBL height (m AGL) from one profile. Returns np.nan if Ri_c is never reached.

    z, thv, u, v : 1-D arrays (any order; sorted here)
    z_s, thv_s   : reference height (m AGL) and theta_v (K)
    z_ref        : if given, use a common reference height instead: thv_s is
                   interpolated from the profile to z_ref and only levels above
                   z_ref are scanned (sensitivity run).
    """
    z, thv, u, v = (np.asarray(a, float) for a in (z, thv, u, v))
    ok = np.isfinite(z) & np.isfinite(thv) & np.isfinite(u) & np.isfinite(v)
    z, thv, u, v = z[ok], thv[ok], u[ok], v[ok]
    if z.size < 2:
        return np.nan
    o = np.argsort(z)
    z, thv, u, v = z[o], thv[o], u[o], v[o]

    if z_ref is not None:
        if z_ref < z[0] or z_ref > z[-1]:
            return np.nan
        thv_s, z_s = np.interp(z_ref, z, thv), z_ref

    above = z > z_s
    z, thv, u, v = z[above], thv[above], u[above], v[above]
    if z.size == 0:
        return np.nan

    shear2 = np.maximum(u**2 + v**2, wmin**2)
    ri = (G / thv_s) * (thv - thv_s) * (z - z_s) / shear2

    hit = np.nonzero(ri >= ric)[0]
    if hit.size == 0:
        return np.nan
    k = hit[0]
    if k == 0:
        z0, r0 = z_s, 0.0
    else:
        z0, r0 = z[k - 1], ri[k - 1]
    z1, r1 = z[k], ri[k]
    if r1 == r0:
        return z1
    return z0 + (ric - r0) * (z1 - z0) / (r1 - r0)


# ---------------------------------------------------------------- ARM sondes
def _time_from_name(path):
    """Launch time (UTC) from an ARM file name: ...YYYYMMDD.HHMMSS.ext"""
    d, t = os.path.basename(path).split(".")[2:4]
    return pd.Timestamp(f"{d}T{t}")


def _qc_ok(ds, var):
    q = f"qc_{var}"
    return (ds[q].values == 0) if q in ds else np.ones(ds.sizes["time"], bool)


def read_sonde(path, site_alt=SGP_ALT, zmax=5000.0):
    """
    Read one ARM sgpsondewnpnC1.b1 file -> dict with z (m AGL), thv, u, v,
    z_s, thv_s (first valid point, ~surface) and launch time (UTC).
    Screens missing values (-9999), non-zero QC flags, descending/negative
    ascent and heights above zmax.
    """
    ds = xr.open_dataset(path, decode_times=False)
    get = lambda n: np.where(ds[n].values > -9000, ds[n].values, np.nan).astype(float)
    p, t, td = get("pres"), get("tdry"), get("dp")
    u, v, alt, asc = get("u_wind"), get("v_wind"), get("alt"), get("asc")

    good = np.ones(p.size, bool)
    for var in ("pres", "tdry", "dp", "u_wind", "v_wind", "alt"):
        good &= _qc_ok(ds, var)
    good &= np.isfinite(p) & np.isfinite(t) & np.isfinite(td) & np.isfinite(alt)
    good[1:] &= ~(asc[1:] <= 0)          # keep launch point; drop descending samples

    z = alt - site_alt
    good &= z <= zmax
    # keep a monotonically increasing height series
    keep = np.zeros_like(good)
    zmax_so_far = -np.inf
    for i in np.nonzero(good)[0]:
        if z[i] > zmax_so_far:
            keep[i] = True
            zmax_so_far = z[i]

    z, p, t, td, u, v = z[keep], p[keep], t[keep], td[keep], u[keep], v[keep]
    q = q_from_dewpoint(td, p)
    thv = theta_v(t + 273.15, q, p)

    ds.close()
    return dict(z=z, thv=thv, u=u, v=v, z_s=z[0], thv_s=thv[0], time=_time_from_name(path))


def read_pblht(path, site_alt=SGP_ALT):
    """ARM PBLHT-SONDE heights converted from MSL to AGL (m); NaN if missing/flagged."""
    ds = xr.open_dataset(path, decode_times=False)
    out = {"time": _time_from_name(path)}
    for var, key in [("pbl_height_bulk_richardson_pt25", "arm_ri25"),
                     ("pbl_height_bulk_richardson_pt5", "arm_ri50"),
                     ("pbl_height_heffter", "arm_heffter"),
                     ("pbl_height_liu_liang", "arm_liuliang"),
                     ("pbl_regime_type_liu_liang", "arm_regime")]:
        val = float(np.ravel(ds[var].values)[0]) if var in ds else np.nan
        if val < -9000 or not _qc_ok_scalar(ds, var):
            val = np.nan
        out[key] = val if key == "arm_regime" or np.isnan(val) else val - site_alt
    ds.close()
    return out


def _qc_ok_scalar(ds, var):
    q = f"qc_{var}"
    return True if q not in ds else int(np.ravel(ds[q].values)[0]) == 0


# ---------------------------------------------------------------- HRRR text files
def _parse_wgrib2_txt(path):
    """Parse wgrib2 '-s -lon' output lines -> list of (var, level, value)."""
    rows = []
    with open(path) as f:
        for line in f:
            parts = line.strip().split(":")
            if len(parts) < 6 or "val=" not in line:
                continue
            rows.append((parts[3], parts[4], float(line.rsplit("val=", 1)[1])))
    return rows


def read_hrrr(day_dir, fxx, run=12):
    """
    Read HRRR point files for one forecast hour -> dict with native-level profile
    (z m AGL, thv, u, v), 2 m reference (z_s=2, thv_s), native HPBL and valid time.
    """
    sfc = {(v, l): x for v, l, x in _parse_wgrib2_txt(os.path.join(day_dir, f"sfc_f{fxx:02d}_SGP.txt"))}
    nat = _parse_wgrib2_txt(os.path.join(day_dir, f"nat_f{fxx:02d}_SGP.txt"))

    prof = {}
    for var, lev, val in nat:
        if lev.endswith("hybrid level"):
            n = int(lev.split()[0])
            prof.setdefault(n, {})[var] = val
    lev = sorted(prof)
    col = lambda v: np.array([prof[n].get(v, np.nan) for n in lev])
    zsfc = sfc[("HGT", "surface")]
    z = col("HGT") - zsfc
    p = col("PRES") / 100.0                      # Pa -> hPa
    thv = theta_v(col("TMP"), col("SPFH"), p)

    psfc = sfc[("PRES", "surface")] / 100.0
    t2 = sfc[("TMP", "2 m above ground")]
    q2 = sfc[("SPFH", "2 m above ground")]
    day = os.path.basename(os.path.normpath(day_dir))
    valid = pd.Timestamp(day) + pd.Timedelta(hours=run + fxx)
    return dict(z=z, thv=thv, u=col("UGRD"), v=col("VGRD"),
                z_s=2.0, thv_s=theta_v(t2, q2, psfc),
                hpbl=sfc.get(("HPBL", "surface"), np.nan), time=valid)


# ---------------------------------------------------------------- CESM2 columns
def read_cesm2(cesm_dir):
    """
    Read the extracted CESM2 SGP column (6hrLev) -> xarray Dataset with
    z (m AGL, hypsometric from the surface), thv, u, v on (time, lev),
    lowest level first. Works on plain arrays so that tiny differences in the
    stored `lev` values between files cannot break alignment.
    """
    import warnings
    try:
        dec = dict(decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
    except AttributeError:                       # older xarray
        dec = dict(use_cftime=True)

    def op(v):
        f = sorted(glob.glob(os.path.join(cesm_dir, f"{v}_CESM2_*SGP*.nc")))[0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # duplicate fill-value warnings
            return xr.open_dataset(f, **dec)

    ta, hus, ua, va, ps = (op(v) for v in ("ta", "hus", "ua", "va", "ps"))
    arr = lambda ds, v: ds[v].squeeze(drop=True).transpose("time", "lev").values.astype(float)
    T, q, u, v = arr(ta, "ta"), arr(hus, "hus"), arr(ua, "ua"), arr(va, "va")
    psv = ps["ps"].squeeze(drop=True).values.astype(float)
    a, b = ta["a"].values.astype(float), ta["b"].values.astype(float)
    p0 = float(ta["p0"].values)
    if not (T.shape == q.shape == u.shape == v.shape and T.shape[0] == psv.size):
        raise ValueError(f"shape mismatch: ta {T.shape}, hus {q.shape}, ua {u.shape}, "
                         f"va {v.shape}, ps {psv.shape}")
    # --- orient every variable bottom-up to match ta (files differ in level order; see report) ---
    t_bottom_first = np.nanmean(T[:, 0]) > np.nanmean(T[:, -1])          # warm end = surface
    q_bottom_first = np.nanmean(q[:, 0]) > np.nanmean(q[:, -1])          # moist end = surface
    lev_w = np.abs(ua["lev"].values.astype(float))
    w_bottom_first = lev_w[0] > lev_w[-1] if lev_w.max() > 2 else lev_w[0] > lev_w[-1]   # larger |p| = surface
    flip = lambda x, bf: x if bf == t_bottom_first else x[:, ::-1]
    q = flip(q, q_bottom_first)
    u, v = flip(u, w_bottom_first), flip(v, w_bottom_first)
    if not getattr(read_cesm2, "_reported", False):
        print(f"read_cesm2: level order bottom-first? ta={t_bottom_first}, hus={q_bottom_first}, "
              f"ua/va={w_bottom_first} -> hus/ua/va flipped where needed")
        read_cesm2._reported = True
    p = a[None, :] * p0 + b[None, :] * psv[:, None]          # Pa, (time, lev)

    order = np.argsort(-p[0])                                # bottom-up
    T, q, u, v, p = (x[:, order] for x in (T, q, u, v, p))

    tv = T * (1 + 0.61 * q)
    z = np.empty_like(p)
    z[:, 0] = RD * tv[:, 0] / G * np.log(psv / p[:, 0])
    for k in range(1, p.shape[1]):
        tvm = 0.5 * (tv[:, k - 1] + tv[:, k])
        z[:, k] = z[:, k - 1] + RD * tvm / G * np.log(p[:, k - 1] / p[:, k])

    thv = theta_v(T, q, p / 100.0)
    return xr.Dataset({"z": (("time", "lev"), z), "thv": (("time", "lev"), thv),
                       "u": (("time", "lev"), u), "v": (("time", "lev"), v)},
                      coords={"time": ta["time"].values})


def cesm2_pblh(ds, ric=0.25, zmax=5000.0):
    """
    PBL height (m AGL) for every CESM2 time step; reference = lowest model level
    (~64 m AGL). This is also CESM2's value in the common-reference (z_ref) run,
    since z_ref is defined as CESM2's mean lowest-level height.
    """
    z, thv, u, v = (ds[k].values for k in ("z", "thv", "u", "v"))
    out = np.full(z.shape[0], np.nan)
    for i in range(z.shape[0]):
        m = z[i] <= zmax
        out[i] = pblh_bulk_ri(z[i][m], thv[i][m], u[i][m], v[i][m],
                              z_s=z[i, 0], thv_s=thv[i, 0], ric=ric)
    return xr.DataArray(out, coords={"time": ds["time"].values}, dims="time", name="pblh")
