"""
make_figures.py (v14: model-vs-observation comparisons only) -- figures for the HRRR vs. CESM2 PBL project.

    python code/make_figures.py            # paper style (7.2 in wide)
    python code/make_figures.py slides     # presentation style (16:9, large fonts)
    python code/make_figures.py both

Figure 1 (2x2): (a) PBL height, CESM2 vs. ARM (JJA 2001-2014; 01/07/13/19 CDT);
               (b) PBL height, HRRR vs. ARM (event days; HRRR hourly + both at the sonde times, ARM connected);
               (c) low cloud, HRRR vs. ceilometer (shallow-Cu event days, hourly + daytime means);
               (d) low cloud, JJA 2001-2014: ARM and CESM2 CLDLOW JJA 24-h means only
                   (CESM2 low cloud is archived monthly only, so it has no diurnal cycle).
Figure 2 (1x4): theta_v profiles, CESM2 vs. ARM (07, 13 CDT) and HRRR vs. ARM (~06:30, ~12:30 CDT).
v7 removes: ARM 64 m reference, HRRR HPBL, lidar depth, individual sondes, clear-day cloud,
CESM2 total cloud, bulk buoyancy/shear panels (values kept in the script outputs / Table 1).
Symbols (define in captions): h = PBL height (bulk Ri 0.25), f = low-cloud fraction, overbar = time mean
(c: 07-19 CDT; d: JJA 24 h), t_s = sonde times, z = height AGL.
Panels whose input CSV is missing show "data not available". PNG 600 dpi + PDF to figures/.
"""
import glob
import sys
import warnings
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pblh as P

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
DATA, DER, FIG = ROOT / "data", ROOT / "data" / "derived", ROOT / "figures"
FIG.mkdir(exist_ok=True)
EXAMPLE_DAY = None            # e.g. "20230608"; None = first event day with 11 and 17 UTC sondes

C = {"arm": "#000000", "arm64": "#8C8C8C", "cesm": "#E69F00", "hrrr": "#0072B2"}   # Okabe-Ito
STYLES = {
    "paper":  dict(font=9.5, fig1=(6.2, 4.7), fig2=(6.5, 2.8), lw=1.6, ms=4.0, suffix=""),
    "slides": dict(font=16,  fig1=(12.0, 8.6), fig2=(13.3, 5.4), lw=2.6, ms=7.0, suffix="_slides"),
}
KM = mpl.ticker.FuncFormatter(lambda v, _: f"{v / 1000:g}")
ZTOP = 3000.0


def set_style(s):
    mpl.rcParams.update({
        "font.size": s["font"], "axes.titlesize": s["font"] * 1.12, "axes.labelsize": s["font"],
        "xtick.labelsize": s["font"] * 0.95, "ytick.labelsize": s["font"] * 0.95,
        "legend.fontsize": s["font"] * 0.9, "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
        "axes.spines.top": True, "axes.spines.right": True, "axes.linewidth": 0.8,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3.5, "ytick.major.size": 3.5,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8, "axes.grid": False,
        "legend.frameon": False, "legend.handlelength": 1.8, "legend.columnspacing": 1.0,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42,
    })


def panel_label(ax, letter, text):
    ax.set_title(f"({letter})", loc="left", fontweight="bold")
    ax.set_title(text, loc="center")


def no_data(ax, letter, text):
    panel_label(ax, letter, text)
    ax.text(0.5, 0.5, "data not available", transform=ax.transAxes, ha="center", va="center", color="#888888")


def save(fig, name, s):
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}{s['suffix']}.{ext}", dpi=600)
    plt.close(fig)
    print("saved:", FIG / f"{name}{s['suffix']}.png")


def quartiles(df, by, col):
    q = df.groupby(by)[col].quantile([.25, .5, .75]).unstack()
    return q.index.values.astype(float), q[.25].values, q[.5].values, q[.75].values


def read(name, **kw):
    f = DER / name
    return pd.read_csv(f, **kw) if f.exists() else None


# ------------------------------------------------------------------ data
arm = pd.read_csv(DER / "arm_sonde_pblh.csv", parse_dates=["time_utc", "time_cdt"])
cesm = pd.read_csv(DER / "cesm2_pblh.csv")
hrrr = pd.read_csv(DER / "hrrr_pblh.csv", parse_dates=["time_utc", "time_cdt"])
days = sorted(set((DATA / "events/days_clear.txt").read_text().split()
                  + (DATA / "events/days_shallow_cu.txt").read_text().split()))
a = arm[arm.time_utc.dt.year.between(2001, 2014) & arm.time_utc.dt.month.between(6, 8)].copy()
h = a.time_utc.dt.hour + a.time_utc.dt.minute / 60
a = a[np.abs(h - np.round(h / 6) * 6) <= 1.5].copy()
a["hour_cdt"] = ((np.round(h.loc[a.index] / 6) * 6 % 24).astype(int) - 5) % 24
hr = hrrr.assign(hour_cdt=hrrr.time_cdt.dt.hour)
ev = arm[arm.time_cdt.dt.strftime("%Y%m%d").isin(days)].copy()
ev["hcdt"] = ev.time_cdt.dt.hour + ev.time_cdt.dt.minute / 60
ev = ev[ev.hcdt.between(6, 20)]

cw = read("cloud_weather_hourly.csv")
cly = read("cloud_low_jja_yearly.csv")
ceil = read("ceil_hourly_cloud.csv", parse_dates=["time_utc"])
if ceil is not None:
    ceil = ceil[(ceil.n >= 60) & ceil.time_utc.dt.year.between(2001, 2014) & ceil.time_utc.dt.month.between(6, 8)].copy()
    ceil["hcdt"] = (ceil.time_utc - pd.Timedelta(hours=5)).dt.hour
    ceil["frac_low"] *= 100


RING = 1.6                          # outer ring diameter / marker diameter (white gap in between)


def ringed(ax, x, y, mk, color, s, z=3):
    """Marker with a concentric outer ring and a white gap between them."""
    ax.plot(x, y, ls="none", marker=mk, ms=s["ms"] * RING, mfc="white", mec=color, mew=s["lw"] * 0.55, zorder=z)
    ax.plot(x, y, ls="none", marker=mk, ms=s["ms"], color=color, mec=color, zorder=z + 0.1)


def mhandle(mk, color, s, label, ls="none"):
    """Legend handle matching ringed(): ring (+ optional line) overlaid with the solid marker."""
    ring = Line2D([], [], ls=ls, color=color, lw=s["lw"], marker=mk, ms=s["ms"] * RING, mfc="white", mec=color,
                  mew=s["lw"] * 0.55)
    dot = Line2D([], [], ls="none", marker=mk, ms=s["ms"], color=color)
    return (ring, dot), label


def legend(ax, items, ncol=2, **kw):
    ax.legend([h for h, _ in items], [l for _, l in items], ncol=ncol, loc="upper left",
              handler_map={tuple: HandlerTuple(ndivide=1)}, columnspacing=1.0, handlelength=2.0, **kw)


def iqr_bars(ax, x, q1, md, q3, color, s):
    ax.errorbar(x, md, yerr=[md - q1, q3 - md], fmt="none", ecolor=color, elinewidth=s["lw"] * 0.8,
                capsize=s["ms"] * 0.7, zorder=2)


def climate_errorbars(ax, s, series, xpos=(1, 7, 13, 19)):
    items = []
    for col, df, lab, c, mk, ls, fill, dx in series:
        if df is None or col not in df:
            continue
        x, q1, md, q3 = quartiles(df, "hour_cdt", col)
        ax.plot(x + dx, md, ls=ls, color=c, lw=s["lw"] * 0.8, zorder=1.5)
        iqr_bars(ax, x + dx, q1, md, q3, c, s)
        ringed(ax, x + dx, md, mk, c, s)
        items.append(mhandle(mk, c, s, lab, ls=ls))
    ax.set(xticks=list(xpos), xticklabels=[f"{t:02d}" for t in xpos], xlim=(-1, 21), xlabel="Time (CDT)")
    return items


# ------------------------------------------------------------------ figure 1
WIN = {"morning (~06:30)": 6.5, "midday (~12:30)": 12.5, "evening (~18:30)": 18.5}
TICKS_DAY = range(7, 20, 2)


def errbar(ax, x, vals, color, mk, s):
    q1, md, q3 = np.nanpercentile(vals, [25, 50, 75])
    iqr_bars(ax, [x], np.array([q1]), np.array([md]), np.array([q3]), color, s)
    ringed(ax, [x], [md], mk, color, s)
    return md


def figure1(s):
    set_style(s)
    fig, ax = plt.subplots(2, 2, figsize=s["fig1"], constrained_layout=True)
    (a1, b1), (c1, d1) = ax

    # (a) PBL height, climate: CESM2 vs ARM, JJA 2001-2014 (median, IQR)
    items = climate_errorbars(a1, s, [("ri25", a, r"$h_\mathrm{ARM}$", C["arm"], "o", "-", True, -0.5),
                                      ("ri25", cesm, r"$h_\mathrm{CESM2}$", C["cesm"], "s", "-", True, 0.5)])
    a1.set(ylabel="$h$ (km)")
    panel_label(a1, "a", "$h$, climate")
    legend(a1, items)

    # (b) PBL height, weather: HRRR hourly (timing) + ARM vs HRRR at the sonde times (same days)
    x, q1, md, q3 = quartiles(hr, "hour_cdt", "ri25")
    b1.fill_between(x, q1, q3, color=C["hrrr"], alpha=0.15, lw=0)
    b1.plot(x, md, "--", color=C["hrrr"], lw=s["lw"], zorder=1.5)          # broken: HRRR hourly
    items = [(Line2D([], [], color=C["hrrr"], ls="--", lw=s["lw"]), r"$h_\mathrm{HRRR}$")]
    mt = read("hrrr_vs_arm_matched.csv")
    if mt is not None:
        for col, c, dx in (("arm", C["arm"], -0.3), ("hrrr_ri", C["hrrr"], 0.3)):   # solid: joins the t_s medians
            b1.plot([xp + dx for xp in WIN.values()], [mt[mt.period == per][col].median() for per in WIN],
                    "-", color=c, lw=s["lw"] * 0.8, zorder=1.5)
        for per, xp in WIN.items():
            g = mt[mt.period == per]
            errbar(b1, xp - 0.3, g.arm, C["arm"], "o", s)
            errbar(b1, xp + 0.3, g.hrrr_ri, C["hrrr"], "s", s)
        items += [mhandle("o", C["arm"], s, r"$h_\mathrm{ARM}(t_s)$", ls="-"),
                  mhandle("s", C["hrrr"], s, r"$h_\mathrm{HRRR}(t_s)$", ls="-")]
    b1.set(xlim=(5.5, 19.5), xticks=TICKS_DAY, xticklabels=[f"{t:02d}" for t in TICKS_DAY], xlabel="Time (CDT)")
    panel_label(b1, "b", "$h$, weather")
    legend(b1, items)
    for axi in (a1, b1):
        axi.set_ylim(-0.05 * ZTOP, ZTOP)
        axi.set_yticks(np.arange(0, ZTOP + 1, 1000))            # integer km
        axi.yaxis.set_major_formatter(KM)

    # (c) low cloud, weather: HRRR vs ceilometer on the shallow-cumulus event days (+ daytime means)
    if cw is not None:
        g = cw[cw.type == "shallow_cu"].groupby("hcdt")[["arm_low", "hrrr_low"]].mean()
        cu = cw[cw.type == "shallow_cu"]                  # daytime means over the same paired hours
        items = []
        for col, c, mk, lab in (("arm_low", C["arm"], "o", "ARM"), ("hrrr_low", C["hrrr"], "s", "HRRR")):
            c1.plot(g.index + 0.5, g[col], "-", color=c, lw=s["lw"], zorder=1.5)
            ringed(c1, g.index + 0.5, g[col], mk, c, s)
            items.append(mhandle(mk, c, s, rf"$f_\mathrm{{{lab}}}$", ls="-"))
        for col, c, lab in (("arm_low", C["arm"], "ARM"), ("hrrr_low", C["hrrr"], "HRRR")):
            c1.axhline(cu[col].mean(), color=c, ls="--", lw=s["lw"] * 0.8, zorder=1)
            items.append((Line2D([], [], color=c, ls="--", lw=s["lw"] * 0.8), rf"$\overline{{f}}_\mathrm{{{lab}}}$"))
        print(f"  Fig 1c daytime means: ARM {cu.arm_low.mean():.1f}%, HRRR {cu.hrrr_low.mean():.1f}% "
              f"(hours {cu.hcdt.min()}-{cu.hcdt.max()} CDT, n = {len(cu)} paired hours)")
        c1.set(xlim=(5.5, 19.5), xticks=TICKS_DAY, xticklabels=[f"{t:02d}" for t in TICKS_DAY],
               xlabel="Time (CDT)", ylabel="$f$ (%)", ylim=(-0.05 * 70, 70), yticks=range(0, 71, 10))
        panel_label(c1, "c", "$f$, weather")
        legend(c1, items)
    else:
        no_data(c1, "c", "Low cloud, weather")

    # (d) low cloud, climate: JJA 2001-2014 24-h means only (CESM2 CLDLOW is archived monthly -> no diurnal cycle)
    if ceil is not None and cly is not None:
        items = []
        for val, c, lab in ((ceil.frac_low.mean(), C["arm"], "ARM"), (cly["cesm2"].mean(), C["cesm"], "CESM2")):
            d1.axhline(val, color=c, ls="--", lw=s["lw"])
            items.append((Line2D([], [], color=c, ls="--", lw=s["lw"]), rf"$\overline{{f}}_\mathrm{{{lab}}}$"))
        d1.set(xlim=(-0.5, 24.5), xticks=[1, 7, 13, 19], xticklabels=["01", "07", "13", "19"],
               xlabel="Time (CDT)", ylabel="$f$ (%)", ylim=(-0.05 * 30, 30), yticks=range(0, 31, 10))
        panel_label(d1, "d", "$f$, climate")
        legend(d1, items)
    else:
        no_data(d1, "d", "Low cloud, climate")
    save(fig, "fig1_pblh_diurnal", s)


# ------------------------------------------------------------------ figure 2
ZG = np.arange(0, 3001, 20.0)
SDIR = DATA / "arm" / "sgpsondewnpnC1.b1"


def on_grid(z, thv):
    o = np.argsort(z)
    return np.interp(ZG, np.asarray(z)[o], np.asarray(thv)[o], left=np.nan, right=np.nan)


def arm_composite(utc_hour):
    prof = []
    for y in range(2001, 2015):
        for f in glob.glob(str(SDIR / f"*.{y}0[678]??.*.cdf")):
            t = f.split(".")[-2]
            if abs(int(t[:2]) + int(t[2:4]) / 60 - utc_hour) <= 1.5:
                try:
                    sd = P.read_sonde(f)
                    prof.append(on_grid(sd["z"], sd["thv"]))
                except Exception:
                    pass
    prof = np.array(prof)
    return np.nanpercentile(prof, [25, 50, 75], axis=0), len(prof)


def sonde_for(day, utc_hour):
    for f in sorted(glob.glob(str(SDIR / f"*.{day}.*.cdf"))):
        if abs(int(f.split(".")[-2][:2]) - utc_hour) <= 1:
            return f


def event_composites(utc_lo, utc_hi):
    """ARM sondes launched utc_lo-utc_hi UTC on event days and HRRR at the nearest forecast hour."""
    arm_p, hr_p, arm_top, hr_top = [], [], [], []
    for d in days:
        for f in sorted(glob.glob(str(SDIR / f"*.{d}.*.cdf"))):
            t = f.split(".")[-2]
            hutc = int(t[:2]) + int(t[2:4]) / 60
            if not (utc_lo <= hutc < utc_hi):
                continue
            try:
                sd = P.read_sonde(f)
                fxx = int(min(max(round(hutc - 12), 0), 12))
                hh = P.read_hrrr(DATA / "hrrr" / d, fxx)
            except Exception:
                continue
            arm_p.append(on_grid(sd["z"], sd["thv"]))
            hr_p.append(on_grid(hh["z"], hh["thv"]))
            arm_top.append(P.pblh_bulk_ri(sd["z"], sd["thv"], sd["u"], sd["v"], sd["z_s"], sd["thv_s"]))
            hr_top.append(P.pblh_bulk_ri(hh["z"], hh["thv"], hh["u"], hh["v"], hh["z_s"], hh["thv_s"]))
            break
    q = lambda arr: np.nanpercentile(np.array(arr), [25, 50, 75], axis=0)
    return dict(arm=q(arm_p), hrrr=q(hr_p), n=len(arm_p),
                arm_top=np.nanmedian(arm_top), hrrr_top=np.nanmedian(hr_top))


def figure2(s, cache={}):
    if not cache:
        cds = P.read_cesm2(DATA / "cesm2_sgp")
        tt = cds["time"].values
        for lab, a_utc, c_utc in [("07", 11, 12), ("13", 17, 18)]:
            sel = [i for i, x in enumerate(tt) if 2001 <= x.year <= 2014 and 6 <= x.month <= 8 and x.hour == c_utc]
            z, th = cds["z"].values[sel], cds["thv"].values[sel]
            cq = np.nanpercentile(np.array([on_grid(z[i], th[i]) for i in range(len(sel))]), [25, 50, 75], axis=0)
            aq, an = arm_composite(a_utc)
            cache[lab] = dict(arm=aq, arm_n=an, cesm=cq, cesm_n=len(sel), lev=np.median(z, axis=0))
        cache["ev_am"] = event_composites(10.5, 13.0)       # launches ~11:30 UTC = ~06:30 CDT
        cache["ev_pm"] = event_composites(16.5, 19.0)       # launches ~17:30 UTC = ~12:30 CDT
    set_style(s)
    lw, ms = s["lw"], s["ms"]
    fig, top = plt.subplots(1, 4, figsize=s["fig2"], sharey=True, layout="constrained")
    top = list(top)
    pbl_arm, pbl_cesm = a.groupby("hour_cdt").ri25.median(), cesm.groupby("hour_cdt").ri25.median()

    def pbl_line(axi, y, color, ls="--"):
        if np.isfinite(y):
            axi.axhline(y, color=color, ls=ls, lw=lw * 0.8, zorder=1)

    def band(axi, qq, color, alpha):
        axi.fill_betweenx(ZG, qq[0], qq[2], color=color, alpha=alpha, lw=0)
        axi.plot(qq[1], ZG, color=color, lw=lw)

    lims = []
    for k, hc in enumerate(["07", "13"]):                          # (a, b) CESM2 vs ARM
        d, axk = cache[hc], top[k]
        band(axk, d["arm"], C["arm"], 0.12)
        band(axk, d["cesm"], C["cesm"], 0.22)
        pbl_line(axk, pbl_arm.get(int(hc), np.nan), C["arm"])
        pbl_line(axk, pbl_cesm.get(int(hc), np.nan), C["cesm"])
        panel_label(axk, "ab"[k], f"{hc}, climate")
        lims += [d["arm"][1], d["cesm"][1]]
        print(f"  Fig 2{'ab'[k]}: ARM n = {d['arm_n']}, CESM2 n = {d['cesm_n']}")
    for k, key in enumerate(["ev_am", "ev_pm"]):                  # (c, d) HRRR vs ARM
        d, axk = cache[key], top[k + 2]
        band(axk, d["arm"], C["arm"], 0.12)
        band(axk, d["hrrr"], C["hrrr"], 0.20)
        pbl_line(axk, d["arm_top"], C["arm"])
        pbl_line(axk, d["hrrr_top"], C["hrrr"])
        panel_label(axk, "cd"[k], "06:30, weather" if key == "ev_am" else "12:30, weather")
        lims += [d["arm"][1], d["hrrr"][1]]
        print(f"  Fig 2{'cd'[k]}: event-day pairs n = {d['n']}")
    v = np.concatenate([np.ravel(x) for x in lims]); v = v[np.isfinite(v)]
    lo, hi = np.percentile(v, [0.5, 99.5])
    for axk in top:
        axk.set_xlim(min(lo - 0.06 * (hi - lo), 298.5), max(hi + 0.06 * (hi - lo), 316.5))
        axk.set_xticks([300, 305, 310, 315])
        axk.set_xlabel(r"$\theta_v$ (K)")
    for axk in top[1:]:
        plt.setp(axk.get_yticklabels(), visible=False)
    top[0].set(ylim=(0, ZTOP), ylabel="$z$ (km)")
    top[0].set_yticks(np.arange(0, ZTOP + 1, 1000))
    top[0].yaxis.set_major_formatter(KM)

    handles = [Line2D([], [], color=C["arm"], lw=lw, label="ARM"),
               Line2D([], [], color=C["cesm"], lw=lw, label="CESM2"),
               Line2D([], [], color=C["hrrr"], lw=lw, label="HRRR"),
               Line2D([], [], color="#444444", ls="--", lw=lw * 0.8, label="$h$")]
    fig.legend(handles=handles, loc="outside upper center", ncol=4)
    save(fig, "fig2_profiles", s)


if __name__ == "__main__":
    arg = (sys.argv[1:] or ["paper"])[0]
    for name in (["paper", "slides"] if arg == "both" else [arg]):
        figure1(STYLES[name])
        figure2(STYLES[name])
