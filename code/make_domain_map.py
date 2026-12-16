"""
make_domain_map.py -- GIS-style study-domain map: continental US with state borders,
magnified into Oklahoma, showing the ARM SGP Central Facility (C1), the CESM2 grid
cell used, and a zoom of the HRRR 3-km grid around C1.

Needs: cartopy, shapely, numpy, matplotlib (all in the blpbl environment).
Boundary layers (Natural Earth; U.S. county outlines) are downloaded once into
data/gis/ on first run.
    python code/make_domain_map.py
Writes figures/fig0_study_domain.png (600 dpi) and .pdf.
"""
import json
import warnings
warnings.filterwarnings('ignore', category=RuntimeWarning)
import urllib.request
from pathlib import Path

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import numpy as np
from matplotlib.patches import ConnectionPatch
from shapely.geometry import box, shape

try:
    ROOT = Path(__file__).resolve().parents[1]
except NameError:
    ROOT = Path.cwd()
GIS = ROOT / "data" / "gis"
FIG = ROOT / "figures"
GIS.mkdir(parents=True, exist_ok=True)
FIG.mkdir(exist_ok=True)

NE = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/"
SOURCES = {
    "states": NE + "ne_50m_admin_1_states_provinces.geojson",
    "countries": NE + "ne_50m_admin_0_countries.geojson",
    "lakes50": NE + "ne_50m_lakes.geojson",
    "lakes10": NE + "ne_10m_lakes.geojson",
    "rivers": NE + "ne_10m_rivers_lake_centerlines.geojson",
    "roads": NE + "ne_10m_roads.geojson",
    "counties": "https://raw.githubusercontent.com/plotly/datasets/master/geojson-counties-fips.json",
}


def layer(name, bbox=None, keep=lambda p: True):
    """Load a GeoJSON layer (download once), optionally clipped to bbox (W, S, E, N)."""
    f = GIS / f"{name}.geojson"
    if not f.exists():
        print(f"downloading {name} ...")
        urllib.request.urlretrieve(SOURCES[name], f)
    feats = json.load(open(f))["features"]
    clip = box(*bbox) if bbox else None
    out = []
    for ft in feats:
        p = ft.get("properties") or {}
        if not keep(p) or ft.get("geometry") is None:
            continue
        g = shape(ft["geometry"])
        if clip is None or g.intersects(clip):
            out.append((p, g))
    return out


# ------------------------------------------------------------------ constants
C1 = (-97.488, 36.607)                         # ARM SGP Central Facility (lon, lat)
CESM = (-97.5, 36.282722513089)                # CESM2 column centre used
DLAT, DLON = 180 / 191, 1.25                   # CESM2 nominal 1-degree grid spacing
OK_EXT = (-103.25, -94.15, 33.45, 37.25)       # Oklahoma panel extent (W, E, S, N)
TOWNS = {"Oklahoma City": (-97.52, 35.47), "Tulsa": (-95.99, 36.15), "Enid": (-97.88, 36.40),
         "Stillwater": (-97.06, 36.12), "Ponca City": (-97.09, 36.71), "Lamont": (-97.56, 36.69),
         "Lawton": (-98.39, 34.60)}

PC = ccrs.PlateCarree()
ALB = ccrs.AlbersEqualArea(central_longitude=-96, central_latitude=37.5, standard_parallels=(29.5, 45.5))
LCC = ccrs.LambertConformal(central_longitude=-98.7, central_latitude=35.3, standard_parallels=(33.5, 36.5))

# ArcGIS "light grey canvas"-like palette
OCEAN, LAND, FOREIGN = "#D6E2EA", "#F4F3EF", "#E6E5E0"
STATE_EDGE, HILITE, HILITE_EDGE = "#9A9A9A", "#F3D9A4", "#8C6D2C"
WATER, COUNTY, ROAD = "#9EC3DD", "#D9D5CC", "#C98B6B"
STAR, CELL, CELL_EDGE, HRRR = "#C8102E", "#E69F00", "#B36B00", "#0072B2"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 8})

# ------------------------------------------------------------------ data
states = layer("states", keep=lambda p: p.get("admin") == "United States of America")
conus = [(p, g) for p, g in states if p.get("name") not in ("Alaska", "Hawaii")]
oklahoma = [g for p, g in states if p.get("name") == "Oklahoma"]
foreign = layer("countries", bbox=(-130, 20, -60, 55),
                keep=lambda p: p.get("ADMIN", p.get("admin")) in ("Canada", "Mexico"))
lakes50 = layer("lakes50", bbox=(-126, 23, -65, 50))
okb = (OK_EXT[0] - 0.5, OK_EXT[2] - 0.5, OK_EXT[1] + 0.5, OK_EXT[3] + 0.5)
lakes10 = layer("lakes10", bbox=okb)
rivers = layer("rivers", bbox=okb)
roads = layer("roads", bbox=okb, keep=lambda p: p.get("sov_a3") == "USA" and p.get("type") == "Major Highway")
counties = [(p, g) for p, g in layer("counties", bbox=okb)]
ok_counties = [g for p, g in counties if str(p.get("STATE", "")) == "40"]


def add(ax, geoms, **kw):
    ax.add_geometries(geoms, crs=PC, **kw)


def scale_bar(ax, proj, fx, fy, km):
    """Scale bar with its left end at axes fraction (fx, fy), so both panels match."""
    x0, y0 = ax.transData.inverted().transform(ax.transAxes.transform((fx, fy)))
    seg = km * 1e3 / 2
    for i, c in enumerate(["k", "white"]):
        ax.add_patch(mpatches.Rectangle((x0 + i * seg, y0), seg, km * 1e3 * 0.03, transform=proj,
                                        fc=c, ec="k", lw=0.6, zorder=20))
    for frac, t in [(0, "0"), (0.5, f"{km // 2:g}"), (1, f"{km:g} km")]:
        ax.text(x0 + frac * km * 1e3, y0 + km * 1e3 * 0.06, t, transform=proj, ha="center",
                va="bottom", fontsize=6.5, zorder=20)


def north_arrow(ax, x, y, size=0.07):
    ax.annotate("", xy=(x, y), xytext=(x, y - size), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>,head_width=0.35,head_length=0.6", color="k", lw=1.1))
    ax.text(x, y + 0.01, "N", transform=ax.transAxes, ha="center", va="bottom", fontsize=8,
            fontweight="bold")


def frame(ax):
    for sp in ax.spines.values():
        sp.set_edgecolor("#555555")
        sp.set_linewidth(0.8)


# ------------------------------------------------------------------ figure
fig = plt.figure(figsize=(7.2, 8.4))
ax1 = fig.add_axes([0.13, 0.565, 0.74, 0.40], projection=ALB)        # CONUS
ax2 = fig.add_axes([0.04, 0.10, 0.92, 0.41], projection=LCC)         # Oklahoma

# (a) CONUS
ax1.set_extent([-121.5, -72.5, 22.5, 50.0], crs=PC)
ax1.set_facecolor(OCEAN)
add(ax1, [g for _, g in foreign], facecolor=FOREIGN, edgecolor="#B8B8B2", lw=0.4)
add(ax1, [g for _, g in conus], facecolor=LAND, edgecolor=STATE_EDGE, lw=0.45)
add(ax1, [g for _, g in lakes50], facecolor=OCEAN, edgecolor="none")
add(ax1, oklahoma, facecolor=HILITE, edgecolor=HILITE_EDGE, lw=0.9)
ax1.plot(*C1, marker="*", ms=9, color=STAR, mec="white", mew=0.6, transform=PC, zorder=10)
gl = ax1.gridlines(crs=PC, draw_labels=True, xlocs=range(-120, -60, 10), ylocs=range(25, 55, 5),
                   color="#FFFFFF", lw=0.5, alpha=0.8)
gl.top_labels = gl.right_labels = False
gl.x_inline = gl.y_inline = False
gl.xlabel_style = {"size": 6.5, "color": "#555555", "rotation": 0}
gl.ylabel_style = {"size": 6.5, "color": "#555555", "rotation": 0}
scale_bar(ax1, ALB, 0.04, 0.035, 1000)
north_arrow(ax1, 0.955, 0.93)
ax1.text(-0.012, 1.012, "(a)", transform=ax1.transAxes, ha="right", va="bottom", fontweight="bold", fontsize=9)
ax1.set_title("Continental United States", loc="center", fontsize=9)
frame(ax1)

# extent box of panel (b), drawn on (a)
W, E, S, N = OK_EXT
lon_edge = np.r_[np.linspace(W, E, 50), np.full(50, E), np.linspace(E, W, 50), np.full(50, W)]
lat_edge = np.r_[np.full(50, S), np.linspace(S, N, 50), np.full(50, N), np.linspace(N, S, 50)]
ax1.plot(lon_edge, lat_edge, color="#333333", lw=0.9, transform=PC, zorder=11)

# (b) Oklahoma
ax2.set_extent([W, E, S, N], crs=PC)
ax2.set_facecolor(FOREIGN)                     # outside Oklahoma: same grey as Canada/Mexico in (a)
ok_shape = oklahoma[0]
for g in oklahoma[1:]:
    ok_shape = ok_shape.union(g)
inside = lambda geoms: [x for x in (g.intersection(ok_shape) for g in geoms) if not x.is_empty]
add(ax2, oklahoma, facecolor=LAND, edgecolor="none")
add(ax2, ok_counties, facecolor="none", edgecolor=COUNTY, lw=0.35)
add(ax2, inside([g for _, g in rivers]), facecolor="none", edgecolor=WATER, lw=0.7)
add(ax2, inside([g for _, g in lakes10]), facecolor=WATER, edgecolor=WATER, lw=0.3)
add(ax2, inside([g for _, g in roads]), facecolor="none", edgecolor=ROAD, lw=0.6, alpha=0.75)
add(ax2, oklahoma, facecolor="none", edgecolor=HILITE_EDGE, lw=1.2)

# CESM2 grid cell used and its centre (the extracted model column)
cell = box(CESM[0] - DLON / 2, CESM[1] - DLAT / 2, CESM[0] + DLON / 2, CESM[1] + DLAT / 2)
add(ax2, [cell], facecolor=CELL, alpha=0.28, edgecolor=CELL_EDGE, lw=1.3, zorder=6)

for name, (lo, la) in TOWNS.items():
    if name == "Lamont":                       # shown in the zoom inset instead
        continue
    ax2.plot(lo, la, "o", ms=2.6, color="#3A3A3A", transform=PC, zorder=8)
    dx, dy, ha = {"Lamont": (-0.06, 0.04, "right"), "Enid": (-0.06, -0.12, "right"),
                  "Ponca City": (0.06, -0.15, "left")}.get(name, (0.06, -0.12, "left"))
    ax2.text(lo + dx, la + dy, name, transform=PC, fontsize=6.5, color="#3A3A3A", ha=ha, zorder=8)
ax2.plot(*C1, marker="*", ms=13, color=STAR, mec="white", mew=0.7, transform=PC, zorder=12)
ax2.text(C1[0] + 0.05, C1[1] + 0.19, "ARM SGP C1", transform=PC, fontsize=7.5, fontweight="bold", ha="center",
         color="#222222", zorder=12,
         bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))
ax2.text(-100.0, 35.55, "OKLAHOMA", transform=PC, fontsize=8.5, color="#8A8A8A", fontweight="bold",
         ha="center", zorder=7)

gl2 = ax2.gridlines(crs=PC, draw_labels=True, xlocs=range(-104, -93, 1), ylocs=np.arange(33, 38, 1),
                    color="#BBBBBB", lw=0.3, alpha=0.0)
gl2.top_labels = gl2.right_labels = False
gl2.x_inline = gl2.y_inline = False
gl2.xlabel_style = {"size": 6.5, "color": "#555555", "rotation": 0}
gl2.ylabel_style = {"size": 6.5, "color": "#555555"}
scale_bar(ax2, LCC, 0.025, 0.035, 100)
north_arrow(ax2, 0.975, 0.93)
ax2.text(-0.012, 1.012, "(b)", transform=ax2.transAxes, ha="right", va="bottom", fontweight="bold", fontsize=9)
ax2.set_title("Oklahoma", loc="center", fontsize=9)
frame(ax2)

# zoom inset: HRRR 3-km grid around C1 (schematic alignment)
zx, zy = 0.13, 0.09
ins = fig.add_axes([0.085, 0.135, zx * 1.25, zy * 2.2], projection=LCC)
half = 0.12
ins.set_extent([C1[0] - half * 1.25, C1[0] + half * 1.25, C1[1] - half, C1[1] + half], crs=PC)
ins.set_facecolor(LAND)
add(ins, [g for p, g in counties if str(p.get("STATE", "")) == "40"], facecolor="none", edgecolor=COUNTY, lw=0.5)
cx, cy = LCC.transform_point(*C1, PC)
for k in range(-8, 9):
    ins.plot([cx + (k + 0.5) * 3e3] * 2, [cy - 30e3, cy + 30e3], transform=LCC, color=HRRR, lw=0.35, alpha=0.55)
    ins.plot([cx - 30e3, cx + 30e3], [cy + (k + 0.5) * 3e3] * 2, transform=LCC, color=HRRR, lw=0.35, alpha=0.55)
ins.add_patch(mpatches.Rectangle((cx - 1.5e3, cy - 1.5e3), 3e3, 3e3, transform=LCC, fc=HRRR, alpha=0.35,
                                 ec=HRRR, lw=0.8))
ins.plot(*C1, marker="*", ms=10, color=STAR, mec="white", mew=0.6, transform=PC, zorder=10)
ins.plot(*TOWNS["Lamont"], "o", ms=2.6, color="#3A3A3A", transform=PC)
ins.text(TOWNS["Lamont"][0] + 0.01, TOWNS["Lamont"][1] + 0.012, "Lamont", transform=PC, fontsize=6)
ins.set_title("Zoom: C1 in the HRRR grid", fontsize=6.5, pad=2)
ZOOM = "#333333"                                 # zoom box, inset frame and connectors
for sp in ins.spines.values():
    sp.set_edgecolor(ZOOM)
    sp.set_linewidth(0.9)
zw, zs, ze, zn = C1[0] - half * 1.25, C1[1] - half, C1[0] + half * 1.25, C1[1] + half
add(ax2, [box(zw, zs, ze, zn)], facecolor="none", edgecolor=ZOOM, lw=0.9, zorder=11)
for lon, lat, corner in [(zw, zn, (1.0, 1.0)), (zw, zs, (1.0, 0.0))]:   # box left corners -> inset right corners
    xa, ya = LCC.transform_point(lon, lat, PC)
    fig.add_artist(ConnectionPatch(xyA=(xa, ya), coordsA=ax2.transData, xyB=corner, coordsB=ins.transAxes,
                                   color=ZOOM, lw=0.6, ls=(0, (4, 2)), zorder=11))

# connector lines from the box in (a) to the top corners of (b)
for lon, lat, xb in [(W, S, 0.0), (E, S, 1.0)]:
    xa, ya = ALB.transform_point(lon, lat, PC)
    con = ConnectionPatch(xyA=(xa, ya), coordsA=ax1.transData, xyB=(xb, 1.0), coordsB=ax2.transAxes,
                          color="#555555", lw=0.7, ls=(0, (4, 2)))
    fig.add_artist(con)

# legend
handles = [
    mlines.Line2D([], [], marker="*", ls="", ms=10, color=STAR, mec="white", label="ARM SGP Central Facility (C1)"),
    mpatches.Patch(fc=CELL, alpha=0.28, ec=CELL_EDGE, label="CESM2 grid cell used (0.94° × 1.25°)"),
    mlines.Line2D([], [], color=HRRR, lw=0.8, label="HRRR 3-km grid (zoom)"),
    mpatches.Patch(fc=HRRR, alpha=0.35, ec=HRRR, label="HRRR grid cell containing C1"),
]
fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=6.6, frameon=False, bbox_to_anchor=(0.5, 0.005))

for ext in ("png", "pdf"):
    fig.savefig(FIG / f"fig0_study_domain.{ext}", dpi=600, bbox_inches="tight", pad_inches=0.04)
print("saved:", FIG / "fig0_study_domain.png")
