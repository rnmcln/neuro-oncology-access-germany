"""Figures 1-3 (matplotlib). Greyscale with one muted accent; direct labels, no in-plot keys."""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from pyproj import Transformer
from common import DER, TAB, FIG

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5,
                     "ytick.major.size": 2.5, "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42})
DARK, MID, LIGHT, PALE, ACC, ACC_D = "#2E3440", "#6B7280", "#AEB6C3", "#E5E9F0", "#C07A5E", "#9C4F3E"
STATE_COL = {"none": ACC, "one": "#4C566A", "ge2": PALE}
STATE_TXT = {"none": "white", "one": "white", "ge2": DARK}

g = pd.read_csv(DER / "grid_cell_results.csv.gz")
grid = pd.read_csv(DER / "grid.csv.gz", usecols=["x_mp_1km", "y_mp_1km"])
d = pd.read_csv(DER / "destinations.csv")
lan = gpd.read_file(DER / "lan_3035.gpkg")
S = pd.read_csv(TAB / "scenario_summary.csv", index_col=0)
LO = pd.read_csv(TAB / "sole_provider_by_certificate.csv")
ST = pd.read_csv(TAB / "state_summary.csv", index_col=0)
CC = pd.read_csv(TAB / "cumulative_coverage_by_minute.csv", index_col=0)
DX = np.c_[Transformer.from_crs(4326, 3035, always_xy=True).transform(d.lon.values, d.lat.values)]
NAMES = {"Bremen": "Bremen-Mitte", "Hamburg": "Hamburg-Heidberg", "Günzburg": "Ulm (Günzburg)",
         "Freiburg im Breisgau": "Freiburg", "Villingen-Schwenningen": "Villingen-Schwenningen"}


def panel(ax, s, dx=0.0, dy=1.0):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=8, va="bottom", ha="left")


# ---- Figure 1: maps -------------------------------------------------------------------
xs, ys = grid.x_mp_1km.values, grid.y_mp_1km.values
x0, y0 = xs.min(), ys.min()
W, H = int((xs.max() - x0) // 1000) + 1, int((ys.max() - y0) // 1000) + 1
ci, ri = ((xs - x0) // 1000).astype(int), ((ys - y0) // 1000).astype(int)


def raster(v):
    R = np.full((H, W), np.nan)
    R[ri, ci] = v
    return R


ext = (x0 - 500, x0 + W * 1000 - 500, y0 - 500, y0 + H * 1000 - 500)
z = np.load(DER / "travel_times_full.npz")
assert np.array_equal(z["grid_id"], g.GITTER_ID_1km.values.astype(str))
t1_raw = z["TF"][:, (d.group == "certified").values].min(1)      # unrounded, nearest certified site
tb = np.digitize(t1_raw, [30, 45, 60, 90], right=True)          # categories use <= as in the analysis
nb = np.minimum(g.n_certificates_within60.values, 2)
cert, unc = d[d.group == "certified"], d[d.group == "uni_uncertified"]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.9))
for ax, R, cols, lab, ticks in [
        (axs[0], raster(tb), ["#D3D9E2", "#AEB6C3", "#7B8494", ACC, ACC_D],
         "Driving time to nearest certified provider (min)", ["≤30", "30–45", "45–60", "60–90", ">90"]),
        (axs[1], raster(nb), [ACC, "#4C566A", "#C9D0DB"],
         "Certified providers within 60 min", ["None", "One", "Two or more"])]:
    im = ax.imshow(R, origin="lower", extent=ext, cmap=ListedColormap(cols),
                   norm=BoundaryNorm(np.arange(len(cols) + 1) - 0.5, len(cols)), interpolation="nearest")
    lan.boundary.plot(ax=ax, color=DARK, linewidth=0.3)
    u = cert.university.values.astype(bool)
    ax.plot(DX[cert.index[u], 0], DX[cert.index[u], 1], "o", ms=2.6, mfc=DARK, mec="white", mew=0.3, ls="none")
    ax.plot(DX[cert.index[~u], 0], DX[cert.index[~u], 1], "o", ms=2.6, mfc="white", mec=DARK, mew=0.5, ls="none")
    ax.plot(DX[unc.index, 0], DX[unc.index, 1], "x", ms=3.2, mec=DARK, mew=0.8, ls="none")
    ax.set_aspect("equal"); ax.set_axis_off(); ax.set_xlim(ext[:2]); ax.set_ylim(ext[2:])
    sx, sy = ext[0] + 12000, ext[3] - 75000                       # 100-km scale bar, open sea area top left
    ax.plot([sx, sx + 100000], [sy, sy], color=DARK, lw=0.8, solid_capstyle="butt")
    ax.text(sx + 50000, sy + 9000, "100 km", ha="center", va="bottom", fontsize=6.3, color=DARK)
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.035, pad=0.01, ticks=range(len(cols)))
    cb.ax.set_xticklabels(ticks); cb.outline.set_linewidth(0.3); cb.ax.tick_params(length=0, labelsize=6.5)
    cb.set_label(lab, fontsize=7)
panel(axs[0], "a"); panel(axs[1], "b")
fig.subplots_adjust(wspace=0.04, left=0.01, right=0.99, top=0.97, bottom=0.06)
fig.savefig(FIG / "Figure_1_maps.png"); plt.close(fig)


# ---- Figure 2: provider states by network and first/second provider times -------------
def stacked(ax, labels, rows, label_segments=True, fs=6.3, thr=4.5):
    y = np.arange(len(rows))[::-1]
    for yi, r in zip(y, rows):
        left = 0
        for k in ("none", "one", "ge2"):
            v = r[k]
            ax.barh(yi, v, left=left, height=0.62, color=STATE_COL[k], edgecolor="white", linewidth=0.4)
            if v >= thr:
                ax.text(left + v / 2, yi, f"{v:.1f}", ha="center", va="center", fontsize=fs, color=STATE_TXT[k])
            left += v
    ax.set_yticks(y); ax.set_yticklabels(labels); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100])
    ax.spines["left"].set_visible(False)
    return y


nets = [("Current network + 5 hypothetical certifications", "certified_plus_uncert_uni"),
        ("All certified providers", "certified"),
        ("Best 36-site selection", "maxcover36"),
        ("All university departments", "university_all"),
        ("Certified university sites", "university_certified"),
        ("Certified non-university sites", "nonuniversity_certified")]
rows = [{"none": S.loc[k, "pct_none_60"], "one": S.loc[k, "pct_one_60"], "ge2": S.loc[k, "pct_ge2_60"]} for _, k in nets]
labels = [f"{lab} ({int(S.loc[k, 'n_sites'])})" for lab, k in nets]
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1.25, 1], "wspace": 0.18})
y = stacked(a, labels, rows)
r0 = rows[0]
for txt, xc in (("None", r0["none"] / 2), ("One", r0["none"] + r0["one"] / 2),
                ("Two or more", r0["none"] + r0["one"] + r0["ge2"] / 2)):
    a.text(xc, y[0] + 0.55, txt, ha="center", va="bottom", fontsize=6.5, color=DARK)
a.set_xlabel("Residents by number of certified providers within 60 min (%)")
panel(a, "a", dx=-0.62, dy=1.02)
b.axvline(60, color=PALE, lw=0.6, zorder=0)
b.plot(CC.index, CC["certified"], color=DARK, lw=0.9)
b.plot(CC.index, CC["certified_second_provider"], color=ACC, lw=0.9)
v1, v2 = CC["certified"].loc[60], CC["certified_second_provider"].loc[60]
b.plot([60, 60], [v1, v2], "o", ms=2.2, color=MID)
b.text(64, v1 - 2, f"Nearest provider: {v1:.1f}% within 60 min", fontsize=6.3, color=DARK, va="top")
b.text(64, v2 - 2, f"Second provider: {v2:.1f}%", fontsize=6.3, color=ACC_D, va="top")
b.set_xlim(0, 150); b.set_ylim(0, 101); b.set_xticks([0, 30, 60, 90, 120, 150])
b.set_xlabel("One-way driving time (min)"); b.set_ylabel("Residents within time (%)")
panel(b, "b", dx=-0.16, dy=1.02)
fig.subplots_adjust(left=0.24, right=0.99, bottom=0.17, top=0.93)
fig.savefig(FIG / "Figure_2_networks_and_second_provider.png"); plt.close(fig)

# ---- Figure 3: concentration of dependency and federal states ---------------------------
top = LO.head(25).iloc[::-1]
lab = [NAMES.get(r.city, r.city) + (" (U)" if r.university else "") for r in top.itertuples()]
yy = np.arange(len(top))
x0v, x1v = top.sole_provider_pop60.values / 1e6, top.sole_provider_pop60_if_5_uni_added.values / 1e6
st = ST.assign(lack=ST.pct_none60 + ST.pct_one60).sort_values("lack")
srows = [{"none": r.pct_none60, "one": r.pct_one60, "ge2": 100 - r.pct_none60 - r.pct_one60} for r in st.itertuples()]
slab = [s.replace("Mecklenburg-Western Pomerania", "Mecklenburg-W. Pomerania").replace("North Rhine-Westphalia", "N. Rhine-Westphalia")
        + f" ({n})" for s, n in zip(st.index, st.certified_sites)]
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 4.0), gridspec_kw={"width_ratios": [1, 1.05], "wspace": 0.62})
for yi, (p0, p1) in enumerate(zip(x0v, x1v)):
    if abs(p0 - p1) > 1e-6:
        a.plot([p1, p0], [yi, yi], color=LIGHT, lw=0.7, zorder=1)
chg = np.abs(x0v - x1v) > 1e-6
a.plot(x0v, yy, "o", ms=3.0, color=DARK, zorder=3)
a.plot(x1v[chg], yy[chg], "o", ms=3.0, mfc="white", mec=ACC, mew=0.8, zorder=3)
a.set_yticks(yy); a.set_yticklabels(lab); a.tick_params(axis="y", length=0)
a.spines["left"].set_visible(False)
a.set_xlim(-0.05, 2.0); a.set_xticks([0, 0.5, 1, 1.5, 2])
a.set_xlabel("Sole-provider population (million residents)")
panel(a, "a", dx=-0.55, dy=1.0)
yb = stacked(b, slab[::-1], srows[::-1], thr=6)
r0 = max(srows, key=lambda r: min(r["none"], r["one"], r["ge2"]))   # a row with all three states visible
for txt, xc in (("None", r0["none"] / 2), ("One", r0["none"] + r0["one"] / 2),
                ("Two or more", r0["none"] + r0["one"] + r0["ge2"] / 2)):
    b.text(xc, yb[0] + 0.55, txt, ha="center", va="bottom", fontsize=6.5, color=DARK)
b.set_xlabel("Residents by number of certified providers within 60 min (%)")
panel(b, "b", dx=-0.62, dy=1.0)
fig.subplots_adjust(left=0.16, right=0.99, bottom=0.11, top=0.96)
fig.savefig(FIG / "Figure_3_dependency_by_centre_and_state.png"); plt.close(fig)
print("figures written to", FIG)
