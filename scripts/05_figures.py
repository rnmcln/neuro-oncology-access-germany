"""Figures 1-3 (plain matplotlib)."""
import json
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from pyproj import Transformer
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from common import DER, TAB, FIG

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "savefig.dpi": 600,
                     "savefig.bbox": "tight", "pdf.fonttype": 42})
INF = 1e6
g = pd.read_csv(DER / "grid_cell_results.csv.gz")
grid = pd.read_csv(DER / "grid.csv.gz", usecols=["x_mp_1km", "y_mp_1km"])
d = pd.read_csv(DER / "destinations.csv")
lan = gpd.read_file(DER / "lan_3035.gpkg")
S = pd.read_csv(TAB / "scenario_summary.csv", index_col=0)
LO = pd.read_csv(TAB / "sole_provider_by_certificate.csv")
ST = pd.read_csv(TAB / "state_summary.csv", index_col=0)
DR = pd.read_csv(TAB / "random36_draws_seed2026.csv")
CC = pd.read_csv(TAB / "cumulative_coverage_by_minute.csv", index_col=0)
opt = json.load(open(TAB / "maxcover36.json"))["pct_gt60"]
DX = np.c_[Transformer.from_crs(4326, 3035, always_xy=True).transform(d.lon.values, d.lat.values)]

def panel(ax, s, dx=0.0, dy=0.98):
    ax.text(dx, dy, s, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")

# ---- Figure 1 --------------------------------------------------------------------
xs, ys = grid.x_mp_1km.values, grid.y_mp_1km.values
x0, y0 = xs.min(), ys.min()
W, H = int((xs.max() - x0) // 1000) + 1, int((ys.max() - y0) // 1000) + 1
ci, ri = ((xs - x0) // 1000).astype(int), ((ys - y0) // 1000).astype(int)
def raster(v):
    R = np.full((H, W), np.nan); R[ri, ci] = v; return R
ext = (x0 - 500, x0 + W * 1000 - 500, y0 - 500, y0 + H * 1000 - 500)
tb = np.digitize(g.t1_certified_min.values, [30, 45, 60, 90])
nb = np.minimum(g.n_certificates_within60.values, 3)
cert, unc = d[d.group == "certified"], d[d.group == "uni_uncertified"]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.9))
for ax, R, cols, lab, ticks in [
        (axs[0], raster(tb), ["#D8DEE9", "#AEB6C3", "#7B8494", "#D08770", "#9C4F3E"],
         "Driving time to nearest certified centre (min)", ["≤30", "30–45", "45–60", "60–90", ">90"]),
        (axs[1], raster(nb), ["#D08770", "#3B4252", "#8F99A8", "#D8DEE9"],
         "Certified centres within 60 min", ["0", "1", "2", "≥3"])]:
    im = ax.imshow(R, origin="lower", extent=ext, cmap=ListedColormap(cols),
                   norm=BoundaryNorm(np.arange(len(cols) + 1) - 0.5, len(cols)), interpolation="nearest")
    lan.boundary.plot(ax=ax, color="#2E3440", linewidth=0.35)
    u = cert.university.values.astype(bool)
    ax.plot(DX[cert.index[u], 0], DX[cert.index[u], 1], "o", ms=2.8, mfc="#2E3440", mec="white", mew=0.3, ls="none")
    ax.plot(DX[cert.index[~u], 0], DX[cert.index[~u], 1], "o", ms=2.8, mfc="white", mec="#2E3440", mew=0.6, ls="none")
    ax.plot(DX[unc.index, 0], DX[unc.index, 1], "x", ms=3.4, mec="#2E3440", mew=0.9, ls="none")
    ax.set_aspect("equal"); ax.set_axis_off(); ax.set_xlim(ext[:2]); ax.set_ylim(ext[2:])
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.035, pad=0.01, ticks=range(len(cols)))
    cb.ax.set_xticklabels(ticks); cb.outline.set_linewidth(0.3); cb.ax.tick_params(length=0, labelsize=6.5)
    cb.set_label(lab, fontsize=7)
panel(axs[0], "a"); panel(axs[1], "b")
fig.subplots_adjust(wspace=0.04, left=0.01, right=0.99, top=0.99, bottom=0.06)
fig.savefig(FIG / "Figure_1_maps.png"); plt.close(fig)

# ---- Figure 2 --------------------------------------------------------------------
top = LO.head(20).iloc[::-1]
names = {"Bremen": "Bremen-Mitte", "Hamburg": "Hamburg-Heidberg", "Günzburg": "Ulm (Günzburg)",
         "Freiburg im Breisgau": "Freiburg", "Villingen-Schwenningen": "Villingen-Schw."}
lab = [names.get(r.city, r.city) + (" (U)" if r.university else "") for r in top.itertuples()]
y = np.arange(len(top))
chg = (top.sole_provider_pop60 - top.sole_provider_pop60_if_5_uni_added).abs().values > 0
st = ST.sort_values("pct_gt60"); yy = np.arange(len(st))
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.7), gridspec_kw={"wspace": 0.75})
for yi, (a0, a1) in enumerate(zip(top.sole_provider_pop60 / 1e6, top.sole_provider_pop60_if_5_uni_added / 1e6)):
    if abs(a0 - a1) > 1e-6: a.plot([a1, a0], [yi, yi], color="#AEB6C3", lw=0.8, zorder=1)
a.plot(top.sole_provider_pop60 / 1e6, y, "o", ms=3.2, color="#2E3440", zorder=3)
a.plot((top.sole_provider_pop60_if_5_uni_added / 1e6).values[chg], y[chg], "o", ms=3.2, mfc="white", mec="#BF616A", mew=0.8, zorder=3)
a.set_yticks(y); a.set_yticklabels(lab); a.tick_params(axis="y", length=0)
a.set_xlabel("Residents for whom the centre is the only\ncertified centre within 60 min (million)")
a.set_xlim(-0.05, 2.0); a.set_xticks([0, 0.5, 1, 1.5, 2])
a.text(1.98, 1.0, "Filled: current network\nOpen: with 5 uncertified\nuniversity departments", fontsize=6.5, ha="right", va="bottom", color="#4C566A")
panel(a, "a", dx=-0.5)
for yi, (p0, p1) in enumerate(zip(st.pct_gt60, st.pct_gt60_university_only)): b.plot([p0, p1], [yi, yi], color="#D8DEE9", lw=0.8, zorder=1)
b.plot(st.pct_gt60, yy, "o", ms=3.2, color="#2E3440", zorder=3)
b.plot(st.pct_gt60_university_only, yy, "o", ms=3.2, mfc="white", mec="#BF616A", mew=0.8, zorder=3)
b.set_yticks(yy); b.set_yticklabels([f"{s} ({n})" for s, n in zip(
    st.index.str.replace("Mecklenburg-Western Pomerania", "Mecklenburg-W. Pomerania").str.replace("North Rhine-Westphalia", "N. Rhine-Westphalia"),
    st.certified_sites)]); b.tick_params(axis="y", length=0)
b.set_xlabel("Residents >60 min from nearest site (%)"); b.set_xlim(-2, 102); b.set_xticks([0, 25, 50, 75, 100])
b.text(100, 9.6, "Filled: certified network\nOpen: certified university\nsites only", fontsize=6.5, ha="right", va="bottom", color="#4C566A")
panel(b, "b", dx=-0.62)
fig.subplots_adjust(left=0.15, right=0.99, bottom=0.17, top=0.97)
fig.savefig(FIG / "Figure_2_dependency_and_states.png"); plt.close(fig)

# ---- Figure 3 --------------------------------------------------------------------
sty = {"certified_plus_uncert_uni": ("#8F99A8", "--", "Certified + 5 uncertified univ. (72)", 47),
       "certified": ("#2E3440", "-", "Certified network (67)", 38),
       "university_all": ("#8F99A8", ":", "All university departments (41)", 29),
       "university_certified": ("#BF616A", "-", "Certified university sites (36)", 20)}
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.45, 1]})
a.axvline(60, color="#D8DEE9", lw=0.6, zorder=0)
for k, (c, ls, lab, yt) in sty.items():
    a.plot(CC.index, CC[k], color=c, ls=ls, lw=0.9)
    a.plot([60], [CC[k].loc[60]], "o", ms=2.2, color=c)
    a.annotate(f"{lab}: {CC[k].loc[60]:.1f}%", xy=(60, CC[k].loc[60]), xytext=(64, yt), fontsize=6.5,
               color=c if c != "#8F99A8" else "#5E6878", va="center",
               arrowprops=dict(arrowstyle="-", lw=0.35, color="#AEB6C3", shrinkA=1, shrinkB=1.5, relpos=(0, 0.5)))
a.set_xlim(0, 120); a.set_ylim(0, 101); a.set_xticks([0, 30, 45, 60, 90, 120])
a.set_xlabel("One-way driving time (min)"); a.set_ylabel("Population within time (%)")
panel(a, "a", dx=-0.1)
yj = np.random.default_rng(1).uniform(-0.3, 0.3, len(DR))
b.scatter(DR.pct_gt60, yj, s=2, color="#AEB6C3", lw=0, alpha=0.6)
b.plot([DR.pct_gt60.median()] * 2, [-0.38, 0.38], color="#4C566A", lw=1.2)
vu, vc = S.loc["university_certified", "pct_gt60"], S.loc["certified", "pct_gt60"]
for v, c, txt, y0_ in [(vc, "#2E3440", f"All 67\nsites: {vc:.1f}%", 0.8), (opt, "#5E6878", f"Best 36\nsites: {opt:.1f}%", -1.0),
                       (vu, "#BF616A", f"Certified university\nsites only: {vu:.1f}%", 0.8)]:
    b.plot([v, v], [-0.5, 0.75], color=c, lw=0.9, ls="--" if c == "#5E6878" else "-")
    b.text(v, y0_, txt, color=c if c != "#BF616A" else "#A3474F", fontsize=6.5, ha="center", va="bottom" if y0_ > 0 else "top")
b.text(DR.pct_gt60.median() + 1.2, -0.62, f"Random 36-site\nsubsets (n = 2,000),\nmedian {DR.pct_gt60.median():.1f}%", color="#4C566A", fontsize=6.5, va="top")
b.set_ylim(-1.45, 1.3); b.set_yticks([]); b.spines["left"].set_visible(False)
b.set_xlim(6, 41); b.set_xticks([10, 20, 30, 40]); b.set_xlabel("Population >60 min from nearest site (%)")
panel(b, "b", dx=-0.04)
fig.subplots_adjust(wspace=0.14, left=0.08, right=0.98, bottom=0.17, top=0.95)
fig.savefig(FIG / "Figure_3_coverage_networks.png"); plt.close(fig)
print("figures written to", FIG)
