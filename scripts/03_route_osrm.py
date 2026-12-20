"""Road travel times (OSRM car profile, free flow) from grid-cell centroids to sites.

Stage 1: each cell to its K_NEAREST straight-line nearest sites.
Stage 2: cells for which an unrouted site could be within 60 min (lower bound at
         VMAX_KMH from the (K+1)th straight-line distance) to all sites.
Stage 3: for each restricted network, cells whose nearest routed site is not
         provably the nearest, to their 8 nearest sites of that network.
Responses are cached in data/cache/ so the script can be resumed. The routed
matrix used in the paper is provided as data/derived/travel_times.npz; running
this script again against the public OSRM service may give marginally different
times because the OpenStreetMap data behind it change.
"""
import time
import urllib.parse
import numpy as np
import pandas as pd
import polyline
import requests
from pyproj import Transformer
from scipy.spatial import cKDTree
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from common import DER, CACHE, K_NEAREST, VMAX_KMH, OSRM_URL, USER_AGENT

INF = np.float32(1e6)
MAX_ELEMENTS, MAX_COORDS = 9800, 600   # demo-server table and URL limits

g = pd.read_csv(DER / "grid.csv.gz", usecols=["x_mp_1km", "y_mp_1km", "lon", "lat"])
d = pd.read_csv(DER / "destinations.csv")
N, ND = len(g), len(d)
DX = np.c_[Transformer.from_crs(4326, 3035, always_xy=True).transform(d.lon.values, d.lat.values)]
GX = np.c_[g.x_mp_1km.values, g.y_mp_1km.values]
sess = requests.Session()
sess.headers["User-Agent"] = USER_AGENT


def table(cells, dests):
    coords = [(g.lat.values[i], g.lon.values[i]) for i in cells] + \
             [(d.lat.values[j], d.lon.values[j]) for j in dests]
    enc = urllib.parse.quote(polyline.encode(coords, 6), safe="")
    nc = len(cells)
    url = (f"{OSRM_URL}polyline6({enc})?sources=" + ";".join(map(str, range(nc))) +
           "&destinations=" + ";".join(map(str, range(nc, nc + len(dests)))) +
           "&annotations=duration,distance")
    for attempt in range(6):
        try:
            r = sess.get(url, timeout=120)
            if r.status_code == 200 and r.json().get("code") == "Ok":
                j = r.json()
                dur = np.array([[np.nan if v is None else v for v in row] for row in j["durations"]], np.float32) / 60
                dis = np.array([[np.nan if v is None else v for v in row] for row in j["distances"]], np.float32) / 1000
                snap = np.array([s.get("distance", np.nan) for s in j["sources"]], np.float32)
                return dur, dis, snap
        except requests.RequestException:
            pass
        time.sleep(5 * (attempt + 1))
    raise RuntimeError("OSRM request failed")


def batches(cells, targets):
    """Group spatially ordered cells so that each request stays within limits."""
    order = np.lexsort((GX[cells, 1], GX[cells, 0]))
    cur, cs = [], set()
    for o in order:
        s = cs | set(targets[o])
        if cur and ((len(cur) + 1) * len(s) > MAX_ELEMENTS or len(cur) + len(s) > MAX_COORDS):
            yield cells[cur], sorted(cs)
            cur, cs = [o], set(targets[o])
        else:
            cur.append(o)
            cs = s
    if cur:
        yield cells[cur], sorted(cs)


def run(tag, cells, targets, TF, DF, SNAP=None):
    for b, (bc, bd) in enumerate(batches(cells, targets)):
        f = CACHE / f"{tag}_{b:05d}.npz"
        if f.exists():
            z = np.load(f)
            assert np.array_equal(z["cells"], bc)
            dur, dis, snap = z["dur"], z["dis"], z["snap"]
        else:
            dur, dis, snap = table(bc, bd)
            np.savez(f, cells=bc, dests=np.array(bd), dur=dur, dis=dis, snap=snap)
            time.sleep(0.4)
        TF[np.ix_(bc, bd)] = dur
        DF[np.ix_(bc, bd)] = dis
        if SNAP is not None:
            SNAP[bc] = snap


TF = np.full((N, ND), INF, np.float32)
DF = np.full((N, ND), np.nan, np.float32)
SNAP = np.full(N, np.nan, np.float32)
kd, ki = cKDTree(DX).query(GX, k=K_NEAREST + 1)
run("s1", np.arange(N), ki[:, :K_NEAREST], TF, DF, SNAP)

LB = (kd[:, K_NEAREST] / 1000) / (VMAX_KMH / 60)
sel = np.where(LB < 60)[0]
run("s2", sel, np.tile(np.arange(ND), (len(sel), 1)), TF, DF)
LBc = LB.copy()
LBc[sel] = np.inf

grp, uni = d.group.values, d.university.values.astype(bool)
networks = {
    "university_certified": (grp == "certified") & uni,
    "university_all": ((grp == "certified") & uni) | (grp == "uni_uncertified"),
    "nonuniversity_certified": (grp == "certified") & ~uni,
    "certified": grp == "certified",
    "certified_plus_uncert_uni": np.isin(grp, ["certified", "uni_uncertified"]),
}
for name, m in networks.items():
    idx = np.where(m)[0]
    t1 = np.where(m[None, :], TF, INF).min(1)
    need = np.where(t1 > LBc)[0]
    if len(need):
        _, ii = cKDTree(DX[idx]).query(GX[need], k=min(8, len(idx)))
        run(f"s3_{name}", need, idx[ii], TF, DF)

np.savez_compressed(DER / "travel_times.npz", TF=TF, SNAP=SNAP, LBc=LBc,
                    knn_idx=ki.astype(np.int16), knn_dist=kd.astype(np.float32),
                    site_id=np.array(list(d.site_id), dtype="U16"))
print("routed; cells", N, "sites", ND, "fully routed cells", len(sel))
