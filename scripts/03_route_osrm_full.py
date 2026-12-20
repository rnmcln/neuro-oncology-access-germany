"""Complete origin-destination matrix of road travel times (OSRM car profile, free flow).

Every populated 1-km grid cell is routed to every destination site, so that all
reported endpoints (any threshold, second-nearest times, rescaled times) are
computed from routed times without pruning. Requests to the public OSRM demo
server are grouped into spatially ordered batches of cells within the server's
table limits; responses are cached in data/cache_full/ so that the script can be
resumed. Running it again later may give marginally different times because the
OpenStreetMap data behind the server change.
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
import requests
from common import DER, ROOT, OSRM_URL, USER_AGENT

CACHE = ROOT / "data" / "cache_full"
CACHE.mkdir(parents=True, exist_ok=True)
MAX_ELEMENTS = 9800

g = pd.read_csv(DER / "grid.csv.gz", usecols=["GITTER_ID_1km", "x_mp_1km", "y_mp_1km", "lon", "lat"])
d = pd.read_csv(DER / "destinations.csv")
N, ND = len(g), len(d)
BATCH = MAX_ELEMENTS // ND
order = np.lexsort((g.y_mp_1km.values // 20000, g.x_mp_1km.values // 20000))  # 20-km tiles
sess = requests.Session()
sess.headers["User-Agent"] = USER_AGENT
dest_coords = list(zip(d.lat.values, d.lon.values))


def table(cells):
    coords = [(g.lat.values[i], g.lon.values[i]) for i in cells] + dest_coords
    nc = len(cells)
    query = ("?sources=" + ";".join(map(str, range(nc))) +
             "&destinations=" + ";".join(map(str, range(nc, nc + ND))) + "&annotations=duration,distance")
    # plain coordinates: some polyline strings are rejected by the server's query parser
    url = OSRM_URL + ";".join(f"{lon:.6f},{lat:.6f}" for lat, lon in coords) + query
    for attempt in range(8):
        try:
            r = sess.get(url, timeout=180)
            if r.status_code == 200 and r.json().get("code") == "Ok":
                j = r.json()
                dur = np.array([[np.nan if v is None else v for v in row] for row in j["durations"]], np.float32) / 60
                dis = np.array([[np.nan if v is None else v for v in row] for row in j["distances"]], np.float32) / 1000
                snap = np.array([s.get("distance", np.nan) for s in j["sources"]], np.float32)
                dsnap = np.array([s.get("distance", np.nan) for s in j["destinations"]], np.float32)
                return dur, dis, snap, dsnap
        except (requests.RequestException, ValueError):
            pass
        time.sleep(10 * (attempt + 1))
    raise RuntimeError("OSRM request failed")


if __name__ == "__main__":
    nb = int(np.ceil(N / BATCH))
    lim = int(sys.argv[1]) if len(sys.argv) > 1 else nb
    t0 = time.time()
    for b in range(min(nb, lim)):
        f = CACHE / f"full_{b:05d}.npz"
        if f.exists():
            continue
        cells = order[b * BATCH:(b + 1) * BATCH]
        dur, dis, snap, dsnap = table(cells)
        np.savez(f, cells=cells, dur=dur, dis=dis, snap=snap, dsnap=dsnap)
        time.sleep(0.3)
        if b % 50 == 0:
            print(b, nb, round(time.time() - t0), flush=True)
    files = sorted(CACHE.glob("full_*.npz"))
    if len(files) == nb:
        TF = np.full((N, ND), np.nan, np.float32)
        SNAP = np.full(N, np.nan, np.float32)
        for f in files:
            z = np.load(f)
            TF[z["cells"]] = z["dur"]
            SNAP[z["cells"]] = z["snap"]
            DSNAP = z["dsnap"]
        np.savez_compressed(DER / "travel_times_full.npz", TF=TF, SNAP=SNAP, DSNAP=DSNAP,
                            site_id=np.array(list(d.site_id), dtype="U16"),
                            grid_id=np.array(list(g.GITTER_ID_1km), dtype="U40"))
        print("complete matrix", TF.shape, "missing", int(np.isnan(TF).sum()))
