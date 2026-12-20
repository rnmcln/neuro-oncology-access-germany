"""Scenario metrics, certificate-level single-site dependency, sole-provider
populations, random and maximal-coverage 36-site benchmarks, state and district
summaries. Reads data/derived/{grid.csv.gz,destinations.csv,travel_times.npz}."""
import json
import numpy as np
import pandas as pd
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from common import DER, TAB, SEED, N_RANDOM_DRAWS

INF = np.float32(1e6)
g = pd.read_csv(DER / "grid.csv.gz", dtype={"krs_ags": str, "land_code": str})
d = pd.read_csv(DER / "destinations.csv")
z = np.load(DER / "travel_times.npz", allow_pickle=False)
TF = z["TF"]
assert list(z["site_id"]) == list(d.site_id), "travel-time columns must match destinations.csv"
N, ND = TF.shape
pop = g.Einwohner.values.astype(float)
ec20, ecall, ec70 = g.exp_cases_20plus.values, g.exp_cases.values, g.exp_cases_70plus.values
grp, uni, sid = d.group.values, d.university.values.astype(bool), d.site_id.values
prov = d.site_id.str.replace(r"-\d-O$", "-O", regex=True).values   # certificate id (Charité: 2 campuses)

NET = {
    "certified": grp == "certified",
    "certified_transit": np.isin(grp, ["certified", "transit"]),
    "certified_crossborder": np.isin(grp, ["certified", "crossborder"]),
    "certified_plus_uncert_uni": np.isin(grp, ["certified", "uni_uncertified"]),
    "university_certified": (grp == "certified") & uni,
    "university_all": ((grp == "certified") & uni) | (grp == "uni_uncertified"),
    "nonuniversity_certified": (grp == "certified") & ~uni,
    "university_certified_plus_Fulda": ((grp == "certified") & uni) | (sid == "NOZ-M-076-O"),
    "university_certified_minus_Minden": (grp == "certified") & uni & (sid != "NOZ-M-148-O"),
}


def wq(x, w, q):
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    return float(np.interp(q * cw[-1], cw, x[o]))


def n_certificates(m, X, th):
    cols = np.where(m)[0]
    codes, uniq = pd.factorize(prov[cols])
    M = np.zeros((N, len(uniq)), bool)
    for k, c in enumerate(cols):
        M[:, codes[k]] |= X[:, c] <= th
    return M.sum(1)


def evaluate(name, m, T=TF):
    X = np.where(m[None, :], T, INF)
    s = np.partition(X, 1, axis=1)[:, :2]
    s.sort(1)
    t1, t2 = s[:, 0], s[:, 1]
    r = {"scenario": name, "n_sites": int(m.sum()), "n_certificates": len(set(prov[m])),
         "mean_min": np.average(t1, weights=pop), "median_min": wq(t1, pop, .5),
         "p75_min": wq(t1, pop, .75), "p90_min": wq(t1, pop, .9)}
    for th in [30, 40, 45, 60, 90]:
        r[f"pop_gt{th}"] = pop[t1 > th].sum()
        r[f"pct_gt{th}"] = 100 * pop[t1 > th].sum() / pop.sum()
        r[f"cases20_gt{th}"] = ec20[t1 > th].sum()
        r[f"casesall_gt{th}"] = ecall[t1 > th].sum()
    nn = {}
    for th in [45, 60, 90]:
        n = n_certificates(m, X, th)
        nn[th] = n
        r[f"pop_single{th}"] = pop[n == 1].sum()
        r[f"pct_single{th}"] = 100 * pop[n == 1].sum() / pop.sum()
        r[f"cases20_single{th}"] = ec20[n == 1].sum()
        r[f"pct_ge2_{th}"] = 100 * pop[n >= 2].sum() / pop.sum()
    return r, t1, t2, nn, X


rows, RT = [], {}
for k, m in NET.items():
    r, t1, t2, nn, _ = evaluate(k, m)
    rows.append(r)
    RT[k] = (t1, t2, nn)
for f in (1.2, 0.9):
    rows.append(evaluate(f"certified_times_x{f}", NET["certified"], TF * f)[0])
S = pd.DataFrame(rows).set_index("scenario")
S.to_csv(TAB / "scenario_summary.csv")

# ---- certificate-level sole-provider populations ----------------------------
m0 = NET["certified"]
_, t1, t2, nn0, X = evaluate("certified", m0)
n60 = nn0[60]
near = X.argmin(1)
m1 = NET["certified_plus_uncert_uni"]
Xb = np.where(m1[None, :], TF, INF)
n60b = n_certificates(m1, Xb, 60)
xy = np.c_[g.x_mp_1km, g.y_mp_1km]
from pyproj import Transformer
DX = np.c_[Transformer.from_crs(4326, 3035, always_xy=True).transform(d.lon.values, d.lat.values)]
unc = np.where(grp == "uni_uncertified")[0]
L = []
for p in sorted(set(prov[m0])):
    cols = np.where(m0 & (prov == p))[0]
    mj = m0.copy(); mj[cols] = False
    Xj = np.where(mj[None, :], TF, INF)
    tj, alt = Xj.min(1), Xj.argmin(1)
    cat = np.isin(near, cols)
    sole = (n60 == 1) & (X[:, cols] <= 60).any(1)
    assert np.isclose(pop[(tj > 60) & (t1 <= 60)].sum(), pop[sole].sum())
    soleb = (n60b == 1) & (Xb[:, cols] <= 60).any(1)
    if pop[sole].sum() > 0:
        a = pd.Series(pop[sole]).groupby(alt[sole]).sum().idxmax()
        alt_name, alt_time = d.city[a], np.average(tj[sole], weights=pop[sole])
    else:
        alt_name, alt_time = "", np.nan
    j = cols[0]
    near_unc = [f"{d.city[u]} ({np.hypot(*(DX[j] - DX[u])) / 1000:.0f} km)" for u in unc
                if np.hypot(*(DX[j] - DX[u])) < 60000]
    L.append({"certificate": p, "site_ids": ";".join(sid[cols]),
              "name": d.name[j] if len(cols) == 1 else "Charité – Universitätsmedizin Berlin (2 campuses)",
              "city": d.city[j], "state": d.state[j], "university": bool(uni[j]),
              "catchment_pop": pop[cat].sum(), "catchment_cases20": ec20[cat].sum(),
              "sole_provider_pop60": pop[sole].sum(), "sole_provider_cases20": ec20[sole].sum(),
              "sole_mean_time_to_alternative_min": alt_time, "main_alternative": alt_name,
              "catchment_mean_increase_min": np.average(tj[cat] - t1[cat], weights=pop[cat]) if pop[cat].sum() else np.nan,
              "sole_provider_pop60_if_5_uni_added": pop[soleb].sum(),
              "uncertified_university_within_60km": "; ".join(near_unc)})
LO = pd.DataFrame(L).sort_values("sole_provider_pop60", ascending=False)
LO.to_csv(TAB / "sole_provider_by_certificate.csv", index=False)

# ---- each uncertified university department added alone ----------------------
MU = []
for j in unc:
    mm = m0.copy(); mm[j] = True
    tt = np.where(mm[None, :], TF, INF)
    a, n = tt.min(1), n_certificates(mm, tt, 60)
    MU.append({"site_id": sid[j], "city": d.city[j],
               "reduction_pop_gt60": pop[t1 > 60].sum() - pop[a > 60].sum(),
               "reduction_cases20_gt60": ec20[t1 > 60].sum() - ec20[a > 60].sum(),
               "change_pop_single60": pop[n == 1].sum() - pop[n60 == 1].sum(),
               "newly_two_or_more": pop[(n >= 2) & (n60 == 1)].sum()})
pd.DataFrame(MU).to_csv(TAB / "uncertified_university_marginal.csv", index=False)

# ---- 36-site benchmarks --------------------------------------------------------
rng = np.random.default_rng(SEED)
cidx = np.where(m0)[0]
draws = []
for _ in range(N_RANDOM_DRAWS):
    mm = np.zeros(ND, bool)
    mm[rng.choice(cidx, 36, replace=False)] = True
    tt = np.where(mm[None, :], TF, INF).min(1)
    draws.append((100 * pop[tt > 60].sum() / pop.sum(), ec20[tt > 60].sum(), int(mm[uni].sum())))
DR = pd.DataFrame(draws, columns=["pct_gt60", "cases20_gt60", "n_university_in_draw"])
DR.to_csv(TAB / "random36_draws_seed2026.csv", index=False)

cov = TF[:, cidx] <= 60
def coverage(sel): return pop[cov[:, sel].any(1)].sum()
sel, covered = [], np.zeros(N, bool)
for _ in range(36):
    gains = [pop[cov[:, k] & ~covered].sum() if k not in sel else -1 for k in range(len(cidx))]
    k = int(np.argmax(gains)); sel.append(k); covered |= cov[:, k]
best, improved = coverage(sel), True
while improved:
    improved = False
    for i in range(len(sel)):
        for k in range(len(cidx)):
            if k in sel: continue
            s2 = sel.copy(); s2[i] = k
            c2 = coverage(s2)
            if c2 > best + 1:
                best, sel, improved = c2, s2, True
opt = {"pct_gt60": 100 * (1 - best / pop.sum()), "sites": sid[cidx[sel]].tolist(),
       "n_university": int(uni[cidx[sel]].sum())}
json.dump(opt, open(TAB / "maxcover36.json", "w"), indent=1)

# ---- states, districts, independent cities --------------------------------------
tu = RT["university_certified"][0]
G = pd.DataFrame({"land": g.land, "krs": g.krs_ags, "krs_name": g.krs_name, "krs_type": g.krs_type,
                  "pop": pop, "cases": ec20, "t1": t1, "gt60": t1 > 60, "single": n60 == 1, "tu_gt60": tu > 60})
def agg(df):
    p = df["pop"]
    return pd.Series({"population": p.sum(), "expected_cases20": df.cases.sum(),
                      "median_min": wq(df.t1.values, p.values, .5),
                      "pct_gt60": 100 * p[df.gt60].sum() / p.sum(), "pop_gt60": p[df.gt60].sum(),
                      "cases20_gt60": df.cases[df.gt60].sum(),
                      "pct_single60": 100 * p[df.single].sum() / p.sum(),
                      "pct_gt60_university_only": 100 * p[df.tu_gt60].sum() / p.sum()})
ST = G.groupby("land").apply(agg, include_groups=False).sort_values("pct_gt60", ascending=False)
DE = {"Schleswig-Holstein": "Schleswig-Holstein", "Hamburg": "Hamburg", "Niedersachsen": "Lower Saxony",
      "Bremen": "Bremen", "Nordrhein-Westfalen": "North Rhine-Westphalia", "Hessen": "Hesse",
      "Rheinland-Pfalz": "Rhineland-Palatinate", "Baden-Württemberg": "Baden-Württemberg", "Bayern": "Bavaria",
      "Saarland": "Saarland", "Berlin": "Berlin", "Brandenburg": "Brandenburg",
      "Mecklenburg-Vorpommern": "Mecklenburg-Western Pomerania", "Sachsen": "Saxony",
      "Sachsen-Anhalt": "Saxony-Anhalt", "Thüringen": "Thuringia"}
ns = d[d.group == "certified"].groupby("state").size()
ST["certified_sites"] = ST.index.map({DE[k]: v for k, v in ns.items()}).fillna(0).astype(int)
ST.to_csv(TAB / "state_summary.csv")
KR = G.groupby(["krs", "krs_name", "land", "krs_type"]).apply(agg, include_groups=False).reset_index() \
      .sort_values("cases20_gt60", ascending=False)
KR.to_csv(TAB / "district_summary_401.csv", index=False)
TY = G.assign(city=G.krs_type.isin(["Kreisfreie Stadt", "Stadtkreis"])).groupby("city").apply(agg, include_groups=False)
TY.to_csv(TAB / "city_vs_district_summary.csv")

grid_t = np.arange(0, 121)
def cumcov(t):
    o = np.argsort(t)
    return np.interp(grid_t, t[o], np.cumsum(pop[o]) / pop.sum(), left=0) * 100
pd.DataFrame({k: cumcov(RT[k][0]) for k in ["certified_plus_uncert_uni", "certified", "university_all",
                                             "university_certified"]}, index=grid_t) \
  .rename_axis("minutes").to_csv(TAB / "cumulative_coverage_by_minute.csv")

pd.DataFrame({"GITTER_ID_1km": g.GITTER_ID_1km, "population": pop.astype(int),
              "expected_cases_C70_C72_age20plus": ec20.round(5), "expected_cases_C70_C72_all_ages": ecall.round(5),
              "krs_ags": g.krs_ags, "land": g.land, "t1_certified_min": t1.round(2),
              "nearest_certified_site": sid[near], "t2_certified_min": np.minimum(t2, 999).round(2),
              "n_certificates_within60": n60,
              "t1_certified_plus_uncert_uni_min": RT["certified_plus_uncert_uni"][0].round(2),
              "t1_university_certified_min": tu.round(2),
              "t1_university_all_min": RT["university_all"][0].round(2)}
             ).to_csv(DER / "grid_cell_results.csv.gz", index=False,
                     compression={"method": "gzip", "mtime": 0})

key = {"pop_total": pop.sum(), "cases20_total": ec20.sum(), "casesall_total": ecall.sum(),
       "cases70_total": ec70.sum(), "cases70_gt60": ec70[t1 > 60].sum(),
       "random36_median": DR.pct_gt60.median(), "random36_p025": DR.pct_gt60.quantile(.025),
       "random36_p975": DR.pct_gt60.quantile(.975),
       "random36_share_worse_than_university": float((DR.pct_gt60 > S.loc["university_certified", "pct_gt60"]).mean()),
       "maxcover36_pct_gt60": opt["pct_gt60"], "maxcover36_n_university": opt["n_university"],
       "certs_sole_gt1M": int((LO.sole_provider_pop60 > 1e6).sum()),
       "certs_sole_gt500k": int((LO.sole_provider_pop60 > 5e5).sum()),
       "top10_share_sole": float(LO.sole_provider_pop60.head(10).sum() / LO.sole_provider_pop60.sum()),
       "snap_median_m": float(np.nanmedian(z["SNAP"])), "snap_p99_m": float(np.nanpercentile(z["SNAP"], 99)),
       "districts_gt50pct": int((KR.pct_gt60 > 50).sum())}
json.dump({k: float(v) for k, v in key.items()}, open(TAB / "key_numbers.json", "w"), indent=1)
print(S[["n_sites", "median_min", "pct_gt40", "pct_gt60", "cases20_gt60", "pct_single60"]].round(2).to_string())
print(json.dumps({k: round(float(v), 3) for k, v in key.items()}, indent=1))
