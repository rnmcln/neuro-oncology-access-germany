"""Accessibility, provider dependency and network scenarios from the complete
origin-destination matrix.

Reads data/derived/{grid.csv.gz,destinations.csv,travel_times_full.npz}.
Providers are certificates (the Charité certificate covers two campuses);
each uncertified, transit or cross-border site is its own provider.
Writes the tables in outputs/tables/ and data/derived/grid_cell_results.csv.gz.
"""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy import sparse
from common import DER, TAB, SEED, N_RANDOM_DRAWS

TH = 60
g = pd.read_csv(DER / "grid.csv.gz", dtype={"krs_ags": str, "land_code": str})
d = pd.read_csv(DER / "destinations.csv")
z = np.load(DER / "travel_times_full.npz", allow_pickle=False)
TF = z["TF"].astype(np.float32)
# matrix identity and validity checks
assert TF.shape == (len(g), len(d)), "matrix dimensions must match grid and destinations"
assert list(z["site_id"]) == list(d.site_id), "travel-time columns must match destinations.csv"
assert np.array_equal(z["grid_id"], g.GITTER_ID_1km.values.astype(str)), "travel-time rows must match grid.csv.gz"
assert g.GITTER_ID_1km.is_unique, "grid identifiers must be unique"
assert np.isfinite(TF).all() and (TF >= 0).all(), "complete, finite, non-negative matrix expected"
N, ND = TF.shape
pop = g.Einwohner.values.astype(float)
EC = {"20plus": g.exp_cases_20plus.values, "all": g.exp_cases.values,
      "20_49": g.exp_cases_20_49.values, "50_69": g.exp_cases_50_69.values, "70plus": g.exp_cases_70plus.values}
ec20 = EC["20plus"]
grp, uni, sid = d.group.values, d.university.values.astype(bool), d.site_id.values
prov = d.site_id.str.replace(r"-\d-O$", "-O", regex=True).values   # certificate id
INF = np.float32(1e6)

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


def provider_times(m, T=TF):
    """Time to each provider (minimum over its sites) for the sites in mask m."""
    cols = np.where(m)[0]
    codes, uniq = pd.factorize(prov[cols])
    P = np.full((N, len(uniq)), INF, np.float32)
    for k, c in enumerate(cols):
        P[:, codes[k]] = np.minimum(P[:, codes[k]], T[:, c])
    return P, np.asarray(uniq)


def first_second(P):
    if P.shape[1] == 1:
        return P[:, 0], np.full(N, INF, np.float32)
    s = np.partition(P, 1, axis=1)[:, :2]
    s.sort(1)
    return s[:, 0], s[:, 1]


def evaluate(name, m, T=TF):
    P, _ = provider_times(m, T)
    t1, t2 = first_second(P)
    r = {"scenario": name, "n_sites": int(m.sum()), "n_providers": P.shape[1],
         "mean_min": np.average(t1, weights=pop), "median_min": wq(t1, pop, .5),
         "p75_min": wq(t1, pop, .75), "p90_min": wq(t1, pop, .9)}
    for th in [30, 40, 45, 60, 90]:
        n = (P <= th).sum(1)
        for lab, sel in (("none", n == 0), ("one", n == 1), ("ge2", n >= 2)):
            r[f"pop_{lab}_{th}"] = pop[sel].sum()
            r[f"pct_{lab}_{th}"] = 100 * pop[sel].sum() / pop.sum()
            r[f"cases20_{lab}_{th}"] = ec20[sel].sum()
    # physical-site dependency (each campus counted separately)
    ns = (np.where(m[None, :], T, INF) <= TH).sum(1)
    r["pct_one_site60"] = 100 * pop[ns == 1].sum() / pop.sum()
    r["pop_one_site60"] = pop[ns == 1].sum()
    cov = t1 <= TH
    r["pct_one_among_covered60"] = 100 * pop[(P <= TH).sum(1) == 1].sum() / pop[cov].sum()
    add = np.minimum(t2, 999) - t1
    r["median_extra_min_if_nearest_lost"] = wq(add, pop, .5)
    r["p90_extra_min_if_nearest_lost"] = wq(add, pop, .9)
    r["median_t2_min"] = wq(np.minimum(t2, 999), pop, .5)
    return r, P, t1, t2


rows, RT = [], {}
for k, m in NET.items():
    r, P, t1, t2 = evaluate(k, m)
    rows.append(r)
    RT[k] = (P, t1, t2)
for f in (1.2, 0.9):
    rows.append(evaluate(f"certified_times_x{f}", NET["certified"], TF * np.float32(f))[0])
S = pd.DataFrame(rows).set_index("scenario")
S.to_csv(TAB / "scenario_summary.csv")

# ---- age groups -----------------------------------------------------------------
P0, t1, t2 = RT["certified"]
n0 = (P0 <= TH).sum(1)
AG = pd.DataFrame([{"age_group": k, "expected_cases": EC[k].sum(),
                    "pct_none60": 100 * EC[k][n0 == 0].sum() / EC[k].sum(),
                    "pct_one60": 100 * EC[k][n0 == 1].sum() / EC[k].sum(),
                    "pct_ge2_60": 100 * EC[k][n0 >= 2].sum() / EC[k].sum(),
                    "cases_none60": EC[k][n0 == 0].sum(), "cases_one60": EC[k][n0 == 1].sum()}
                   for k in ["20_49", "50_69", "70plus", "20plus", "all"]])
AG.to_csv(TAB / "age_groups.csv", index=False)

# ---- provider removal ----------------------------------------------------------------
m0 = NET["certified"]
_, uprov = provider_times(m0)
near = P0.argmin(1)
P1, _, _ = RT["certified_plus_uncert_uni"]
n1 = (P1 <= TH).sum(1)
_, uprov1 = provider_times(NET["certified_plus_uncert_uni"])
L = []
for k, p in enumerate(uprov):
    rest = np.delete(P0, k, axis=1)
    tj = rest.min(1)
    alt = rest.argmin(1)
    cat = near == k
    sole = (n0 == 1) & (P0[:, k] <= TH)
    assert np.isclose(pop[(tj > TH) & (t1 <= TH)].sum(), pop[sole].sum())
    k1 = list(uprov1).index(p)
    sole1 = (n1 == 1) & (P1[:, k1] <= TH)
    cols = np.where(m0 & (prov == p))[0]
    j = cols[0]
    altp = np.delete(uprov, k)
    if pop[sole].sum() > 0:
        a = pd.Series(pop[sole]).groupby(alt[sole]).sum().idxmax()
        ja = np.where(prov == altp[a])[0][0]
        alt_name, alt_time = d.city[ja], np.average(tj[sole], weights=pop[sole])
        alt_id, alt_hosp = altp[a], d.name[ja]
        alt_extra = np.average(tj[sole] - t1[sole], weights=pop[sole])
    else:
        alt_name, alt_time, alt_extra = "", np.nan, np.nan
        alt_id, alt_hosp = "", ""
    L.append({"certificate": p, "site_ids": ";".join(sid[cols]),
              "name": d.name[j] if len(cols) == 1 else "Charité – Universitätsmedizin Berlin (2 campuses)",
              "city": d.city[j], "state": d.state[j], "university": bool(uni[j]),
              "catchment_pop": pop[cat].sum(), "catchment_cases20": ec20[cat].sum(),
              "sole_provider_pop60": pop[sole].sum(), "sole_provider_cases20": ec20[sole].sum(),
              "sole_mean_time_to_alternative_min": alt_time, "sole_mean_extra_min": alt_extra,
              "main_alternative": alt_name, "main_alternative_certificate": alt_id,
              "main_alternative_hospital": alt_hosp,
              "catchment_mean_extra_min": np.average(tj[cat] - t1[cat], weights=pop[cat]) if pop[cat].sum() else np.nan,
              "person_minutes_added_million": float((pop * (tj - t1)).sum() / 1e6),
              "sole_provider_pop60_if_5_uni_added": pop[sole1].sum()})
LO = pd.DataFrame(L).sort_values("sole_provider_pop60", ascending=False)
LO.to_csv(TAB / "sole_provider_by_certificate.csv", index=False)

# ---- uncertified university departments: first versus second provider ---------------
unc = np.where(grp == "uni_uncertified")[0]
MU = []
for label, add in [(d.city[j], [j]) for j in unc] + [("all five", list(unc))]:
    mm = m0.copy(); mm[add] = True
    Pm, _ = provider_times(mm)
    nm = (Pm <= TH).sum(1)
    first, second = (n0 == 0) & (nm >= 1), (n0 == 1) & (nm >= 2)
    MU.append({"department": label, "site_ids": ";".join(sid[add]),
               "pop_first_provider": pop[first].sum(), "cases20_first_provider": ec20[first].sum(),
               "pop_second_provider": pop[second].sum(), "cases20_second_provider": ec20[second].sum(),
               "pop_one_after": pop[nm == 1].sum(), "pop_none_after": pop[nm == 0].sum(),
               "net_change_pop_one": pop[nm == 1].sum() - pop[n0 == 1].sum()})
pd.DataFrame(MU).to_csv(TAB / "uncertified_university_marginal.csv", index=False)

# ---- 36-site benchmarks ----------------------------------------------------------------
rng = np.random.default_rng(SEED)
cidx = np.where(m0)[0]
cov = TF[:, cidx] <= TH
draws = []
for _ in range(N_RANDOM_DRAWS):
    sel = rng.choice(len(cidx), 36, replace=False)
    c = cov[:, sel].any(1)
    draws.append((100 * pop[~c].sum() / pop.sum(), ec20[~c].sum(), int(uni[cidx[sel]].sum())))
DR = pd.DataFrame(draws, columns=["pct_gt60", "cases20_gt60", "n_university_in_draw"])
DR.to_csv(TAB / "random36_draws_seed2026.csv", index=False)

# exact maximal-coverage problem (mixed-integer linear programme over coverage patterns)
pat, inv = np.unique(cov, axis=0, return_inverse=True)
w = np.bincount(inv.ravel(), weights=pop)
keep = pat.any(1)
pat, w = pat[keep], w[keep]
K, Q = len(cidx), len(w)
c = np.r_[np.zeros(K), -w]
A1 = np.zeros((1, K + Q)); A1[0, :K] = 1
A2 = sparse.hstack([sparse.csr_matrix(-pat.astype(float)), sparse.identity(Q, format="csr")]).tocsr()  # y_q <= sum_{k in q} x_k
res = milp(c, constraints=[LinearConstraint(A1, 36, 36), LinearConstraint(A2, -np.inf, 0)],
           integrality=np.r_[np.ones(K), np.zeros(Q)], bounds=Bounds(0, 1),
           options={"mip_rel_gap": 0, "time_limit": 3600})
assert res.status == 0 and (getattr(res, "mip_gap", 0) or 0) <= 1e-9, "MILP not solved to optimality"
xs = np.round(res.x[:K]).astype(bool)
assert xs.sum() == 36
covered = pop[cov[:, xs].any(1)].sum()
opt = {"status": res.message, "mip_gap": float(getattr(res, "mip_gap", 0) or 0),
       "pct_gt60": 100 * (1 - covered / pop.sum()), "sites": sid[cidx[xs]].tolist(),
       "n_university": int(uni[cidx[xs]].sum()), "n_patterns": int(Q)}
json.dump(opt, open(TAB / "maxcover36.json", "w"), indent=1)
mopt = np.zeros(ND, bool); mopt[cidx[xs]] = True
S = pd.concat([S, pd.DataFrame([evaluate("maxcover36", mopt)[0]]).set_index("scenario")])
S.to_csv(TAB / "scenario_summary.csv")

# ---- states, districts, independent cities ------------------------------------------------
tu = RT["university_certified"][1]
G = pd.DataFrame({"land": g.land, "krs": g.krs_ags, "krs_name": g.krs_name, "krs_type": g.krs_type,
                  "pop": pop, "cases": ec20, "t1": t1, "none": n0 == 0, "one": n0 == 1, "tu_gt60": tu > TH})


def agg(df):
    p = df["pop"]
    return pd.Series({"population": p.sum(), "expected_cases20": df.cases.sum(),
                      "median_min": wq(df.t1.values, p.values, .5),
                      "pct_none60": 100 * p[df.none].sum() / p.sum(), "pop_none60": p[df.none].sum(),
                      "cases20_none60": df.cases[df.none].sum(),
                      "pct_one60": 100 * p[df.one].sum() / p.sum(),
                      "pct_lack_second60": 100 * p[df.none | df.one].sum() / p.sum(),
                      "pct_none60_university_only": 100 * p[df.tu_gt60].sum() / p.sum()})


ST = G.groupby("land").apply(agg, include_groups=False).sort_values("pct_none60", ascending=False)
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
      .sort_values("cases20_none60", ascending=False)
KR.to_csv(TAB / "district_summary_401.csv", index=False)
TY = G.assign(city=G.krs_type.isin(["Kreisfreie Stadt", "Stadtkreis"])).groupby("city").apply(agg, include_groups=False)
TY.to_csv(TAB / "city_vs_district_summary.csv")

# ---- cumulative distributions --------------------------------------------------------------
grid_t = np.arange(0, 151)


def cumcov(t):
    o = np.argsort(t)
    return np.interp(grid_t, t[o], np.cumsum(pop[o]) / pop.sum(), left=0) * 100


CD = {k: cumcov(RT[k][1]) for k in ["certified_plus_uncert_uni", "certified", "university_all", "university_certified"]}
CD["certified_second_provider"] = cumcov(np.minimum(t2, 999))
pd.DataFrame(CD, index=grid_t).rename_axis("minutes").to_csv(TAB / "cumulative_coverage_by_minute.csv")

pd.DataFrame({"GITTER_ID_1km": g.GITTER_ID_1km, "population": pop.astype(int),
              "expected_cases_C70_C72_age20plus": ec20.round(5), "expected_cases_C70_C72_all_ages": EC["all"].round(5),
              "krs_ags": g.krs_ags, "land": g.land, "t1_certified_min": t1.round(2),
              "nearest_certificate": uprov[near], "t2_certified_min": np.minimum(t2, 999).round(2),
              "n_certificates_within60": n0,
              "t1_certified_plus_uncert_uni_min": RT["certified_plus_uncert_uni"][1].round(2),
              "t1_university_certified_min": tu.round(2),
              "t1_university_all_min": RT["university_all"][1].round(2)}
             ).to_csv(DER / "grid_cell_results.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})

sole = LO.sole_provider_pop60
key = {"pop_total": pop.sum(), "cases20_total": ec20.sum(), "casesall_total": EC["all"].sum(),
       "pop_lack_second60": pop[n0 <= 1].sum(), "pct_lack_second60": 100 * pop[n0 <= 1].sum() / pop.sum(),
       "cases20_lack_second60": ec20[n0 <= 1].sum(),
       "random36_median": DR.pct_gt60.median(), "random36_p025": DR.pct_gt60.quantile(.025),
       "random36_p975": DR.pct_gt60.quantile(.975),
       "random36_share_worse_than_university": float((DR.pct_gt60 > S.loc["university_certified", "pct_none_60"]).mean()),
       "maxcover36_pct_gt60": opt["pct_gt60"], "maxcover36_n_university": opt["n_university"],
       "certs_sole_gt1M": int((sole > 1e6).sum()), "certs_sole_gt500k": int((sole > 5e5).sum()),
       "top5_share_sole": float(sole.head(5).sum() / sole.sum()),
       "top10_share_sole": float(sole.head(10).sum() / sole.sum()),
       "sum_sole_pop": float(sole.sum()),
       "single_extra_median": wq((np.minimum(t2, 999) - t1)[n0 == 1], pop[n0 == 1], .5),
       "single_extra_p90": wq((np.minimum(t2, 999) - t1)[n0 == 1], pop[n0 == 1], .9),
       "single_t2_gt90_pct": 100 * pop[(n0 == 1) & (t2 > 90)].sum() / pop[n0 == 1].sum(),
       "snap_median_m": float(np.nanmedian(z["SNAP"])), "snap_p99_m": float(np.nanpercentile(z["SNAP"], 99)),
       "dest_snap_max_m": float(np.nanmax(z["DSNAP"])),
       "districts_gt50pct": int((KR.pct_none60 > 50).sum()), "n_districts": int(len(KR))}
json.dump({k: float(v) for k, v in key.items()}, open(TAB / "key_numbers.json", "w"), indent=1)
print(S[["n_providers", "median_min", "pct_none_60", "pct_one_60", "pct_ge2_60", "pct_one_site60",
         "cases20_none_60", "cases20_one_60"]].round(2).to_string())
print(json.dumps({k: round(float(v), 3) for k, v in key.items()}, indent=1))
print(opt["status"], opt["pct_gt60"], opt["n_university"])
