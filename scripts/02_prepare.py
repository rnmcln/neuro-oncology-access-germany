"""Build the demand grid (residents, expected C70-C72 cases, district) and the
destination inventory."""
import numpy as np
import pandas as pd
import geopandas as gpd
from pyproj import Transformer
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from common import RAW, EXT, DER, AGE_GROUPS, LAND, INCIDENCE_YEARS, UNIVERSITY_REG_NR

# ---- population and age ---------------------------------------------------
p = pd.read_csv(EXT / "Zensus2022_Bevoelkerungszahl_1km-Gitter.csv", sep=";")
a = pd.read_csv(EXT / "Zensus2022_Alter_in_10er-Jahresgruppen_1km-Gitter.csv", sep=";", dtype=str)
for c in AGE_GROUPS:  # suppressed values are '–'
    a[c] = pd.to_numeric(a[c].str.replace("–", "", regex=False).str.strip(), errors="coerce")
g = p.merge(a[["GITTER_ID_1km"] + AGE_GROUPS], on="GITTER_ID_1km", how="left")

known = g[AGE_GROUPS].fillna(0)
x10, y10 = g.x_mp_1km // 10000, g.y_mp_1km // 10000
parent = known.groupby([x10, y10]).sum()
national = (known.sum() / known.sum().sum()).values
masked = g[AGE_GROUPS].isna().values
K = known.values
resid = np.clip(g.Einwohner.values - K.sum(1), 0, None)
ps = parent.reindex(pd.MultiIndex.from_arrays([x10, y10])).values
ps = np.where(ps.sum(1, keepdims=True) > 0, ps, national)
w = ps * masked
ws = w.sum(1, keepdims=True)
w = np.where(ws > 0, w / np.where(ws > 0, ws, 1), 0)
A = K + w * resid[:, None]
tot = A.sum(1)
A = np.where(tot[:, None] > 0, A * (g.Einwohner.values / np.where(tot > 0, tot, 1))[:, None], 0)
empty = (A.sum(1) == 0) & (g.Einwohner.values > 0)
A[empty] = g.Einwohner.values[empty, None] * national
print("share of residents with suppressed age group:", resid.sum() / g.Einwohner.sum())

# ---- expected cases by indirect standardisation ----------------------------
z = pd.read_csv(RAW / "zfkd_C70-C72_cases_age_sex_2020_2024.csv")
z["band"] = np.minimum(z.age_group.str.extract(r"^(\d+)")[0].astype(int) // 10, 8)
cases_band = z[z.year.isin(INCIDENCE_YEARS)].groupby("band").cases.sum() / len(INCIDENCE_YEARS)
rate = cases_band.values / A.sum(0)
g["exp_cases"] = A @ rate                       # all ages
r20 = rate.copy(); r20[:2] = 0                    # ages >= 20 (primary)
g["exp_cases_20plus"] = A @ r20
r70 = rate.copy(); r70[:7] = 0
g["exp_cases_70plus"] = A @ r70
r2049 = np.zeros_like(rate); r2049[2:5] = rate[2:5]    # ages 20-49
g["exp_cases_20_49"] = A @ r2049
r5069 = np.zeros_like(rate); r5069[5:7] = rate[5:7]    # ages 50-69
g["exp_cases_50_69"] = A @ r5069
pd.DataFrame({"age_group": AGE_GROUPS, "annual_cases": cases_band.values,
              "census_population": A.sum(0), "rate_per_100k": rate * 1e5}
             ).to_csv(DER / "age_specific_rates.csv", index=False)

# ---- coordinates and district ----------------------------------------------
g["lon"], g["lat"] = Transformer.from_crs(3035, 4326, always_xy=True).transform(
    g.x_mp_1km.values, g.y_mp_1km.values)
krs = gpd.read_file(EXT / "DE_VG250.gpkg", layer="vg250_krs")
krs = krs[krs.GF == 4].to_crs(3035)[["AGS", "GEN", "BEZ", "geometry"]]
pts = gpd.GeoDataFrame(g[["GITTER_ID_1km"]], crs=3035,
                       geometry=gpd.points_from_xy(g.x_mp_1km, g.y_mp_1km))
j = gpd.sjoin(pts, krs, how="left", predicate="within")
j = j[~j.index.duplicated()]
miss = j.AGS.isna()
if miss.any():  # coastal/border centroids outside land polygons
    nn = gpd.sjoin_nearest(pts[miss.values], krs, how="left")
    nn = nn[~nn.index.duplicated()]
    j.loc[miss, ["AGS", "GEN", "BEZ"]] = nn[["AGS", "GEN", "BEZ"]].values
g["krs_ags"], g["krs_name"], g["krs_type"] = j.AGS.values, j.GEN.values, j.BEZ.values
g["land_code"] = g.krs_ags.str[:2]
g["land"] = g.land_code.map(LAND)
krs.to_file(DER / "krs_3035.gpkg")
lan = gpd.read_file(EXT / "DE_VG250.gpkg", layer="vg250_lan")
lan[lan.GF == 4].to_crs(3035).to_file(DER / "lan_3035.gpkg")
g[["GITTER_ID_1km", "x_mp_1km", "y_mp_1km", "lon", "lat", "Einwohner", "exp_cases", "exp_cases_20plus", "exp_cases_70plus",
   "exp_cases_20_49", "exp_cases_50_69", "krs_ags", "krs_name", "krs_type", "land_code", "land"]].to_csv(DER / "grid.csv.gz", index=False)

# ---- destinations ------------------------------------------------------------
n = pd.read_csv(RAW / "oncomap_neuroonkologie_dbstate_20261215.csv", dtype={"zip": str})
n["group"] = np.where(n.country != "Deutschland", "crossborder",
                      np.where(n.organ == "T-Neuroonkologie", "transit", "certified"))
n["university"] = n.reg_nr.isin(UNIVERSITY_REG_NR)
d = n.rename(columns={"reg_nr": "site_id", "inst2": "name", "loc": "city",
                      "latitude": "lat", "longitude": "lon"})[
    ["site_id", "name", "city", "street", "zip", "state", "country", "group",
     "university", "lat", "lon", "certificate_types"]]
u = pd.read_csv(RAW / "uncertified_university_neurosurgery.csv", dtype={"zip": str})
u = u.assign(country="Deutschland", group="uni_uncertified", university=True, certificate_types="")
d = pd.concat([d, u[d.columns]], ignore_index=True)
# locate sites at the neurosurgical department where it differs from the directory address
ov = pd.read_csv(RAW / "site_location_overrides.csv", dtype={"zip": str}).set_index("site_id")
d["address_note"] = ""
for sid, r in ov.iterrows():
    j = d.index[d.site_id == sid][0]
    d.loc[j, "address_note"] = r.note
    d.loc[j, ["lat", "lon", "street", "zip", "city", "state"]] = [r.lat, r.lon, r.street, r.zip, r.city, r.state]
d.to_csv(DER / "destinations.csv", index=False)
print(d.group.value_counts().to_dict(), "residents", g.Einwohner.sum(), "cases", g.exp_cases.sum())
