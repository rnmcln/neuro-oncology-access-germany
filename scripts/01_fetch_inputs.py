"""Download the public inputs that are too large to version.

Zensus 2022 1-km grid (population; age in 10-year groups) and BKG VG250.
The OncoMap extract and the ZfKD case table are versioned in data/raw/
(OncoMap: api.oncomap.de/api/direct/fulldb_centers, organ 'Neuroonkologie'
and 'T-Neuroonkologie', database state 15 Dec 2026; ZfKD: krebsdaten.de
database query, incidence case numbers C70-C72 by 5-year age group and sex).
"""
import zipfile
import requests
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from common import EXT

FILES = {
    "Zensus2022_Bevoelkerungszahl.zip":
        "https://www.destatis.de/static/DE/zensus/gitterdaten/Zensus2022_Bevoelkerungszahl.zip",
    "Alter_in_10er-Jahresgruppen.zip":
        "https://www.destatis.de/static/DE/zensus/gitterdaten/Alter_in_10er-Jahresgruppen.zip",
    "vg250.zip":
        "https://daten.gdz.bkg.bund.de/produkte/vg/vg250_ebenen_0101/aktuell/vg250_01-01.utm32s.gpkg.ebenen.zip",
}

for name, url in FILES.items():
    out = EXT / name
    if not out.exists():
        print("downloading", name)
        with requests.get(url, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(out, "wb") as f:
                for chunk in r.iter_content(1 << 20):
                    f.write(chunk)

with zipfile.ZipFile(EXT / "Zensus2022_Bevoelkerungszahl.zip") as z:
    z.extract("Zensus2022_Bevoelkerungszahl_1km-Gitter.csv", EXT)
with zipfile.ZipFile(EXT / "Alter_in_10er-Jahresgruppen.zip") as z:
    m = [n for n in z.namelist() if n.endswith("_1km-Gitter.csv")][0]
    (EXT / "Zensus2022_Alter_in_10er-Jahresgruppen_1km-Gitter.csv").write_bytes(z.read(m))
with zipfile.ZipFile(EXT / "vg250.zip") as z:
    m = [n for n in z.namelist() if n.endswith(".gpkg")][0]
    (EXT / "DE_VG250.gpkg").write_bytes(z.read(m))
print("inputs ready in", EXT)
