"""Shared paths and constants for the neuro-oncology centre access pipeline."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
EXT = ROOT / "data" / "external"      # large public downloads (not versioned)
DER = ROOT / "data" / "derived"
CACHE = ROOT / "data" / "cache"       # routing responses (resumable)
TAB = ROOT / "outputs" / "tables"
FIG = ROOT / "outputs" / "figures"
for p in (EXT, DER, CACHE, TAB, FIG):
    p.mkdir(parents=True, exist_ok=True)

SEED = 2026
N_RANDOM_DRAWS = 2000
K_NEAREST = 20                 # sites routed per cell (straight-line nearest)
VMAX_KMH = 150.0               # speed for the lower bound on unrouted sites
THRESHOLDS = [30, 45, 60, 90]
INCIDENCE_YEARS = [2022, 2023, 2024]
OSRM_URL = "https://router.project-osrm.org/table/v1/driving/"
USER_AGENT = "neuro-onc-access-research/1.0 (aaron.lawsonmclean@med.uni-jena.de)"

# Certified sites belonging to full members of the Association of German
# University Hospitals (VUD), including campuses (Bochum and Minden: UK RUB).
UNIVERSITY_REG_NR = {
    "NOZ-M-062-O", "NOZ-M-140-O", "NOZ-M-001-1-O", "NOZ-M-001-2-O", "NOZ-M-020-O",
    "NOZ-M-081-O", "NOZ-M-070-O", "NOZ-M-079-O", "NOZ-M-037-O", "NOZ-M-077-O",
    "NOZ-M-063-O", "NOZ-M-080-O", "NOZ-M-115-O", "NOZ-M-048-O", "NOZ-M-109-O",
    "NOZ-M-117-O", "NOZ-M-101-O", "NOZ-M-160-O", "NOZ-M-047-O", "NOZ-M-064-O",
    "NOZ-M-054-O", "NOZ-M-084-O", "NOZ-M-082-O", "NOZ-M-141-O", "NOZ-M-093-O",
    "NOZ-M-028-O", "NOZ-M-034-O", "NOZ-M-089-O", "NOZ-M-060-O", "NOZ-M-044-O",
    "NOZ-M-045-O", "NOZ-M-035-O", "NOZ-M-003-O", "NOZ-M-049-O", "NOZ-M-014-O",
    "NOZ-M-148-O",
}

AGE_GROUPS = ["Unter10", "a10bis19", "a20bis29", "a30bis39", "a40bis49",
              "a50bis59", "a60bis69", "a70bis79", "a80undaelter"]

LAND = {"01": "Schleswig-Holstein", "02": "Hamburg", "03": "Lower Saxony", "04": "Bremen",
        "05": "North Rhine-Westphalia", "06": "Hesse", "07": "Rhineland-Palatinate",
        "08": "Baden-Württemberg", "09": "Bavaria", "10": "Saarland", "11": "Berlin",
        "12": "Brandenburg", "13": "Mecklenburg-Western Pomerania", "14": "Saxony",
        "15": "Saxony-Anhalt", "16": "Thuringia"}
