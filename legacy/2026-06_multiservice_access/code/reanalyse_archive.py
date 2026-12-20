"""Reanalyse the frozen June 2026 road matrices without external inputs."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


THRESHOLDS = (30, 60, 90, 120, 180, 240)
ROOT = Path(__file__).resolve().parents[1]
DOMAINS = ("D1", "D2", "D3", "D4")


def margins(values):
    return {
        "counts": [int((values <= threshold).sum()) for threshold in THRESHOLDS],
        "mean": float(values.mean()),
        "median": float(np.median(values)),
    }


def paired(reference, values):
    out = {}
    for threshold in THRESHOLDS:
        a, b = reference <= threshold, values <= threshold
        out[threshold] = [int(mask.sum()) for mask in
                          (a & b, a & ~b, ~a & b, ~a & ~b)]
    gaps = values - reference
    out["gap"] = {
        "mean": float(gaps.mean()),
        "quantiles": np.quantile(gaps, [.1, .5, .9]).tolist(),
        "negative": int((gaps < 0).sum()),
    }
    return out


def read_sites(filename):
    with (ROOT / "data" / "sites" / filename).open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def modelled_locations(rows, offset):
    centres = {}
    for i, site in enumerate(rows):
        coordinates = float(site["lat"]), float(site["lon"])
        centres.setdefault(coordinates, []).append(i + offset)
    return list(centres.values())


def losses(matrix, groups, primary):
    destinations = np.column_stack([matrix[:, group].min(axis=1) for group in groups])
    if not np.array_equal(destinations.min(axis=1), primary):
        raise ValueError("Primary and auxiliary durations differ")
    out = {}
    for threshold in THRESHOLDS:
        reachable = destinations <= threshold
        alone = reachable.sum(axis=1) == 1
        out[threshold] = reachable[alone].sum(axis=0).tolist()
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write JSON to this path")
    args = parser.parse_args()
    derived = ROOT / "data" / "derived"
    with np.load(derived / "grid_road_big.npz", allow_pickle=False) as primary:
        sample = primary["samp"]
        times = {key: primary["dur_" + key] for key in DOMAINS}
        if not all(primary["done_" + key].all() for key in DOMAINS):
            raise ValueError("Primary routing is incomplete")
    with np.load(derived / "grid_road_aux.npz", allow_pickle=False) as archive:
        matrix = archive["MAT"]
        if not archive["done"].all():
            raise ValueError("Auxiliary routing is incomplete")
    for value in [*times.values(), matrix]:
        if len(value) != len(sample) or not np.isfinite(value).all() or (value < 0).any():
            raise ValueError("Invalid archive durations or shape")
    d3 = read_sites("sites_d3_radiosurgery.csv")
    d4 = read_sites("sites_d4_proton.csv")
    foreign = read_sites("sites_crossborder.csv")
    # Archived columns are domestic D3, foreign D3, domestic D4, foreign D4.
    offset_d4 = len(d3) + sum("radio" in row["capability"].lower() for row in foreign)
    if matrix.shape[1] != len(d3) + len(d4) + len(foreign):
        raise ValueError("Site lists do not match the archive")
    output = {
        "n": len(sample),
        "unique": len(np.unique(sample)),
        "thresholds": THRESHOLDS,
        "coverage": {key: margins(times[key]) for key in DOMAINS},
        "joint": {key: paired(times["D1"], times[key]) for key in DOMAINS[1:]},
        "removals": {
            "D3": losses(matrix, modelled_locations(d3, 0), times["D3"]),
            "D4": losses(matrix, modelled_locations(d4, offset_d4), times["D4"]),
        },
    }
    content = json.dumps(output, indent=2) + "\n"
    if args.output:
        args.output.write_text(content, encoding="utf-8")
    else:
        print(content, end="")


if __name__ == "__main__":
    main()
