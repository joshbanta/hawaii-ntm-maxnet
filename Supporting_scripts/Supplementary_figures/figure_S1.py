"""Draw supplementary Figure 1 privately from the four prepared occurrence files."""
import argparse
import csv
import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as Polygon
import numpy as np


def draw(work, boundary):
    root = work / "maxent models" / "hawaii to hawaii" / "with replication"
    sites = set()
    for species in ("abscessus", "chelonae", "chimaera", "gordonae"):
        with (root / ("running maxent using r " + species) / "occ.csv").open() as file:
            sites.update((float(r["lon"]), float(r["lat"])) for r in csv.DictReader(file))
    if len(sites) != 262:
        raise ValueError("Expected 262 distinct locations before the map land filter")
    pts = np.array(sorted(sites))
    with ZipFile(boundary) as archive:
        features = json.loads(archive.read("gadm41_USA_1.json"))["features"]
    hawaii = next(f for f in features if f["properties"]["NAME_1"] == "Hawaii")
    ok = np.zeros(len(pts), bool)
    fig = plt.figure(figsize=(7, 6), facecolor="white")
    ax = fig.add_axes([0, .10, 1, .80], facecolor="#7ec9e6")
    ax.set(xlim=(-161, -154), ylim=(18.5, 23), xticks=[], yticks=[])
    for spine in ax.spines.values():
        spine.set_visible(False)
    for poly in hawaii["geometry"]["coordinates"]:
        p = np.array(poly[0])
        if p[:, 0].max() < -161:
            continue
        ax.fill(*p.T, facecolor="white", ec="black", lw=.75)
        inside = Polygon(p).contains_points(pts)
        for ring in poly[1:]:
            inside &= ~Polygon(ring).contains_points(pts)
        ok |= inside
    print("Distinct locations:", len(pts), "On land:", ok.sum())
    if ok.sum() != 256:
        raise ValueError("Check boundary release and source data before exporting")
    ax.scatter(*pts[ok].T, s=33, ec="k", lw=.85, fc="red", zorder=5)
    ax.annotate("", xy=(-154.48, 22.94), xytext=(-154.48, 22.33),
                arrowprops={"arrowstyle":"simple", "color":"black", "mutation_scale":29})
    ax.text(-154.48, 22.11, "N", ha="center", size=13)
    for j in range(4):
        ax.add_patch(plt.Rectangle((-160.87+j*.48, 18.64), .48, .08,
                                   fc="black" if j%2==0 else "white", ec="black", lw=1))
    ax.text(-158.90, 18.68, "200 km", va="center", size=10)
    with (work / "Figure_S1.png").open("xb") as out:
        fig.savefig(out, dpi=400, format="png")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("boundary", type=Path)
    args = parser.parse_args()
    draw(args.work, args.boundary)
