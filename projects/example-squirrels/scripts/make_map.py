#!/usr/bin/env python3
"""Make maps/britain-ireland.csv, the coastline that the squirrels live inside.

    python3 projects/example-squirrels/scripts/make_map.py [ne_10m_land.geojson]

Without a file it downloads the land polygons of Natural Earth (1:10 million,
public domain, https://www.naturalearthdata.com), about 10 MB. It keeps Great
Britain, the island of Ireland and the islands around them that are larger
than SMALLEST km2, without the Isle of Man, and turns longitude and latitude
into kilometres east and north on the British National Grid. Only the standard
library is needed.
"""
import csv
import json
import math
import sys
import urllib.request
from pathlib import Path

SOURCE = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_10m_land.geojson"
OUTPUT = Path(__file__).resolve().parent.parent / "maps" / "britain-ireland.csv"
SMALLEST = 100.0  # km2

# the area to keep, and the places in it that are left out (longitude, latitude)
WEST, EAST, SOUTH, NORTH = -11.0, 2.0, 49.8, 61.0
ISLE_OF_MAN = (-4.5, 54.2)


def national_grid(lon, lat):
    """Kilometres east and north on the British National Grid.

    Transverse Mercator projection on the Airy ellipsoid (Ordnance Survey, "A
    guide to coordinate systems in Great Britain", annex C). The small shift
    between GPS and National Grid latitudes, about 0.1 km, is left out.
    """
    a, b, scale = 6377563.396, 6356256.909, 0.9996012717
    lat0, lon0, north0, east0 = math.radians(49), math.radians(-2), -100000.0, 400000.0
    phi, lam = math.radians(lat), math.radians(lon) - lon0
    e2 = 1 - (b / a) ** 2
    n = (a - b) / (a + b)
    s, c, t = math.sin(phi), math.cos(phi), math.tan(phi)
    nu = a * scale / math.sqrt(1 - e2 * s * s)
    rho = a * scale * (1 - e2) / (1 - e2 * s * s) ** 1.5
    eta2 = nu / rho - 1
    d, p = phi - lat0, phi + lat0
    m = b * scale * (
        (1 + n + 5 / 4 * n**2 + 5 / 4 * n**3) * d
        - (3 * n + 3 * n**2 + 21 / 8 * n**3) * math.sin(d) * math.cos(p)
        + (15 / 8 * n**2 + 15 / 8 * n**3) * math.sin(2 * d) * math.cos(2 * p)
        - 35 / 24 * n**3 * math.sin(3 * d) * math.cos(3 * p)
    )
    north = (
        m + north0
        + nu / 2 * s * c * lam**2
        + nu / 24 * s * c**3 * (5 - t**2 + 9 * eta2) * lam**4
        + nu / 720 * s * c**5 * (61 - 58 * t**2 + t**4) * lam**6
    )
    east = (
        east0
        + nu * c * lam
        + nu / 6 * c**3 * (nu / rho - t**2) * lam**3
        + nu / 120 * c**5 * (5 - 18 * t**2 + t**4 + 14 * eta2 - 58 * t**2 * eta2) * lam**5
    )
    return east / 1000, north / 1000


def area(ring):
    return abs(sum(x1 * y2 - x2 * y1 for (x1, y1), (x2, y2) in zip(ring, ring[1:] + ring[:1]))) / 2


def contains(ring, x, y):
    inside = False
    for (x1, y1), (x2, y2) in zip(ring, ring[1:] + ring[:1]):
        if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
            inside = not inside
    return inside


def main():
    if len(sys.argv) > 1:
        land = json.loads(Path(sys.argv[1]).read_text())
    else:
        print("Downloading", SOURCE)
        with urllib.request.urlopen(SOURCE) as reply:
            land = json.load(reply)
    islands = []
    for feature in land["features"]:
        shape = feature["geometry"]
        polygons = [shape["coordinates"]] if shape["type"] == "Polygon" else shape["coordinates"]
        for polygon in polygons:
            coast = [tuple(point[:2]) for point in polygon[0]]
            lons, lats = zip(*coast)
            if min(lons) < WEST or max(lons) > EAST or min(lats) < SOUTH or max(lats) > NORTH:
                continue
            if contains(coast, *ISLE_OF_MAN):
                continue
            rings = [[national_grid(*point[:2]) for point in ring[:-1]] for ring in polygon]
            if area(rings[0]) >= SMALLEST:
                islands.append(rings)
    islands.sort(key=lambda rings: -area(rings[0]))
    rings = [ring for island in islands for ring in island]
    with OUTPUT.open("w", newline="") as f:
        f.write("# Great Britain, Ireland and the islands around them: km east and north on the British National Grid.\n")
        f.write("# Made with Natural Earth (public domain, naturalearthdata.com) by scripts/make_map.py\n")
        table = csv.writer(f, lineterminator="\n")
        table.writerow(["ring", "x", "y"])
        for i, ring in enumerate(rings, 1):
            table.writerows([i, f"{x:.2f}", f"{y:.2f}"] for x, y in ring)
    for i, island in enumerate(islands, 1):
        x, y = island[0][0]
        print(f"island {i}: {area(island[0]):9.0f} km2, {len(island[0])} points, near ({x:.0f}, {y:.0f})")
    print("Saved", OUTPUT)


if __name__ == "__main__":
    main()
