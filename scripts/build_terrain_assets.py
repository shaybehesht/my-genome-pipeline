#!/usr/bin/env python3
"""Render the report's map background. Generic world data; no genome involved.

Inputs (download once; both are free to redistribute):
  world.nc, detail.nc   NOAA ETOPO1 ice-surface relief, from ERDDAP etopo180
  coast.geojson, borders.geojson   Natural Earth 1:50m, public domain

  B=https://coastwatch.pfeg.noaa.gov/erddap/griddap/etopo180.nc?altitude
  curl -g -o world.nc  "$B"'[(-60):6:(84)][(-180):6:(180)]'
  curl -g -o detail.nc "$B"'[(-5):2:(72)][(-20):2:(125)]'

Usage: python3 scripts/build_terrain_assets.py DOWNLOAD_DIR
Writes resources/report/map_assets.json
"""
import base64
import io
import json
import os
import sys

import numpy as np
from PIL import Image
from scipy.io import netcdf_file
from scipy.ndimage import gaussian_filter

LAND = [(0, (31, 39, 66)), (300, (38, 47, 79)), (1000, (51, 60, 99)), (2000, (70, 79, 122)),
        (3500, (97, 107, 151)), (5500, (139, 150, 190)), (8300, (178, 188, 219))]
SEA = [(-10900, (6, 9, 18)), (-5000, (8, 12, 24)), (-2000, (10, 16, 31)), (-200, (13, 21, 40)), (0, (16, 26, 48))]


def ramp(z, stops):
    xs = [s[0] for s in stops]
    return np.stack([np.interp(z, xs, [s[1][i] for s in stops]) for i in range(3)], -1)


def render(path, quality):
    with netcdf_file(path, mmap=False) as nc:
        lat, lon = nc.variables["latitude"][:].copy(), nc.variables["longitude"][:].copy()
        z = nc.variables["altitude"][:].astype("f4")
    if lat[0] < lat[-1]:
        lat, z = lat[::-1], z[::-1]
    step = float(lon[1] - lon[0])
    sea = z < 0
    # Relief is exaggerated, then lit from the north-west at 45 degrees.
    m = 111_320 * step
    coslat = np.clip(np.cos(np.radians(lat)), 0.2, 1)[:, None]
    zz = np.where(sea, z * 0.25, z)
    def shade(zv, k):
        gy, gx = np.gradient(zv)
        dx, dy = gx / (m * coslat) * k, -gy / m * k
        return (-dx * -0.5 + -dy * 0.5 + 0.7071) / np.sqrt(1 + dx**2 + dy**2)
    s = 0.6 * shade(zz, 9) + 0.4 * shade(gaussian_filter(zz, 3), 16)
    f = 1 + (s - 0.7071) * np.where(sea, 0.7, 1.35)
    rgb = np.where(sea[..., None], ramp(z, SEA), ramp(z, LAND)) * np.clip(f, 0.35, 1.75)[..., None]
    img = Image.fromarray(np.clip(rgb, 0, 255).astype("u1"))
    buf = io.BytesIO()
    img.save(buf, "WEBP", quality=quality, method=4)
    h = step / 2
    return {"bbox": [float(lon[0]) - h, float(lat[-1]) - h, float(lon[-1]) + h, float(lat[0]) + h],
            "size": img.size, "webp": base64.b64encode(buf.getvalue()).decode()}


def simplify(p, tol):
    keep = [0]
    for i in range(1, len(p) - 1):
        if abs(p[i][0] - p[keep[-1]][0]) + abs(p[i][1] - p[keep[-1]][1]) >= tol:
            keep.append(i)
    keep.append(len(p) - 1)
    return [round(v, 2) for i in keep for v in p[i][:2]]


def lines(path, tol):
    out = []
    for f in json.load(open(path))["features"]:
        g = f["geometry"]
        if g:
            for part in ([g["coordinates"]] if g["type"] == "LineString" else g["coordinates"]):
                out.append(simplify(part, tol))
    return out


def main():
    d = sys.argv[1]
    j = lambda n: os.path.join(d, n)
    data = {"projection": "equirectangular", "world": render(j("world.nc"), 72), "detail": render(j("detail.nc"), 74),
            "coast": lines(j("coast.geojson"), 0.07), "borders": lines(j("borders.geojson"), 0.05),
            "credits": "Relief: NOAA ETOPO1 (doi:10.7289/V5C8276M). Coastlines and boundaries: Natural Earth 1:50m, public domain; boundaries show de facto lines."}
    out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "resources/report/map_assets.json")
    json.dump(data, open(out, "w"), separators=(",", ":"))
    print(out, os.path.getsize(out) // 1024, "KB", [len(data[k]["webp"]) // 1024 for k in ("world", "detail")])


if __name__ == "__main__":
    main()
