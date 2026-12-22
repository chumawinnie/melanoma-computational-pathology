"""One-slide TCGA-SKCM pilot. Coordinates refer to level zero, origin top left."""
import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
import openslide
from scipy import ndimage as ndi
from skimage.color import rgb2hed
from skimage.morphology import remove_small_objects
from skimage.segmentation import watershed

SLIDE = Path("data/TCGA-HR-A5NC.svs")
URL = "https://api.gdc.cancer.gov/data/1c451cf0-f212-482c-b163-1abfbbbbb31d"
MD5 = "5470c1f31f8fcdb7fdc0d2ecbadb7b51"
OUT = Path("results")
TILE, PAD = 512, 32
THRESHOLD = 0.024


def download():
    SLIDE.parent.mkdir(exist_ok=True)
    if not SLIDE.exists():
        urlretrieve(URL, SLIDE.with_suffix(".part"))
        SLIDE.with_suffix(".part").replace(SLIDE)
    with SLIDE.open("rb") as f:
        if hashlib.file_digest(f, "md5").hexdigest() != MD5:
            raise ValueError(f"Checksum mismatch. Remove {SLIDE} and retry.")


def segment(rgb):
    # Pink/purple stain against pale glass. Work at the native 0.5005 um/px.
    r, g, b = np.moveaxis(rgb.astype(np.int16), -1, 0)
    tissue = (np.maximum(r, b) - g > 10) & (g < 226) & (b > 45)
    tissue = ndi.binary_closing(tissue, iterations=4)
    tissue = remove_small_objects(tissue, max_size=399)
    h = ndi.gaussian_filter(rgb2hed(rgb)[:, :, 0], 1)
    foreground = (h > THRESHOLD) & tissue
    distance = ndi.gaussian_filter(ndi.distance_transform_edt(foreground), 1)
    peaks = (distance == ndi.maximum_filter(distance, 9)) & (distance >= 2)
    labels = watershed(-distance, ndi.label(peaks)[0], mask=foreground)
    sizes = np.bincount(labels.ravel())
    ids = np.flatnonzero((sizes >= 48) & (sizes <= 600))
    ids = ids[ids != 0]
    points = np.array(ndi.center_of_mass(foreground, labels, ids)).reshape(-1, 2)
    return tissue, points


def field(slide, x, y):
    w, h = min(TILE, slide.dimensions[0]-x), min(TILE, slide.dimensions[1]-y)
    patch = slide.read_region((x-PAD, y-PAD), 0, (w+2*PAD, h+2*PAD))
    rgb = np.asarray(patch.convert("RGB"))
    tissue, points = segment(rgb)
    points -= PAD
    keep = ((points >= 0) & (points < [h, w])).all(axis=1)
    core = np.s_[PAD:PAD+h, PAD:PAD+w]
    return rgb[core], tissue[core], points[keep]


def run(slide):
    mx, my = [float(slide.properties["openslide.mpp-"+k]) for k in "xy"]
    w, h = slide.dimensions
    rows = []
    with (OUT/"centroids.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["x_px", "y_px"])
        for y in range(0, h, TILE):
            for x in range(0, w, TILE):
                _, tissue, points = field(slide, x, y)
                writer.writerows((round(x+j, 6), round(y+i, 6)) for i,j in points)
                area = tissue.sum()*mx*my/1e6
                rows.append([x, y, tissue.size, tissue.sum(), area, len(points),
                             len(points)/area if area else None])
    with (OUT/"tiles.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["x", "y", "pixels", "tissue_px", "mm2", "count", "density"])
        writer.writerows(rows)
    total = sum(row[5] for row in rows)
    area = sum(row[4] for row in rows)
    stats = dict(width=w, height=h, mpp_x=mx, mpp_y=my, tiles=len(rows),
                 tissue_mm2=area, candidates=total, candidates_per_mm2=total/area)
    (OUT/"summary.json").write_text(json.dumps(stats, indent=2)+"\n")
    print(stats)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    import sys
    if "--strict" in sys.argv:
        THRESHOLD = 0.045
        OUT = Path("strict")
        OUT.mkdir(exist_ok=True)
    download()
    with openslide.OpenSlide(SLIDE) as slide:
        run(slide)
