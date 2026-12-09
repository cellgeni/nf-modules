#!/usr/bin/env python
# Copyright (c) 2024 Wellcome Sanger Institute

"""
Segment one XY tile of an image with Cellpose and write the cell outlines as WKT, in the
coordinates of the whole image (at the chosen resolution level). The model is the built-in
cpsam model or a custom trained one (--cellpose_model <path>). 2D only.
"""

import logging
import os
from glob import glob

import fire
import numpy as np
import shapely
from cellpose import core, io, models
from imagetileprocessor import slice_and_crop_image
from shapely import MultiPolygon, Polygon, wkt

logging.basicConfig(level=logging.INFO)
# imagetileprocessor configures logging at WARNING on import, which makes basicConfig a no-op:
# raise the level so this script's and Cellpose's INFO lines (e.g. ">>>> loading model") show.
logging.getLogger().setLevel(logging.INFO)
logger = logging.getLogger("cellpose_predict")

VERSION = "0.2.0"


def _polygons(geom) -> list:
    """All non-empty polygons in a geometry, however deeply nested in collections."""
    if isinstance(geom, Polygon):
        return [] if geom.is_empty else [geom]
    return [p for g in getattr(geom, "geoms", []) for p in _polygons(g)]


def outline_to_polygon(coords: list, x_offset: int, y_offset: int):
    """
    Turn one Cellpose outline (x0,y0,x1,y1,... in tile pixels) into a valid polygon in whole-image
    coordinates. Returns None when the outline encloses no area (e.g. a one-pixel-wide sliver).
    """
    xy = np.array(coords).reshape(-1, 2) + np.array([x_offset, y_offset])
    if len(xy) < 3:
        return None
    # A contour that touches itself is an invalid polygon. make_valid keeps all of its area (unlike
    # buffer(0), which can drop part of it), possibly as several pieces, nested in a collection
    # with lines left by spikes in the contour: keep the largest polygon.
    pieces = _polygons(shapely.make_valid(Polygon(xy)))
    if not pieces:
        return None
    return max(pieces, key=lambda g: g.area)


def main(
    image: str,
    x_min: int,
    x_max: int,
    y_min: int,
    y_max: int,
    out_dir: str,
    cell_diameter: int = 30,
    cellpose_model: str = "cpsam",  # built-in model name or path to a custom trained model
    zs: list | None = None,
    channels: list | None = None,
    resolution_level: int = 0,
    **cp_params,
):
    """
    x_min/x_max/y_min/y_max are pixel coordinates at `resolution_level` (0 = full resolution); the
    WKT is in the same coordinates. `zs` selects one Z plane (default [0]); `channels` the
    channel(s) to segment (default [0, 0]). Extra options are passed to CellposeModel.eval().
    """
    zs = [0] if zs is None else zs
    channels = [0, 0] if channels is None else channels
    if len(zs) > 1:
        # Cellpose writes outlines (and so the WKT) only for 2D masks.
        raise ValueError(
            f"3D segmentation is not supported: got {len(zs)} Z planes ({zs}). Pass one plane, e.g. --zs '[0]'."
        )

    crop = slice_and_crop_image(
        image, x_min, x_max, y_min, y_max, zs, np.array(channels), resolution_level
    )
    # (Y, X) grayscale or (C, Y, X) multichannel
    channel_axis = 0 if crop.ndim == 3 else None

    logger.info(f"Loading Cellpose model: {cellpose_model} (GPU: {core.use_gpu()})")
    model = models.CellposeModel(gpu=core.use_gpu(), pretrained_model=cellpose_model)

    masks, flows, _ = model.eval(
        crop,
        diameter=cell_diameter,
        channel_axis=channel_axis,
        **cp_params,
    )

    # Cellpose names its files <basename of file_names, minus extension>_cp_outlines.txt etc. The
    # dummy extension keeps a prefix that contains a dot (e.g. meta.id 'sample.1') whole.
    prefix = os.path.basename(os.path.normpath(out_dir))
    os.makedirs(out_dir)
    io.save_masks(
        np.squeeze(crop),
        masks,
        flows,
        file_names=f"{prefix}.tif",
        save_txt=True,
        png=True,
        tif=False,
        save_flows=False,
        save_outlines=True,
        savedir=out_dir,
    )

    # Convert the Cellpose outlines to WKT, moved from tile to whole-image coordinates.
    # Cellpose writes no outlines file when it finds no cell; tiny cells are written as empty lines.
    logger.info("Converting outlines to WKT format")
    wkt_filename = os.path.join(out_dir, f"{prefix}_cp_outlines.wkt")
    outline_files = glob(os.path.join(out_dir, "*_cp_outlines.txt"))
    if not outline_files:
        logger.info("No outlines file found: no cell in this tile")
        with open(wkt_filename, "w") as f:
            f.write("")
        return

    polygons = []
    with open(outline_files[0]) as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            poly = outline_to_polygon(list(map(int, line.split(","))), x_min, y_min)
            if poly is not None:
                polygons.append(poly)
    with open(wkt_filename, "w") as f:
        # trim: no trailing zeros on the (whole-pixel) coordinates
        f.write(wkt.dumps(MultiPolygon(polygons), trim=True))


if __name__ == "__main__":
    options = {
        "run": main,
        "version": VERSION,
    }
    fire.Fire(options)
