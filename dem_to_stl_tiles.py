from pathlib import Path
import math
import struct

import numpy as np
import rasterio
from rasterio.windows import Window, from_bounds, transform as window_transform


def _normal_for_triangle(v1, v2, v3):
    a = v2 - v1
    b = v3 - v1
    n = np.cross(a, b)
    length = np.linalg.norm(n)
    if length == 0:
        return np.array([0.0, 0.0, 0.0], dtype=np.float32)
    return (n / length).astype(np.float32)


def _write_binary_stl(path, vertices, faces, name="terrain"):
    path = Path(path)

    with open(path, "wb") as f:
        header = name.encode("ascii", errors="ignore")[:80]
        header = header + b" " * (80 - len(header))
        f.write(header)
        f.write(struct.pack("<I", len(faces)))

        for face in faces:
            v1, v2, v3 = vertices[face]
            n = _normal_for_triangle(v1, v2, v3)

            f.write(struct.pack("<3f", *n))
            f.write(struct.pack("<3f", *v1))
            f.write(struct.pack("<3f", *v2))
            f.write(struct.pack("<3f", *v3))
            f.write(struct.pack("<H", 0))


def _fill_nodata(arr, nodata):
    arr = arr.astype(np.float32)

    if nodata is not None:
        arr[arr == nodata] = np.nan

    if np.isnan(arr).all():
        raise ValueError("Tile contains only NoData values.")

    min_valid = np.nanmin(arr)
    return np.where(np.isnan(arr), min_valid, arr)


def _make_tile_windows(width, height, tile_px, overlap_px=0):
    if overlap_px >= tile_px:
        raise ValueError("overlap_px must be smaller than tile_px.")

    stride = tile_px - overlap_px
    windows = []

    tile_id = 0
    for row_off in range(0, height, stride):
        for col_off in range(0, width, stride):
            w = min(tile_px, width - col_off)
            h = min(tile_px, height - row_off)

            if w < 2 or h < 2:
                continue

            windows.append(
                {
                    "id": tile_id,
                    "row_off": row_off,
                    "col_off": col_off,
                    "width": w,
                    "height": h,
                }
            )
            tile_id += 1

    return windows


def _build_terrain_mesh(
    elevation,
    transform,
    xy_scale,
    z_exaggeration=1.0,
    base_thickness_mm=2.0,
    step=1,
):
    z = elevation[::step, ::step].astype(np.float32)
    rows, cols = z.shape

    if rows < 2 or cols < 2:
        raise ValueError("Tile too small after applying step/subsampling.")

    col_idx = np.arange(cols) * step + 0.5
    row_idx = np.arange(rows) * step + 0.5

    xs = np.empty(cols, dtype=np.float32)
    ys = np.empty(rows, dtype=np.float32)

    for i, c in enumerate(col_idx):
        x, _ = transform * (c, 0.5)
        xs[i] = x

    for i, r in enumerate(row_idx):
        _, y = transform * (0.5, r)
        ys[i] = y

    xs = (xs - xs.min()) * xy_scale
    ys = (ys - ys.min()) * xy_scale

    base_elev = np.nanmin(z)
    z_mm = (z - base_elev) * xy_scale * z_exaggeration

    bottom_z = -float(base_thickness_mm)

    vertices = []
    faces = []

    top_index = np.empty((rows, cols), dtype=np.int32)
    bottom_index = np.empty((rows, cols), dtype=np.int32)

    for r in range(rows):
        for c in range(cols):
            top_index[r, c] = len(vertices)
            vertices.append([xs[c], ys[r], z_mm[r, c]])

    for r in range(rows):
        for c in range(cols):
            bottom_index[r, c] = len(vertices)
            vertices.append([xs[c], ys[r], bottom_z])

    # Top terrain surface
    for r in range(rows - 1):
        for c in range(cols - 1):
            v00 = top_index[r, c]
            v01 = top_index[r, c + 1]
            v10 = top_index[r + 1, c]
            v11 = top_index[r + 1, c + 1]

            faces.append([v00, v10, v11])
            faces.append([v00, v11, v01])

    # Bottom face
    for r in range(rows - 1):
        for c in range(cols - 1):
            v00 = bottom_index[r, c]
            v01 = bottom_index[r, c + 1]
            v10 = bottom_index[r + 1, c]
            v11 = bottom_index[r + 1, c + 1]

            faces.append([v00, v11, v10])
            faces.append([v00, v01, v11])

    # North/top edge
    r = 0
    for c in range(cols - 1):
        t0, t1 = top_index[r, c], top_index[r, c + 1]
        b0, b1 = bottom_index[r, c], bottom_index[r, c + 1]
        faces.append([t0, b1, b0])
        faces.append([t0, t1, b1])

    # South/bottom edge
    r = rows - 1
    for c in range(cols - 1):
        t0, t1 = top_index[r, c], top_index[r, c + 1]
        b0, b1 = bottom_index[r, c], bottom_index[r, c + 1]
        faces.append([t0, b0, b1])
        faces.append([t0, b1, t1])

    # West/left edge
    c = 0
    for r in range(rows - 1):
        t0, t1 = top_index[r, c], top_index[r + 1, c]
        b0, b1 = bottom_index[r, c], bottom_index[r + 1, c]
        faces.append([t0, b0, b1])
        faces.append([t0, b1, t1])

    # East/right edge
    c = cols - 1
    for r in range(rows - 1):
        t0, t1 = top_index[r, c], top_index[r + 1, c]
        b0, b1 = bottom_index[r, c], bottom_index[r + 1, c]
        faces.append([t0, b1, b0])
        faces.append([t0, t1, b1])

    return np.array(vertices, dtype=np.float32), np.array(faces, dtype=np.uint32)


def dem_to_stl_tiles(
    dem_path,
    output_dir,
    tile_px=None,
    overlap_px=0,
    step=1,
    xy_scale=None,
    target_tile_mm=150.0,
    target_cell_mm=1.0,
    max_tile_px=500,
    z_exaggeration=1.0,
    base_thickness_mm=2.0,
    bounds=None,
    prefix="terrain",
):
    """
    Convert a DEM to one or more tiled STL terrain models.

    Parameters
    ----------
    dem_path : str or Path
        Path to input DEM, for example a GeoTIFF.
    output_dir : str or Path
        Directory where STL files will be written.
    tile_px : int
        Tile size in DEM pixels.
    overlap_px : int
        Pixel overlap between neighboring tiles.
    step : int
        Subsampling factor. step=1 uses every pixel, step=2 every second pixel.
    xy_scale : float or None
        Horizontal scale in mm per DEM CRS unit.
        If DEM is in meters, xy_scale=0.1 means 1 m = 0.1 mm.
        If None, each tile is scaled to target_tile_mm.
    target_tile_mm : float
        Longest side of each STL tile in mm, used only when xy_scale=None.
    z_exaggeration : float
        Vertical exaggeration multiplier.
    base_thickness_mm : float
        Thickness of solid base below terrain.
    bounds : tuple or None
        Optional crop bounds as (minx, miny, maxx, maxy) in DEM CRS.
    prefix : str
        Filename prefix.

    Returns
    -------
    list[Path]
        Paths to written STL files.
    """

    dem_path = Path(dem_path)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    written_files = []

    with rasterio.open(dem_path) as src:
        nodata = src.nodata

        if bounds is not None:
            minx, miny, maxx, maxy = bounds
            base_window = from_bounds(minx, miny, maxx, maxy, src.transform)
            base_window = base_window.round_offsets().round_lengths()
            base_window = base_window.intersection(Window(0, 0, src.width, src.height))
        else:
            base_window = Window(0, 0, src.width, src.height)

        base_width = int(base_window.width)
        base_height = int(base_window.height)

        if tile_px is None:
            auto_tile_px = int(round(target_tile_mm / target_cell_mm))

            # Do not create tiles larger than the available DEM/crop.
            auto_tile_px = min(auto_tile_px, base_width, base_height)

            # Do not exceed the safety cap.
            auto_tile_px = min(auto_tile_px, max_tile_px)

            # A mesh needs at least 2 x 2 pixels.
            tile_px = max(auto_tile_px, 2)

        tile_windows = _make_tile_windows(
            width=base_width,
            height=base_height,
            tile_px=tile_px,
            overlap_px=overlap_px,
        )

        for tw in tile_windows:
            win = Window(
                col_off=base_window.col_off + tw["col_off"],
                row_off=base_window.row_off + tw["row_off"],
                width=tw["width"],
                height=tw["height"],
            )

            dem_tile = src.read(1, window=win)
            dem_tile = _fill_nodata(dem_tile, nodata)

            tile_transform = window_transform(win, src.transform)

            if xy_scale is None:
                pixel_width = abs(src.transform.a)
                pixel_height = abs(src.transform.e)

                tile_width_units = dem_tile.shape[1] * pixel_width
                tile_height_units = dem_tile.shape[0] * pixel_height
                longest_side_units = max(tile_width_units, tile_height_units)

                tile_xy_scale = target_tile_mm / longest_side_units
            else:
                tile_xy_scale = xy_scale

            vertices, faces = _build_terrain_mesh(
                elevation=dem_tile,
                transform=tile_transform,
                xy_scale=tile_xy_scale,
                z_exaggeration=z_exaggeration,
                base_thickness_mm=base_thickness_mm,
                step=step,
            )

            out_name = (
                f"{prefix}_tile_{tw['id']:04d}"
                f"_r{int(tw['row_off'])}_c{int(tw['col_off'])}.stl"
            )
            out_path = output_dir / out_name

            _write_binary_stl(out_path, vertices, faces, name=out_name)
            written_files.append(out_path)

    return written_files