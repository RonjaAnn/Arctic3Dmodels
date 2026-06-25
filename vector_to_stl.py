from pathlib import Path

import numpy as np
import geopandas as gpd
import rasterio
from rasterio.windows import from_bounds
from rasterio.transform import xy
from rasterio.features import geometry_mask
import trimesh
from shapely.geometry import Point, Polygon, MultiPolygon
from shapely.ops import unary_union


def scale_denominator_to_xy_scale(scale_denominator):
    """
    Convert map scale to mm per DEM CRS unit.

    Assumes DEM CRS units are meters.

    Example:
    1:100000 -> 1 m = 0.01 mm
    """
    return 1000.0 / float(scale_denominator)


def read_vector_polygon(vector_path, dem_crs, layer=None, where=None, buffer_distance=0.0):
    if layer is None:
        gdf = gpd.read_file(vector_path)
    else:
        gdf = gpd.read_file(vector_path, layer=layer)

    if gdf.empty:
        raise ValueError("Vector file contains no features.")

    if gdf.crs is None:
        raise ValueError("Vector file has no CRS.")

    if where is not None:
        gdf = gdf.query(where)
        if gdf.empty:
            raise ValueError(f"No features matched query: {where}")

    gdf = gdf.to_crs(dem_crs)
    gdf = gdf[gdf.geometry.notnull()]
    gdf = gdf[~gdf.geometry.is_empty]

    if buffer_distance != 0:
        gdf["geometry"] = gdf.geometry.buffer(buffer_distance)

    geom = unary_union(gdf.geometry)

    if isinstance(geom, Polygon):
        return geom

    if isinstance(geom, MultiPolygon):
        # Keep all parts as a MultiPolygon.
        return geom

    raise ValueError("Vector geometry must be Polygon or MultiPolygon.")


def polygon_parts(geom):
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    raise TypeError("Expected Polygon or MultiPolygon.")


def sample_dem_to_points(src, polygon, step=1):
    """
    Read DEM over polygon bounds and return sampled point coordinates/elevations
    inside polygon.

    Returns x, y, z arrays in DEM CRS units.
    """
    minx, miny, maxx, maxy = polygon.bounds

    window = from_bounds(minx, miny, maxx, maxy, src.transform)
    window = window.round_offsets().round_lengths()

    arr = src.read(1, window=window).astype(np.float32)
    transform = src.window_transform(window)

    if src.nodata is not None:
        arr[arr == src.nodata] = np.nan

    inside = geometry_mask(
        geometries=[polygon],
        out_shape=arr.shape,
        transform=transform,
        invert=True,
        all_touched=True,
    )

    arr[~inside] = np.nan

    rows, cols = arr.shape

    xs = []
    ys = []
    zs = []

    for r in range(0, rows, step):
        for c in range(0, cols, step):
            z = arr[r, c]
            if np.isnan(z):
                continue

            x, y = xy(transform, r, c, offset="center")
            xs.append(x)
            ys.append(y)
            zs.append(float(z))

    if len(xs) < 3:
        raise ValueError("Not enough DEM points inside polygon.")

    return np.array(xs), np.array(ys), np.array(zs)


def make_grid_surface_from_mask(src, polygon, xy_scale, z_exaggeration=1.0, step=1):
    """
    Build terrain top surface from DEM cells inside polygon.

    This creates triangles only where all required cell corner/sample points are inside.
    The outside edge is stair-stepped at DEM pixel resolution.
    """
    minx, miny, maxx, maxy = polygon.bounds

    window = from_bounds(minx, miny, maxx, maxy, src.transform)
    window = window.round_offsets().round_lengths()

    arr = src.read(1, window=window).astype(np.float32)
    transform = src.window_transform(window)

    if src.nodata is not None:
        arr[arr == src.nodata] = np.nan

    inside = geometry_mask(
        geometries=[polygon],
        out_shape=arr.shape,
        transform=transform,
        invert=True,
        all_touched=True,
    )

    arr[~inside] = np.nan
    arr = arr[::step, ::step]
    inside = inside[::step, ::step]

    rows, cols = arr.shape

    valid = inside & ~np.isnan(arr)

    if valid.sum() < 3:
        raise ValueError("Not enough valid DEM cells inside polygon.")

    zmin = np.nanmin(arr[valid])

    # Local origin in DEM CRS units
    valid_rows, valid_cols = np.where(valid)
    x0, y0 = xy(transform, int(valid_rows[0] * step), int(valid_cols[0] * step), offset="center")

    xs = np.empty(cols, dtype=np.float64)
    ys = np.empty(rows, dtype=np.float64)

    for c in range(cols):
        x, _ = xy(transform, 0, c * step, offset="center")
        xs[c] = (x - x0) * xy_scale

    for r in range(rows):
        _, y = xy(transform, r * step, 0, offset="center")
        ys[r] = (y - y0) * xy_scale

    vertex_index = -np.ones((rows, cols), dtype=np.int64)
    vertices = []

    for r in range(rows):
        for c in range(cols):
            if not valid[r, c]:
                continue

            vertex_index[r, c] = len(vertices)
            z_mm = (arr[r, c] - zmin) * xy_scale * z_exaggeration
            vertices.append([xs[c], ys[r], z_mm])

    faces = []

    for r in range(rows - 1):
        for c in range(cols - 1):
            ids = [
                vertex_index[r, c],
                vertex_index[r, c + 1],
                vertex_index[r + 1, c],
                vertex_index[r + 1, c + 1],
            ]

            if any(i < 0 for i in ids):
                continue

            v00, v01, v10, v11 = ids

            faces.append([v00, v10, v11])
            faces.append([v00, v11, v01])

    return np.array(vertices, dtype=np.float64), np.array(faces, dtype=np.int64), zmin, (x0, y0), transform, arr, valid


def add_bottom_and_boundary_walls(vertices, faces, base_thickness_mm=4.0):
    """
    Add bottom vertices and walls along open boundary edges.

    This works on the pixel-clipped mesh, producing a watertight solid with
    a stair-stepped edge following the rasterized vector boundary.
    """
    vertices = vertices.tolist()
    faces = faces.tolist()

    top_vertex_count = len(vertices)
    bottom_z = -float(base_thickness_mm)

    # Create bottom vertex for every top vertex.
    for i in range(top_vertex_count):
        x, y, _ = vertices[i]
        vertices.append([x, y, bottom_z])

    # Find boundary edges: edges used by exactly one top face.
    edge_count = {}

    def add_edge(a, b):
        key = tuple(sorted((a, b)))
        edge_count[key] = edge_count.get(key, 0) + 1

    for f in faces:
        a, b, c = f
        add_edge(a, b)
        add_edge(b, c)
        add_edge(c, a)

    boundary_edges = [edge for edge, count in edge_count.items() if count == 1]

    # Bottom face: duplicate top faces reversed.
    for f in faces[:]:
        a, b, c = f
        faces.append([a + top_vertex_count, c + top_vertex_count, b + top_vertex_count])

    # Side walls on boundary edges.
    for a, b in boundary_edges:
        ab = a + top_vertex_count
        bb = b + top_vertex_count

        faces.append([a, b, bb])
        faces.append([a, bb, ab])

    return np.array(vertices, dtype=np.float64), np.array(faces, dtype=np.int64)

def calculate_scale_denominator_from_geometry(
    geom,
    target_width_mm=None,
    target_height_mm=None,
    fit_to="width",
):
    """
    Calculate map scale denominator from vector geometry bounds and desired model size.

    Assumes DEM/vector CRS units are meters after reprojection.

    Parameters
    ----------
    geom : shapely Polygon or MultiPolygon
        Geometry in DEM CRS.
    target_width_mm : float or None
        Desired final model width in millimetres.
    target_height_mm : float or None
        Desired final model height in millimetres.
    fit_to : {"width", "height", "largest"}
        Which dimension controls the scale.

    Returns
    -------
    scale_denominator : float
        Map scale denominator, e.g. 10000000 for 1:10,000,000.
    model_width_mm : float
        Resulting model width in mm.
    model_height_mm : float
        Resulting model height in mm.
    """

    minx, miny, maxx, maxy = geom.bounds

    width_m = maxx - minx
    height_m = maxy - miny

    if width_m <= 0 or height_m <= 0:
        raise ValueError("Geometry has invalid bounds; width or height is zero.")

    if target_width_mm is None and target_height_mm is None:
        raise ValueError(
            "Provide at least one of target_width_mm or target_height_mm "
            "when automatic scale calculation is used."
        )

    if fit_to == "width":
        if target_width_mm is None:
            raise ValueError("target_width_mm is required when fit_to='width'.")
        scale_denominator = width_m * 1000.0 / target_width_mm

    elif fit_to == "height":
        if target_height_mm is None:
            raise ValueError("target_height_mm is required when fit_to='height'.")
        scale_denominator = height_m * 1000.0 / target_height_mm

    elif fit_to == "largest":
        if target_width_mm is None and target_height_mm is None:
            raise ValueError(
                "target_width_mm or target_height_mm is required when fit_to='largest'."
            )

        scale_options = []

        if target_width_mm is not None:
            scale_options.append(width_m * 1000.0 / target_width_mm)

        if target_height_mm is not None:
            scale_options.append(height_m * 1000.0 / target_height_mm)

        # Use the larger denominator so both dimensions fit inside the requested size.
        scale_denominator = max(scale_options)

    else:
        raise ValueError("fit_to must be one of: 'width', 'height', or 'largest'.")

    xy_scale = scale_denominator_to_xy_scale(scale_denominator)

    model_width_mm = width_m * xy_scale
    model_height_mm = height_m * xy_scale

    return scale_denominator, model_width_mm, model_height_mm

def dem_vector_shape_to_stl(
    dem_path,
    vector_path,
    output_stl,
    vector_layer=None,
    vector_where=None,
    scale_denominator=None,
    xy_scale=None,
    target_width_mm=None,
    target_height_mm=None,
    fit_to="width",
    step=1,
    z_exaggeration=1.0,
    base_thickness_mm=4.0,
    vector_buffer=0.0,
):

    """
    Create one STL whose footprint follows the vector polygon shape.

    This is not a rectangular tile. The STL is clipped to the polygon outline.
    The edge follows the rasterized DEM/vector intersection, so it may be
    stair-stepped at DEM resolution.
    """
    dem_path = Path(dem_path)
    vector_path = Path(vector_path)
    output_stl = Path(output_stl)
    output_stl.parent.mkdir(parents=True, exist_ok=True)

    with rasterio.open(dem_path) as src:
        if src.crs is None:
            raise ValueError("DEM has no CRS.")

        if src.crs.is_geographic:
            raise ValueError(
                "DEM CRS appears to use degrees, not metres. "
                "Reproject the DEM to a projected CRS before creating an STL."
            )

        geom = read_vector_polygon(
            vector_path=vector_path,
            dem_crs=src.crs,
            layer=vector_layer,
            where=vector_where,
            buffer_distance=vector_buffer,
        )

        # Decide horizontal scale.
        if xy_scale is not None:
            scale_denominator_used = 1000.0 / float(xy_scale)

        elif scale_denominator is not None:
            scale_denominator_used = float(scale_denominator)
            xy_scale = scale_denominator_to_xy_scale(scale_denominator_used)

        else:
            (
                scale_denominator_used,
                model_width_mm,
                model_height_mm,
            ) = calculate_scale_denominator_from_geometry(
                geom=geom,
                target_width_mm=target_width_mm,
                target_height_mm=target_height_mm,
                fit_to=fit_to,
            )

            xy_scale = scale_denominator_to_xy_scale(scale_denominator_used)

            print("Automatic scale calculation:")
            print(f"  Scale: 1:{scale_denominator_used:,.0f}")
            print(f"  Model width:  {model_width_mm:.1f} mm")
            print(f"  Model height: {model_height_mm:.1f} mm")

        # For MultiPolygon, make one STL containing all parts.
        all_vertices = []
        all_faces = []
        vertex_offset = 0

        for part_id, poly in enumerate(polygon_parts(geom)):
            top_vertices, top_faces, *_ = make_grid_surface_from_mask(
                src=src,
                polygon=poly,
                xy_scale=xy_scale,
                z_exaggeration=z_exaggeration,
                step=step,
            )

            solid_vertices, solid_faces = add_bottom_and_boundary_walls(
                vertices=top_vertices,
                faces=top_faces,
                base_thickness_mm=base_thickness_mm,
            )

            all_vertices.append(solid_vertices)
            all_faces.append(solid_faces + vertex_offset)

            vertex_offset += len(solid_vertices)

        vertices = np.vstack(all_vertices)
        faces = np.vstack(all_faces)

        mesh = trimesh.Trimesh(
            vertices=vertices,
            faces=faces,
            process=True,
        )

        mesh.export(output_stl)

        print(f"Wrote: {output_stl}")
        print(f"Vertices: {len(mesh.vertices):,}")
        print(f"Faces: {len(mesh.faces):,}")
        print(f"Watertight: {mesh.is_watertight}")

    return output_stl