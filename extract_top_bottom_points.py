#!/usr/bin/env python3
"""Extract the highest and lowest reference point of every pylon from a classified LiDAR cloud.

For every pylon point in a vector layer the tool finds the matching pylon cloud
in the LAS/LAZ tiles, decides whether it is a *lattice tower*, a *portal pylon*
(two legs), or a *monopole* from the 3D geometry of its mid-section, and then
computes:

* top point    - class CLASS_TOP_LATTICE (41) for lattice towers,
                 class CLASS_TOP_NON_LATTICE (40) for monopoles and portal pylons
* bottom point - lowest ground point under the pylon
                 (class CLASS_BASE_STRAIN = 42 for ON/strain pylons when `pylon_type` is present,
                  class CLASS_BASE_SUSPENSION = 43 otherwise)

Output (in <line>/top_bottom_points/):
    top_bottom_<tile>.las     point cloud with the generated reference points
    pylon_heights.txt         tab-separated report (pylon id, class, XY, Z, height)

Expected layout (either a single line folder, or a root folder containing multiple lines):
    <line>/point_clouds/   *.las / *.laz  (pylon clouds already classified)
    <line>/vectors/        *.shp          (point layer, one point per pylon)

Usage:
    python extract_top_bottom_points.py <project_or_root_dir> [--verbose]
"""
import argparse
import glob
import os

import geopandas as gpd
import laspy
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

# ==============================================================================
# CONFIGURATION  (the class numbers are an example scheme - adjust to your project)
# ==============================================================================
CLASS_GROUND = 2             # ground class used for Z_BOTTOM extraction
CLASS_EXTERNAL_PYLON = 46    # pylon outside the project scope -> only the top point is generated
CLASS_PYLON = 45             # pylon in the project scope      -> top and bottom points are generated
PYLON_CLASSES = [CLASS_EXTERNAL_PYLON, CLASS_PYLON]

CLASS_TOP_NON_LATTICE = 40   # generated top point: monopole or portal pylon
CLASS_TOP_LATTICE = 41       # generated top point: lattice tower
CLASS_BASE_STRAIN = 42       # generated bottom point: strain / angle pylon (ON)
CLASS_BASE_SUSPENSION = 43   # generated bottom point: suspension pylon (P) / default

FIELD_PYLON_ID = "pylon_id"      # attribute holding the pylon number (case-insensitive)
FIELD_PYLON_TYPE = "pylon_type"  # optional attribute ("ON" vs "P") for base class selection
FOLDER_POINT_CLOUDS = "point_clouds"
FOLDER_VECTORS = "vectors"
FOLDER_OUT = "top_bottom_points"

SEARCH_RADIUS = 8.0          # [m] radius around the vector point for the pylon cloud
GROUND_SEARCH_RADIUS = 6.0   # [m] radius used to collect ground points around the pylon
GROUND_RADIUS = 2.5          # [m] local radius under the computed base XY
MIN_PYLON_POINTS = 5         # minimum cloud points needed to analyse a pylon

# Lattice-tower detection (mid-section = 30-60 % of the pylon height)
LATTICE_MIN_WIDTH = 1.4      # [m] min extent in both X and Y
LATTICE_MIN_DENSITY = 2.5    # [points / m3] inside the mid-section bounding box
LATTICE_MAX_ASPECT = 1.8     # max long/short side ratio of the mid-section
LATTICE_CAP_DEPTH = 0.35     # [m] "cap" thickness measured from the highest point
PORTAL_MIN_WIDTH = 1.8       # [m] mid-section span wider than this (with 2 separate legs) -> portal
# ==============================================================================


def lowest_ground_z(xs, ys, zs, cx, cy, fallback):
    """Lowest ground Z near (cx, cy), expanding radius if local point density is sparse."""
    if len(zs) == 0:
        return fallback
    d2 = (xs - cx) ** 2 + (ys - cy) ** 2
    for rad in (GROUND_RADIUS, GROUND_SEARCH_RADIUS):
        near = d2 <= rad ** 2
        if np.any(near):
            return float(np.min(zs[near]))
    return float(np.min(zs))


def is_lattice_tower(lx, ly, lz, z_min, h_total):
    """Decide lattice tower vs. monopole/portal from the 3D density of the mid-section."""
    mid = (lz > z_min + 0.3 * h_total) & (lz < z_min + 0.6 * h_total)
    if np.sum(mid) <= 15:
        return False

    mx, my, mz = lx[mid], ly[mid], lz[mid]
    dx = float(np.percentile(mx, 98) - np.percentile(mx, 2))
    dy = float(np.percentile(my, 98) - np.percentile(my, 2))
    dz = float(np.percentile(mz, 98) - np.percentile(mz, 2))
    volume = dx * dy * dz
    density = len(mz) / volume if volume > 0 else 0.0

    if dx > LATTICE_MIN_WIDTH and dy > LATTICE_MIN_WIDTH and density > LATTICE_MIN_DENSITY:
        aspect = max(dx, dy) / min(dx, dy) if min(dx, dy) > 0 else 999.0
        return aspect < LATTICE_MAX_ASPECT
    return False


def is_portal_pylon(lx, ly, lz, z_min, h_total, ref_x, ref_y):
    """Detect two-legged portal pylon from the mid-section (30-60 % height), ignoring crossarms."""
    mid = (lz > z_min + 0.3 * h_total) & (lz < z_min + 0.6 * h_total)
    if np.sum(mid) < 12:
        return False

    mx, my = lx[mid], ly[mid]
    dx = float(np.percentile(mx, 98) - np.percentile(mx, 2))
    dy = float(np.percentile(my, 98) - np.percentile(my, 2))
    span = max(dx, dy)
    if span <= PORTAL_MIN_WIDTH:
        return False

    # A true portal pylon has two distinct legs separated by an empty gap in the middle
    coords = mx if dx >= dy else my
    center = ref_x if dx >= dy else ref_y
    near_center = np.abs(coords - center) < 0.35
    left_leg = coords < center - 0.6
    right_leg = coords > center + 0.6
    return (np.sum(left_leg) >= 5) and (np.sum(right_leg) >= 5) and (np.sum(near_center) <= 2)


def top_of_portal(sx, sy, sz, ref_x, ref_y):
    """Portal pylon (two legs): midpoint between the highest point of each leg."""
    dx = np.max(sx) - np.min(sx)
    dy = np.max(sy) - np.min(sy)
    if dx > dy:
        a, b = sx < ref_x, sx >= ref_x
    else:
        a, b = sy < ref_y, sy >= ref_y
    if np.sum(a) == 0 or np.sum(b) == 0:
        return ref_x, ref_y
    ia = np.argmax(sz[a])
    ib = np.argmax(sz[b])
    tx = (sx[a][ia] + sx[b][ib]) / 2.0
    ty = (sy[a][ia] + sy[b][ib]) / 2.0
    return tx, ty


def center_of_portal_slice(sx, sy, ref_x, ref_y):
    """Two-legged portal pylon: midpoint between the median XY centers of both legs."""
    dx = np.max(sx) - np.min(sx)
    dy = np.max(sy) - np.min(sy)
    if dx > dy:
        a, b = sx < ref_x, sx >= ref_x
    else:
        a, b = sy < ref_y, sy >= ref_y
    if np.sum(a) == 0 or np.sum(b) == 0:
        return ref_x, ref_y
    tx = (float(np.median(sx[a])) + float(np.median(sx[b]))) / 2.0
    ty = (float(np.median(sy[a])) + float(np.median(sy[b]))) / 2.0
    return tx, ty


def analyze_pylon(lx_s, ly_s, lz_s, gx_all, gy_all, gz_all, ref_pt, pylon_type=None):
    """Analyse one pylon.

    lx_s/ly_s/lz_s     - points of the pylon cloud
    gx_all/...         - ground points near the pylon (used for Z_BOTTOM)
    ref_pt             - (x, y) of the vector point (surveyed pylon base)
    pylon_type         - optional "ON" (strain) or "P" (suspension)

    Returns ((top_x, top_y, top_z, top_class), (bottom_x, bottom_y, bottom_z, bottom_class))
    or None when the cloud is too small.
    """
    lx_s, ly_s, lz_s = np.asarray(lx_s), np.asarray(ly_s), np.asarray(lz_s)
    gx_all, gy_all, gz_all = np.asarray(gx_all), np.asarray(gy_all), np.asarray(gz_all)
    ref_x, ref_y = float(ref_pt[0]), float(ref_pt[1])

    if len(lz_s) < 10:
        return None

    base_class = (
        CLASS_BASE_STRAIN
        if (pylon_type is not None and str(pylon_type).strip().upper() == "ON")
        else CLASS_BASE_SUSPENSION
    )

    top_z = float(np.max(lz_s))
    z_min = lowest_ground_z(gx_all, gy_all, gz_all, ref_x, ref_y, float(np.min(lz_s)))
    h_total = top_z - z_min
    if h_total <= 0:
        h_total = 10.0

    if is_lattice_tower(lx_s, ly_s, lz_s, z_min, h_total):
        # Lattice tower: centre of the 2D bounding box of the top "cap".
        top_class = CLASS_TOP_LATTICE
        cap = (lz_s > top_z - LATTICE_CAP_DEPTH) & (lz_s <= top_z + 0.5)
        if np.sum(cap) > 3:
            tx = (float(np.min(lx_s[cap])) + float(np.max(lx_s[cap]))) / 2.0
            ty = (float(np.min(ly_s[cap])) + float(np.max(ly_s[cap]))) / 2.0
        else:
            tx, ty = ref_x, ref_y

        # Bottom XY: centre of the mid-lower leg slice (30-50 % height, safely above dense vegetation).
        legs = (lz_s >= z_min + 0.30 * h_total) & (lz_s <= z_min + 0.50 * h_total)
        if np.sum(legs) > 5:
            bx = float((np.max(lx_s[legs]) + np.min(lx_s[legs])) / 2.0)
            by = float((np.max(ly_s[legs]) + np.min(ly_s[legs])) / 2.0)
        else:
            bx, by = ref_x, ref_y

    elif is_portal_pylon(lx_s, ly_s, lz_s, z_min, h_total, ref_x, ref_y):
        # Two-legged portal pylon: top from the cloud, bottom anchored to the surveyed vector point.
        top_class = CLASS_TOP_NON_LATTICE
        near_top = (lz_s > top_z - 0.8) & (lz_s <= top_z + 0.5)
        if np.any(near_top):
            tx, ty = center_of_portal_slice(lx_s[near_top], ly_s[near_top], ref_x, ref_y)
        else:
            tx, ty = ref_x, ref_y

        bx, by = ref_x, ref_y

    else:
        # Single monopole: bottom anchored to the vector point (immune to dense ground vegetation),
        # top XY extracted from the upper shaft cap above the crossarms.
        top_class = CLASS_TOP_NON_LATTICE
        bx, by = ref_x, ref_y

        near_top = (lz_s > top_z - 0.5) & ((lx_s - bx) ** 2 + (ly_s - by) ** 2 <= 2.5 ** 2)
        if np.any(near_top):
            tx = float(np.median(lx_s[near_top]))
            ty = float(np.median(ly_s[near_top]))
        else:
            tx, ty = bx, by

    bottom_z = lowest_ground_z(gx_all, gy_all, gz_all, bx, by, float(np.min(lz_s)))
    return (float(tx), float(ty), top_z, top_class), (float(bx), float(by), bottom_z, base_class)


def load_pylon_points(vector_dir):
    """Read all point layers in `vector_dir` -> list of (pylon_id, pylon_type, x, y)."""
    # Avoid loading the same shapefile twice on case-insensitive filesystems (e.g. Windows)
    shp_files = sorted(set(
        glob.glob(os.path.join(vector_dir, "*.shp")) +
        glob.glob(os.path.join(vector_dir, "*.SHP"))
    ))
    if not shp_files:
        return []
    gdf = pd.concat([gpd.read_file(f) for f in shp_files], ignore_index=True)
    gdf = gdf[gdf.geometry.geom_type == "Point"]
    id_col = next((c for c in gdf.columns if c.lower() == FIELD_PYLON_ID), None)
    type_col = next((c for c in gdf.columns if c.lower() == FIELD_PYLON_TYPE), None)

    # Remove duplicate pylon entries (by ID if available, otherwise by rounded XY coordinates)
    if id_col:
        gdf = gdf.drop_duplicates(subset=[id_col])
    else:
        gdf["_x"] = gdf.geometry.x.round(2)
        gdf["_y"] = gdf.geometry.y.round(2)
        gdf = gdf.drop_duplicates(subset=["_x", "_y"])

    return [
        (
            row[id_col] if id_col else "unknown",
            row[type_col] if type_col else None,
            row.geometry.x,
            row.geometry.y,
        )
        for _, row in gdf.iterrows()
    ]


def process_line(project_dir, verbose=False):
    pc_dir = os.path.join(project_dir, FOLDER_POINT_CLOUDS)
    vec_dir = os.path.join(project_dir, FOLDER_VECTORS)
    if not (os.path.isdir(pc_dir) and os.path.isdir(vec_dir)):
        print(f"Skipped {os.path.basename(project_dir)}: missing {FOLDER_POINT_CLOUDS} or {FOLDER_VECTORS} folder.")
        return

    out_dir = os.path.join(project_dir, FOLDER_OUT)
    os.makedirs(out_dir, exist_ok=True)

    pylons = load_pylon_points(vec_dir)
    laz_files = glob.glob(os.path.join(pc_dir, "*.la[sz]")) + glob.glob(os.path.join(pc_dir, "*.LA[SZ]"))
    if not pylons or not laz_files:
        print(f"Skipped {os.path.basename(project_dir)}: no pylon points or no LAS/LAZ files found.")
        return

    report = []
    for laz_file in laz_files:
        name = os.path.basename(laz_file)
        print(f"--- {name} ---")
        try:
            las = laspy.read(laz_file)
            x_all, y_all, z_all = np.asarray(las.x), np.asarray(las.y), np.asarray(las.z)
            cls_all = np.asarray(las.classification)

            is_pylon = np.isin(cls_all, PYLON_CLASSES)
            if not np.any(is_pylon):
                continue

            is_ground = cls_all == CLASS_GROUND
            ground_source = is_ground if np.any(is_ground) else np.ones(len(cls_all), dtype=bool)
            ground_global_idx = np.where(ground_source)[0]

            tree_ground = cKDTree(np.c_[x_all[ground_source], y_all[ground_source]])
            tree_pylon = cKDTree(np.c_[x_all[is_pylon], y_all[is_pylon]])
            pylon_global_idx = np.where(is_pylon)[0]

            out_points = []
            for pylon_id, pylon_type, px, py in pylons:
                dist, local = tree_pylon.query([px, py], k=1)
                if dist > SEARCH_RADIUS:
                    continue

                # the class of the nearest pylon point decides how the pylon is handled
                pylon_class = int(cls_all[pylon_global_idx[local]])
                nearby = pylon_global_idx[tree_pylon.query_ball_point([px, py], SEARCH_RADIUS)]
                idx = nearby[cls_all[nearby] == pylon_class]
                if verbose:
                    print(f"   pylon [{pylon_id}]: {len(idx)} pts of class {pylon_class} "
                          f"(distance to vector point {dist:.2f} m)")
                if len(idx) < MIN_PYLON_POINTS:
                    continue

                g_local = tree_ground.query_ball_point([px, py], GROUND_SEARCH_RADIUS)
                ground_idx = ground_global_idx[g_local] if len(g_local) > 0 else np.array([], dtype=int)
                res = analyze_pylon(
                    x_all[idx], y_all[idx], z_all[idx],
                    x_all[ground_idx], y_all[ground_idx], z_all[ground_idx],
                    (px, py),
                    pylon_type=pylon_type,
                )
                if res is None:
                    continue

                (tx, ty, tz, top_cls), (bx, by, bz, base_cls) = res
                out_points.append([tx, ty, tz, top_cls])
                in_scope = pylon_class == CLASS_PYLON
                if in_scope:
                    out_points.append([bx, by, bz, base_cls])

                report.append({
                    "PYLON_ID": pylon_id,
                    "CLOUD_CLASS": pylon_class,
                    "X": round(bx, 2),
                    "Y": round(by, 2),
                    "Z_TOP": round(tz, 2),
                    "Z_BOTTOM": round(bz, 2) if in_scope else None,
                    "HEIGHT": round(tz - bz, 2) if in_scope else None,
                    "FILE": name,
                })

            if out_points:
                arr = np.array(out_points)
                _, first = np.unique(np.round(arr[:, :3], 2), axis=0, return_index=True)
                arr = arr[np.sort(first)]

                header = laspy.LasHeader(point_format=las.header.point_format,
                                         version=las.header.version)
                header.scales, header.offsets = las.header.scales, las.header.offsets
                out = laspy.LasData(header)
                out.x, out.y, out.z = arr[:, 0], arr[:, 1], arr[:, 2]
                out.classification = arr[:, 3].astype(np.uint8)
                out.write(os.path.join(out_dir, f"top_bottom_{os.path.splitext(name)[0]}.las"))

        except Exception as exc:  # keep going with the remaining tiles
            print(f"   ERROR in {name}: {exc}")

    if report:
        df = pd.DataFrame(report)
        df = df.drop_duplicates(subset=["PYLON_ID", "X", "Y"])
        df["_sort"] = pd.to_numeric(df["PYLON_ID"], errors="coerce")
        df = df.sort_values(["_sort", "PYLON_ID"]).drop(columns="_sort")
        df.to_csv(os.path.join(out_dir, "pylon_heights.txt"), sep="\t", index=False)
        print(f"Done. Report and point clouds written to {out_dir}")


def process_root(root_dir, verbose=False):
    entries = os.listdir(root_dir)
    if FOLDER_POINT_CLOUDS in entries or FOLDER_VECTORS in entries:
        lines = [root_dir]
    else:
        lines = sorted(
            os.path.join(root_dir, d) for d in entries
            if os.path.isdir(os.path.join(root_dir, d))
        )
    print(f"Found {len(lines)} line folder(s) to process.\n")
    for line_path in lines:
        print("=" * 70 + f"\n LINE: {os.path.basename(line_path)}\n" + "=" * 70)
        process_line(line_path, verbose=verbose)
        print()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("project_dir", help="a line folder, or a root folder containing several lines")
    parser.add_argument("--verbose", action="store_true", help="print per-pylon details")
    main_args = parser.parse_args()
    process_root(main_args.project_dir, main_args.verbose)
