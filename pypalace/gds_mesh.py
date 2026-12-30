"""
GDS inspection and MeshWell-backed meshing for Palace workflows.

This module implements the GDS path:

1. :func:`inspect_gds` — plot metal ``p*`` or gap ``g*`` ids (``gaps_only``)
2. Optional ``clip=(x1, y1, x2, y2)`` / :func:`clip_polygons` — hard-trim
   oversized ground in layout coordinates before tagging
3. :func:`validate_surface_map` / SurfaceMap — name → polygon ids + attr
4. Optional :func:`validate_gap_map` / GapMap — name → gap ids + attr
5. :func:`mesh_polygons` / :func:`mesh_gds` — MeshWell CAD/mesh with auto
   ``substrate``, ``air``, ``far_field``, plus SurfaceMap metals and optional
   named ``gap_map`` surfaces (no catch-all gap tag; QM auto-ground lives in
   :mod:`pypalace.qm_mesh`)

Length kwargs (substrate, airbox, margin, mesh sizes, …) are always in
**micrometers (µm)** — Palace mesh units when ``L0 = 1e-6``. ``mesh_scale``
only converts GDS/design coordinates into those mesh units (``1`` for µm
GDS, ``0.001`` for nm GDS, ``1000`` for mm / Quantum Metal). ``clip`` uses
**layout/GDS coordinates** (same as ``inspect_gds`` axes), not µm kwargs.

Requires ``meshwell`` and ``gdstk`` (core package dependencies).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from shapely.affinity import scale as shapely_scale
from shapely.geometry import MultiPolygon, Polygon
from shapely.ops import unary_union


def _require_meshwell():
    try:
        import gdstk  # noqa: F401
        from meshwell.orchestrator import generate_mesh
        from meshwell.polyprism import PolyPrism
        from meshwell.polysurface import PolySurface
        from meshwell.resolution import ConstantInField, ThresholdField
    except ImportError as e:
        raise ImportError(
            "GDS meshing requires 'meshwell' and 'gdstk'. "
            "Reinstall pypalace (or: pip install meshwell gdstk)."
        ) from e
    return generate_mesh, PolyPrism, PolySurface, ConstantInField, ThresholdField


def _fill_holes(geom) -> Any:
    """Return exterior-only polygons (MeshWell mesh_order carves interior voids)."""
    parts: list[Polygon] = []
    for p in _flatten_polygons(geom):
        if p.is_empty or p.area <= 0:
            continue
        parts.append(Polygon(list(p.exterior.coords)))
    if not parts:
        return geom
    return parts[0] if len(parts) == 1 else MultiPolygon(parts)


def _min_geometry_gap(geoms: dict[str, Any]) -> float | None:
    """Smallest positive Shapely distance between distinct named geometries."""
    names = list(geoms)
    best: float | None = None
    for i, a in enumerate(names):
        ga = geoms[a]
        if ga is None or getattr(ga, "is_empty", True):
            continue
        for b in names[i + 1 :]:
            gb = geoms[b]
            if gb is None or getattr(gb, "is_empty", True):
                continue
            d = float(ga.distance(gb))
            if d > 0.0 and (best is None or d < best):
                best = d
    return best


# SurfaceMap names whose outer curves are (or become) the domain perimeter.
# A curve ThresholdField on these would refine the whole chip rim out to
# ``refinement_radius`` — especially bad after ``clip=`` with fine ground.
_DOMAIN_PERIMETER_SURFACE_NAMES = frozenset({"ground_plane", "far_field"})


def _owns_domain_perimeter(geom: Any, chip: Polygon, tol: float) -> bool:
    """True when filled ``geom`` exterior hugs most of the chip outer boundary."""
    parts = [p for p in _flatten_polygons(geom) if not p.is_empty and p.area > 0]
    if not parts:
        return False
    filled: list[Polygon] = []
    for p in parts:
        filled.extend(_flatten_polygons(_fill_holes(p)))
    if not filled:
        return False
    outer = unary_union(filled)
    if outer is None or getattr(outer, "is_empty", True):
        return False
    chip_len = float(chip.exterior.length)
    if chip_len <= 0.0:
        return False
    pad = max(float(tol) * 10.0, 1e-9)
    try:
        shared = chip.exterior.buffer(pad).intersection(outer.boundary)
    except Exception:
        return False
    shared_len = float(getattr(shared, "length", 0.0) or 0.0)
    return shared_len >= 0.5 * chip_len


def _use_curve_size_halo(
    name: str,
    geom: Any,
    chip: Polygon,
    tol: float,
) -> bool:
    """Whether a fine surface should get a curve ``ThresholdField`` halo.

    Metals and GapMap surfaces: yes — edge grading bleeds fine size into the
    volume from feature / trench edges. Gap curves matter because
    ``ground_plane`` skips the halo (domain perimeter); without gap fields the
    ground-side CPW wall would not grade.
    Domain-perimeter owners (``ground_plane``, ``far_field``, or any surface
    whose outer ring hugs the chip bbox — typical after ``clip=``): no.
    Face ``ConstantInField`` still applies either way.
    """
    if name in _DOMAIN_PERIMETER_SURFACE_NAMES:
        return False
    if geom is not None and _owns_domain_perimeter(geom, chip, tol):
        return False
    return True


# Smooth radial grade dh/dr used when ``refinement_radius`` is omitted.
# DistMax = (h_vol - h_min) / slope, matching the EPR edge-graded recipe.
_DEFAULT_GRADING_SLOPE = 0.30
_CORNER_SIZE_FACTOR = 0.65
_QUALITY_KAPPA_MAX = 50.0
_QUALITY_KAPPA_P99 = 8.0


def _halo_distmax(
    h_min: float,
    h_vol: float,
    grading_slope: float,
    refinement_radius: float | None,
) -> float:
    """Distance over which a size field grows from ``h_min`` to ``h_vol``.

    Explicit ``refinement_radius`` wins (legacy DistMax). Otherwise use the
    slope: a gentler grade than the old fixed 150 µm default when the size
    jump is large.
    """
    if refinement_radius is not None:
        return float(refinement_radius)
    slope = float(grading_slope)
    if slope <= 0.0:
        raise ValueError("grading_slope must be > 0")
    return max(float(h_min), (float(h_vol) - float(h_min)) / slope)


def _report_mesh_quality(mesh_path: str | Path, *, quality_gate: bool) -> None:
    """Print Palace/MFEM κ summary; optionally fail the quality gate."""
    from .meshing import Mesh

    summary = Mesh.mesh_quality(mesh_path)
    row = summary.iloc[0]
    kappa_max = float(row["kappa_max"])
    kappa_p99 = float(row["kappa_p99"])
    print(
        "mesh quality: n_tets={:.0f}  kappa p50/p99/max = {:.2f}/{:.2f}/{:.1f}  "
        "h_min/h_max = {:.3g}/{:.3g}".format(
            float(row["n_tets"]),
            float(row["kappa_p50"]),
            kappa_p99,
            kappa_max,
            float(row["h_min"]),
            float(row["h_max"]),
        )
    )
    failed = kappa_max >= _QUALITY_KAPPA_MAX or kappa_p99 >= _QUALITY_KAPPA_P99
    if failed:
        msg = (
            "mesh quality gate: kappa_max={:.1f} (limit {:.0f}), "
            "kappa_p99={:.2f} (limit {:.0f}). "
            "Inspect worst tets with Mesh.mesh_quality(..., return_elements=True)."
        ).format(kappa_max, _QUALITY_KAPPA_MAX, kappa_p99, _QUALITY_KAPPA_P99)
        if quality_gate:
            raise RuntimeError(msg)
        print("warning: " + msg)


def _flatten_polygons(geom) -> list[Polygon]:
    """Return individual non-empty Polygon objects from a Shapely geometry."""
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom] if not geom.is_empty else []
    if isinstance(geom, MultiPolygon):
        return [p for p in geom.geoms if not p.is_empty]
    if hasattr(geom, "geoms"):
        out: list[Polygon] = []
        for g in geom.geoms:
            out.extend(_flatten_polygons(g))
        return out
    return []


def _dedupe_ring(coords, tol: float) -> list[tuple[float, float]]:
    """Drop consecutive near-duplicate vertices; keep a closed ring if possible."""
    if not coords:
        return []
    pts = [(float(x), float(y)) for x, y in coords]
    # Drop closing duplicate for processing
    if len(pts) >= 2 and pts[0] == pts[-1]:
        pts = pts[:-1]
    cleaned: list[tuple[float, float]] = []
    for x, y in pts:
        if not cleaned:
            cleaned.append((x, y))
            continue
        if abs(x - cleaned[-1][0]) <= tol and abs(y - cleaned[-1][1]) <= tol:
            continue
        cleaned.append((x, y))
    if len(cleaned) >= 3:
        if abs(cleaned[0][0] - cleaned[-1][0]) > tol or abs(cleaned[0][1] - cleaned[-1][1]) > tol:
            cleaned.append(cleaned[0])
        elif cleaned[0] != cleaned[-1]:
            cleaned.append(cleaned[0])
    return cleaned


def _clean_polygon(poly: Polygon, snap: float | None = None) -> list[Polygon]:
    """
    Repair GDS polygons that commonly break OpenCASCADE wires.

    - make_valid / buffer(0)
    - remove duplicate consecutive vertices
    - optional grid snap via shapely.set_precision
    - enforce exterior CCW / hole CW orientation
    """
    import shapely
    from shapely import make_valid
    from shapely.geometry.polygon import orient

    if poly is None or poly.is_empty:
        return []

    geom = poly
    if not geom.is_valid:
        try:
            geom = make_valid(geom)
        except Exception:
            geom = geom.buffer(0)

    cleaned: list[Polygon] = []
    for p in _flatten_polygons(geom):
        if p.is_empty or p.area <= 0:
            continue
        # Local tolerance from polygon size if snap not provided
        minx, miny, maxx, maxy = p.bounds
        span = max(maxx - minx, maxy - miny, 1e-12)
        tol = float(snap) if snap != None else max(1e-12, 1e-9 * span)

        ext = _dedupe_ring(list(p.exterior.coords), tol)
        if len(ext) < 4:
            continue
        holes = []
        for interior in p.interiors:
            hole = _dedupe_ring(list(interior.coords), tol)
            if len(hole) >= 4:
                holes.append(hole)
        try:
            q = Polygon(ext, holes)
        except Exception:
            continue
        if not q.is_valid:
            q = q.buffer(0)
        if snap != None and snap > 0:
            try:
                q = shapely.set_precision(q, grid_size=float(snap), mode="pointwise")
            except Exception:
                pass
        for r in _flatten_polygons(q):
            if r.is_empty or r.area <= 0:
                continue
            try:
                r = orient(r, sign=1.0)
            except Exception:
                pass
            cleaned.append(r)
    return cleaned


def _drop_covered_holes(geom, others, cover_frac: float = 0.98) -> Any:
    """
    Drop holes already represented by other SurfaceMap metals.

    GDS ground planes often include cutouts that nearly match island polygons.
    Emitting both the hole wire and the island PolySurface creates coincident
    OpenCASCADE edges that frequently fail with ``Could not fix wire``.

    Only near-duplicate cutouts are removed (default ``cover_frac=0.98``).
    A lower threshold would also delete real CPW trenches that merely contain
    islands, which then get filled and tagged as ground.
    """
    parts: list[Polygon] = []
    others_ok = others is not None and not getattr(others, "is_empty", True)
    for p in _flatten_polygons(geom):
        if not p.interiors or not others_ok:
            parts.append(p)
            continue
        keep_holes = []
        for interior in p.interiors:
            hole = Polygon(interior)
            if hole.is_empty or hole.area <= 0:
                continue
            covered = hole.intersection(others)
            covered_area = float(getattr(covered, "area", 0.0) or 0.0)
            if covered_area >= cover_frac * float(hole.area):
                continue
            keep_holes.append(interior)
        parts.append(Polygon(list(p.exterior.coords), keep_holes))
    if not parts:
        return geom
    return parts[0] if len(parts) == 1 else MultiPolygon(parts)


def normalize_gds_layers(layers: Any) -> list[tuple[int, int]]:
    """
    Normalize GDS ``(layer, datatype)`` specs to a non-empty list of pairs.

    Accepts ``[(1, 0), (2, 0)]`` (preferred) or a single pair ``(1, 0)``.
    Duplicates are dropped (first wins). ``None`` is not valid here — pass
    ``layers=None`` into :func:`load_gds_polygons` / :func:`inspect_gds` /
    :func:`mesh_gds` to mean **all layers** in the cell.
    """
    if layers is None:
        raise ValueError(
            "layers=None means 'all layers' at the load/inspect/mesh API; "
            "normalize_gds_layers requires an explicit layer list"
        )

    def _as_pair(item: Any, *, label: str) -> tuple[int, int]:
        if not isinstance(item, (tuple, list)) or len(item) != 2:
            raise ValueError(
                f"{label} must be (layer, datatype) pairs; got {item!r}"
            )
        try:
            return (int(item[0]), int(item[1]))
        except (TypeError, ValueError) as e:
            raise ValueError(
                f"{label} entries must be integer (layer, datatype); got {item!r}"
            ) from e

    # Single pair: layers=(1, 0) → [(1, 0)]
    if (
        isinstance(layers, (tuple, list))
        and len(layers) == 2
        and not isinstance(layers[0], (tuple, list))
        and not isinstance(layers[1], (tuple, list))
    ):
        return [_as_pair(layers, label="layers")]

    if not isinstance(layers, (tuple, list)) or len(layers) == 0:
        raise ValueError(
            "layers must be a non-empty sequence of (layer, datatype) pairs, "
            "e.g. [(1, 0)] or [(1, 0), (2, 0)], or None for all layers"
        )

    out: list[tuple[int, int]] = []
    seen: set[tuple[int, int]] = set()
    for item in layers:
        pair = _as_pair(item, label="layers")
        if pair in seen:
            continue
        seen.add(pair)
        out.append(pair)
    if not out:
        raise ValueError("layers must contain at least one (layer, datatype) pair")
    return out


def _open_gds_cell(gds_file: str | Path, cell_name: str | None = None):
    """Read a GDS and return the selected cell (top-level if ``cell_name`` omitted)."""
    import gdstk

    library = gdstk.read_gds(str(gds_file))
    if cell_name:
        cell = next((c for c in library.cells if c.name == cell_name), None)
        if cell is None:
            raise ValueError(f"Cell {cell_name!r} not found in {gds_file}")
        return cell
    tops = library.top_level()
    if not tops:
        raise ValueError(f"No top-level cell found in {gds_file}")
    return tops[0]


def discover_gds_layers(cell) -> list[tuple[int, int]]:
    """Return sorted unique ``(layer, datatype)`` pairs present on a gdstk cell."""
    pairs: set[tuple[int, int]] = set()
    for polygon in cell.polygons:
        pairs.add((int(polygon.layer), int(polygon.datatype)))
    for path in getattr(cell, "paths", []):
        try:
            path_layer = path.layers[0] if hasattr(path, "layers") else path.layer
            path_dtype = (
                path.datatypes[0] if hasattr(path, "datatypes") else path.datatype
            )
        except Exception:
            continue
        pairs.add((int(path_layer), int(path_dtype)))
    return sorted(pairs)


def resolve_gds_layers(
    gds_file: str | Path,
    layers: Any = None,
    cell_name: str | None = None,
) -> list[tuple[int, int]]:
    """
    Resolve ``layers`` for a GDS cell.

    ``None`` → every ``(layer, datatype)`` present on the cell (sorted).
    Otherwise → :func:`normalize_gds_layers`.
    """
    _require_meshwell()
    if layers is None:
        return discover_gds_layers(_open_gds_cell(gds_file, cell_name))
    return normalize_gds_layers(layers)


def normalize_clip_window(clip: Any) -> tuple[float, float, float, float]:
    """
    Normalize a layout-coordinate clip window to ``(xmin, ymin, xmax, ymax)``.

    Accepted forms (same units as ``inspect_gds`` axes / GDS coords):

    - ``(x1, y1, x2, y2)`` — **main API**: absolute corners
    - ``((cx, cy), span)`` — square half-span (same idea as view ``crop``)
    - ``((cx, cy), (span_x, span_y))`` — rectangular half-spans
    """
    if clip is None:
        raise ValueError("clip must not be None")

    if (
        isinstance(clip, (tuple, list))
        and len(clip) == 4
        and all(isinstance(v, (int, float, np.floating, np.integer)) for v in clip)
    ):
        xmin, ymin, xmax, ymax = (float(v) for v in clip)
        if xmin > xmax:
            xmin, xmax = xmax, xmin
        if ymin > ymax:
            ymin, ymax = ymax, ymin
    elif isinstance(clip, (tuple, list)) and len(clip) == 2:
        a, b = clip
        if not (isinstance(a, (tuple, list)) and len(a) == 2):
            raise ValueError(
                "clip must be (x1, y1, x2, y2), "
                "((cx, cy), span), or ((cx, cy), (span_x, span_y))"
            )
        cx, cy = float(a[0]), float(a[1])
        if isinstance(b, (int, float, np.floating, np.integer)):
            half = float(b)
            if half <= 0:
                raise ValueError("clip span must be positive")
            xmin, xmax = cx - half, cx + half
            ymin, ymax = cy - half, cy + half
        elif (
            isinstance(b, (tuple, list))
            and len(b) == 2
            and all(isinstance(v, (int, float, np.floating, np.integer)) for v in b)
        ):
            sx, sy = float(b[0]), float(b[1])
            if sx <= 0 or sy <= 0:
                raise ValueError("clip half-spans must be positive")
            xmin, xmax = cx - sx, cx + sx
            ymin, ymax = cy - sy, cy + sy
        else:
            raise ValueError(
                "clip must be (x1, y1, x2, y2), "
                "((cx, cy), span), or ((cx, cy), (span_x, span_y))"
            )
    else:
        raise ValueError(
            "clip must be (x1, y1, x2, y2), "
            "((cx, cy), span), or ((cx, cy), (span_x, span_y))"
        )

    if xmax <= xmin or ymax <= ymin:
        raise ValueError(
            f"clip window must have positive size, got "
            f"xmin={xmin}, ymin={ymin}, xmax={xmax}, ymax={ymax}"
        )
    return (xmin, ymin, xmax, ymax)


def clip_window_from_polygons(
    polygons: list[Polygon],
    poly_ids: list[int] | int | None = None,
    *,
    pad: float = 0.0,
) -> tuple[float, float, float, float]:
    """
    Build a clip window from selected polygon bounds (+ pad).

    ``pad`` is in the same layout units as the polygons (GDS coords).
    ``poly_ids=None`` uses every polygon (tight chip bbox + pad).

    Convenience helper if you already know seed ``p*`` ids; the main crop
    API is still ``clip=(x1, y1, x2, y2)`` on inspect / mesh.
    """
    if not polygons:
        raise ValueError("polygons must be non-empty")
    if poly_ids is None:
        ids = list(range(len(polygons)))
    elif isinstance(poly_ids, (int, np.integer)):
        ids = [int(poly_ids)]
    else:
        ids = [int(i) for i in poly_ids]
    if not ids:
        raise ValueError("poly_ids must select at least one polygon")

    xs: list[float] = []
    ys: list[float] = []
    for i in ids:
        if i < 0 or i >= len(polygons):
            raise ValueError(f"poly id {i} out of range [0, {len(polygons)})")
        minx, miny, maxx, maxy = polygons[i].bounds
        xs.extend([minx, maxx])
        ys.extend([miny, maxy])

    pad = float(pad)
    if pad < 0:
        raise ValueError("pad must be >= 0")
    return (
        float(min(xs) - pad),
        float(min(ys) - pad),
        float(max(xs) + pad),
        float(max(ys) + pad),
    )


def clip_polygons(
    polygons: list[Polygon],
    clip: Any,
) -> list[Polygon]:
    """
    Hard-clip metals with a rectangular window (Shapely intersection).

    Main window form: ``clip=(x1, y1, x2, y2)`` in layout / GDS coordinates
    (same as ``inspect_gds`` axes — not the µm mesh kwargs).

    Cut edges are blunt closed polygon sides on the window boundary — no
    special line capping. Choose the box so cuts fall in boring ground when
    possible. A future ``clip_seal`` may add an optional ground frame; it is
    not applied here.

    Result is re-sorted with the same stable key family as
    :func:`load_gds_polygons`, so ``p*`` ids from :func:`inspect_gds` after
    the same ``clip`` match :func:`mesh_gds`.
    """
    from shapely.geometry import box as shapely_box

    xmin, ymin, xmax, ymax = normalize_clip_window(clip)
    window = shapely_box(xmin, ymin, xmax, ymax)
    out: list[Polygon] = []
    for poly in polygons:
        if poly is None or getattr(poly, "is_empty", True):
            continue
        cut = poly.intersection(window)
        for part in _flatten_polygons(cut):
            for cleaned in _clean_polygon(part):
                if cleaned.is_empty or cleaned.area <= 0:
                    continue
                out.append(cleaned)

    def sort_key(p: Polygon):
        c = p.centroid
        return (float(c.x), float(c.y), float(p.area))

    out.sort(key=sort_key)
    return out


def _resolve_loaded_polygons(
    polys: list[Polygon],
    *,
    clip: Any = None,
    clip_to_polygons: list[int] | int | None = None,
    clip_pad: float = 0.0,
) -> list[Polygon]:
    """Apply optional hard clip / clip_to_polygons to a loaded poly list."""
    if clip is not None and clip_to_polygons is not None:
        raise ValueError("Use only one of clip or clip_to_polygons")
    if clip_to_polygons is not None:
        clip = clip_window_from_polygons(
            polys, clip_to_polygons, pad=clip_pad
        )
    elif clip is not None and float(clip_pad) != 0.0:
        raise ValueError("clip_pad is only used with clip_to_polygons")
    if clip is None:
        return polys
    clipped = clip_polygons(polys, clip)
    if not clipped:
        raise ValueError(
            "clip removed every polygon — widen the window / pad, or check "
            "units (clip uses layout/GDS coordinates, same as inspect_gds axes)"
        )
    return clipped


def load_gds_polygons(
    gds_file: str | Path,
    layers: Any = None,
    cell_name: str | None = None,
    *,
    clip: Any = None,
    clip_to_polygons: list[int] | int | None = None,
    clip_pad: float = 0.0,
) -> list[Polygon]:
    """
    Load polygons from one or more GDS layers as a stable-ordered list.

    All selected layers are merged onto one plane (same z=0 metal plane in
    :func:`mesh_gds`). Polygons are kept separate (not unioned), so
    overlapping shapes such as a JJ on an island remain distinct for
    SurfaceMap tagging.

    Parameters
    ----------
    layers :
        Sequence of ``(layer, datatype)`` pairs, e.g. ``[(1, 0)]`` or
        ``[(1, 0), (2, 0)]``. ``None`` (default) loads **all** layers
        present in the cell. A single pair ``(1, 0)`` is also accepted.
    clip :
        Optional hard-clip window in **layout/GDS coordinates**. Main form
        ``(x1, y1, x2, y2)``; also ``((cx, cy), span)`` or
        ``((cx, cy), (span_x, span_y))``. Shapely-intersects every metal
        (trims oversized ground).
    clip_to_polygons :
        Optional shortcut: build ``clip`` from the bbox of these **pre-clip**
        ``p*`` ids plus ``clip_pad``. Prefer an explicit ``(x1, y1, x2, y2)``
        when you know the window.
    clip_pad :
        Extra pad around ``clip_to_polygons`` in layout/GDS units.

    Order is by ``(centroid_x, centroid_y, area, layer, datatype)`` so ids
    stay stable across reloads for the same layer set (+ same clip).
    """
    from shapely.geometry import Polygon as ShapelyPolygon

    # Ensure meshwell/gdstk are importable early for a clear error message.
    _require_meshwell()

    cell = _open_gds_cell(gds_file, cell_name)
    layer_list = (
        discover_gds_layers(cell)
        if layers is None
        else normalize_gds_layers(layers)
    )
    wanted = set(layer_list)

    # (polygon, layer, datatype) — layer/datatype kept for stable sort ties.
    tagged: list[tuple[Polygon, int, int]] = []

    def _consume_points(points, layer_num: int, datatype: int) -> None:
        pts = [(float(x), float(y)) for x, y in points]
        if len(pts) < 3:
            return
        poly = ShapelyPolygon(pts)
        for cleaned in _clean_polygon(poly):
            tagged.append((cleaned, layer_num, datatype))

    for polygon in cell.polygons:
        pair = (int(polygon.layer), int(polygon.datatype))
        if pair not in wanted:
            continue
        _consume_points(polygon.points, pair[0], pair[1])

    # Paths on the same layers (common in some GDS exports)
    for path in getattr(cell, "paths", []):
        try:
            path_layer = path.layers[0] if hasattr(path, "layers") else path.layer
            path_dtype = path.datatypes[0] if hasattr(path, "datatypes") else path.datatype
        except Exception:
            continue
        pair = (int(path_layer), int(path_dtype))
        if pair not in wanted:
            continue
        try:
            for poly in path.to_polygons():
                _consume_points(poly.points, pair[0], pair[1])
        except Exception:
            continue

    def sort_key(item: tuple[Polygon, int, int]):
        p, layer_num, datatype = item
        c = p.centroid
        return (float(c.x), float(c.y), float(p.area), layer_num, datatype)

    tagged.sort(key=sort_key)
    polys = [p for p, _layer, _dtype in tagged]
    # clip_to_polygons ids refer to the unclipped list — resolve after load.
    if clip_to_polygons is not None:
        return _resolve_loaded_polygons(
            polys,
            clip_to_polygons=clip_to_polygons,
            clip_pad=clip_pad,
        )
    return _resolve_loaded_polygons(polys, clip=clip)


def validate_surface_map(
    surface_map: dict,
    n_polygons: int | None = None,
) -> dict[str, dict]:
    """
    Normalize and validate a SurfaceMap dict.

    Accepted forms per entry:

    - ``{"polygons": [0, 1], "attr": 3}``
    - ``{"polygons": [0, 1], "attr": 3, "union": True}``
    - ``{"polygons": 0, "attr": 3}``
    - ``[0, 1]`` (attr auto-assigned later by caller if missing)

    ``union=True`` (dict entries only) Shapely-merges those polygon ids
    into as few faces as possible before MeshWell (touching bank pieces
    become one ground face). Default ``False`` keeps one PolySurface per
    piece so intentionally disjoint metals stay separate.

    Returns a normalized
    ``{name: {"polygons": [int, ...], "attr": int|None, "union": bool}}``.
    """
    if not isinstance(surface_map, dict) or len(surface_map) == 0:
        raise ValueError("surface_map must be a non-empty dict of name → tagging entry")

    normalized: dict[str, dict] = {}
    used_polys: dict[int, str] = {}
    used_attrs: dict[int, str] = {}

    for name, entry in surface_map.items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError(f"SurfaceMap keys must be non-empty strings, got {name!r}")
        if name in (
            "substrate",
            "air",
            "air_below",
            "far_field",
            "dielectric_gap",
            "z0_background",
        ):
            raise ValueError(
                f"SurfaceMap name {name!r} is reserved "
                "(substrate/air/far_field are auto-tagged; "
                "dielectric_gap/z0_background are internal)"
            )

        union = False
        if isinstance(entry, (list, tuple, set)):
            poly_ids = list(entry)
            attr = None
        elif isinstance(entry, dict):
            if "polygons" not in entry:
                raise ValueError(
                    f"SurfaceMap[{name!r}] dict must include 'polygons'"
                )
            polys = entry["polygons"]
            if isinstance(polys, (int, np.integer)):
                poly_ids = [int(polys)]
            else:
                poly_ids = list(polys)
            attr = entry.get("attr", None)
            if attr is not None:
                attr = int(attr)
            if "union" in entry:
                union = bool(entry["union"])
        else:
            raise ValueError(
                f"SurfaceMap[{name!r}] must be a dict or list of polygon ids"
            )

        if len(poly_ids) == 0:
            raise ValueError(f"SurfaceMap[{name!r}] has empty polygons list")

        clean_ids = []
        for pid in poly_ids:
            pid = int(pid)
            if n_polygons is not None and (pid < 0 or pid >= n_polygons):
                raise ValueError(
                    f"SurfaceMap[{name!r}] polygon id {pid} out of range "
                    f"[0, {n_polygons - 1}]"
                )
            if pid in used_polys:
                raise ValueError(
                    f"Polygon id {pid} is assigned to both "
                    f"{used_polys[pid]!r} and {name!r}"
                )
            used_polys[pid] = name
            clean_ids.append(pid)

        if attr is not None:
            if attr <= 0:
                raise ValueError(
                    f"SurfaceMap[{name!r}] attr must be a positive integer"
                )
            if attr in used_attrs:
                raise ValueError(
                    f"Attribute id {attr} is assigned to both "
                    f"{used_attrs[attr]!r} and {name!r}"
                )
            used_attrs[attr] = name

        normalized[name] = {
            "polygons": clean_ids,
            "attr": attr,
            "union": bool(union),
        }

    return normalized


def assign_missing_attrs(
    surface_map: dict[str, dict],
    start: int = 1,
    *,
    used: set[int] | None = None,
) -> dict[str, dict]:
    """Fill missing ``attr`` values with the next free positive integers.

    ``used`` may seed ids that are already taken outside this map (e.g.
    substrate / air / far_field) so auto-filled attrs skip them.
    """
    taken = {int(a) for a in (used or ())}
    taken |= {
        int(v["attr"]) for v in surface_map.values() if v["attr"] is not None
    }
    next_attr = int(start)
    out = {}
    for name, entry in surface_map.items():
        attr = entry["attr"]
        if attr is None:
            while next_attr in taken:
                next_attr += 1
            attr = next_attr
            taken.add(attr)
            next_attr += 1
        # Preserve polygons- or gaps-based maps (+ optional SurfaceMap union).
        out_entry = {"attr": int(attr)}
        if "polygons" in entry:
            out_entry["polygons"] = list(entry["polygons"])
        if "gaps" in entry:
            out_entry["gaps"] = list(entry["gaps"])
        if "union" in entry:
            out_entry["union"] = bool(entry["union"])
        out[name] = out_entry
    return out


def _geom_sort_key(p: Polygon):
    c = p.centroid
    return (float(c.x), float(c.y), float(p.area))


def enumerate_gap_pieces(polys: list[Polygon]) -> list[Polygon]:
    """
    Stable-ordered interior dielectric-gap pieces: ``tight_bbox − metals``.

    Always uses the metal bounding box with **no** domain margin — chip-margin
    rings from ``mesh_gds(..., margin=...)`` are not nameable gaps. Ids match
    :func:`inspect_gds` (``gaps_only=True``) and :func:`mesh_gds` ``gap_map``.
    """
    if not polys:
        return []
    # Margin-free on purpose: gap_map is for interior voids (CPW trenches, etc.),
    # not the padded domain edge used for far_field / volume extent.
    chip = _chip_bbox(polys, 0.0, 0.0)
    metals = unary_union(polys)
    if metals is None or getattr(metals, "is_empty", False):
        raw = chip
    else:
        raw = chip.difference(metals)
    pieces = [p for p in _flatten_polygons(raw) if not p.is_empty and p.area > 0]
    return sorted(pieces, key=_geom_sort_key)


def validate_gap_map(
    gap_map: dict,
    n_gaps: int | None = None,
    *,
    reserved_names: set[str] | None = None,
) -> dict[str, dict]:
    """
    Normalize a GapMap dict: name → ``{"gaps": [gap_id, ...], "attr": int|None}``.

    Gap ids come from :func:`inspect_gds` with ``gaps_only=True`` /
    :func:`enumerate_gap_pieces` (interior / margin-free).
    """
    if not isinstance(gap_map, dict):
        raise ValueError("gap_map must be a dict of name → tagging entry")
    if len(gap_map) == 0:
        return {}

    reserved = set(reserved_names or ())
    reserved.update(
        {
            "substrate",
            "air",
            "air_below",
            "far_field",
            "dielectric_gap",
            "z0_background",
        }
    )
    normalized: dict[str, dict] = {}
    used_gaps: dict[int, str] = {}
    used_attrs: dict[int, str] = {}

    for name, entry in gap_map.items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError(f"GapMap keys must be non-empty strings, got {name!r}")
        if name in reserved:
            raise ValueError(f"GapMap name {name!r} is reserved")

        if isinstance(entry, (list, tuple, set)):
            gap_ids = list(entry)
            attr = None
        elif isinstance(entry, dict):
            if "gaps" not in entry:
                raise ValueError(f"GapMap[{name!r}] dict must include 'gaps'")
            gaps = entry["gaps"]
            if isinstance(gaps, (int, np.integer)):
                gap_ids = [int(gaps)]
            else:
                gap_ids = list(gaps)
            attr = entry.get("attr", None)
            if attr != None:
                attr = int(attr)
        else:
            raise ValueError(
                f"GapMap[{name!r}] must be a dict or list of gap ids"
            )

        if len(gap_ids) == 0:
            raise ValueError(f"GapMap[{name!r}] has empty gaps list")

        clean_ids = []
        for gid in gap_ids:
            gid = int(gid)
            if n_gaps != None and (gid < 0 or gid >= n_gaps):
                raise ValueError(
                    f"GapMap[{name!r}] gap id {gid} out of range "
                    f"[0, {n_gaps - 1}]"
                )
            if gid in used_gaps:
                raise ValueError(
                    f"Gap id {gid} is assigned to both "
                    f"{used_gaps[gid]!r} and {name!r}"
                )
            used_gaps[gid] = name
            clean_ids.append(gid)

        if attr != None:
            if attr <= 0:
                raise ValueError(
                    f"GapMap[{name!r}] attr must be a positive integer"
                )
            if attr in used_attrs:
                raise ValueError(
                    f"Attribute id {attr} is assigned to both "
                    f"{used_attrs[attr]!r} and {name!r}"
                )
            used_attrs[attr] = name

        normalized[name] = {"gaps": clean_ids, "attr": attr}

    return normalized


def inspect_gds(
    gds_file: str | Path,
    layers: Any = None,
    cell_name: str | None = None,
    *,
    labeling: bool = True,
    gaps_only: bool = False,
    zoom_to_polygons: list[int] | int | None = None,
    crop: tuple | None = None,
    clip: Any = None,
    clip_to_polygons: list[int] | int | None = None,
    clip_pad: float = 0.0,
    show: bool = True,
    save: str | Path | None = None,
) -> pd.DataFrame:
    """
    Plot GDS polygons or dielectric-gap pieces with stable ids.

    Default (``gaps_only=False``): metal polygons labeled ``p*`` — use
    ``poly_id`` for a SurfaceMap.

    Gap mode (``gaps_only=True``): interior ``tight_bbox − metals`` pieces
    labeled ``g*`` — use ``gap_id`` for an optional ``gap_map`` in
    :func:`mesh_gds` (named gaps only; no catch-all leftover tag).
    Domain ``margin_*`` is not used here (and does not affect gap ids);
    padded chip-margin rings are not offered as nameable gaps.

    ``layers`` is a sequence of ``(layer, datatype)`` pairs merged onto one
    plane, or ``None`` (default) for **all** layers in the cell. Use the same
    value in :func:`mesh_gds`.

    ``clip=(x1, y1, x2, y2)`` hard-trims metals in layout coordinates
    **before** labeling (same kwarg as :func:`mesh_gds`) — drop oversized
    ground, then read the new ``p*`` ids. ``crop`` only zooms the plot
    viewport and does not change geometry or ids.
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    layer_list = resolve_gds_layers(
        gds_file, layers=layers, cell_name=cell_name
    )
    polys = load_gds_polygons(
        gds_file,
        layers=layer_list,
        cell_name=cell_name,
        clip=clip,
        clip_to_polygons=clip_to_polygons,
        clip_pad=clip_pad,
    )
    if layers is None:
        layer_label = "all"
    elif len(layer_list) == 1:
        layer_label = f"{layer_list[0]}"
    else:
        layer_label = "[" + ", ".join(str(p) for p in layer_list) + "]"
    if len(polys) == 0:
        raise ValueError(
            f"No polygons found on layers={layer_list} in {gds_file}"
            + (f" (cell={cell_name!r})" if cell_name else "")
        )

    if gaps_only:
        pieces = enumerate_gap_pieces(polys)
        if len(pieces) == 0:
            raise ValueError(
                "No interior dielectric-gap pieces found "
                "(tight metal bbox − metals is empty). Check layers."
            )
        id_key = "gap_id"
        label_prefix = "g"
        title = (
            f"GDS dielectric gaps — layers {layer_label} ({len(pieces)} gaps)"
        )
        draw_polys = pieces
        # Faint metal outlines for context only (no p* labels).
        outline_polys = polys
    else:
        id_key = "poly_id"
        label_prefix = "p"
        title = f"GDS polygons — layers {layer_label} ({len(polys)} polys)"
        draw_polys = polys
        outline_polys = []

    rows = []
    for i, p in enumerate(draw_polys):
        minx, miny, maxx, maxy = p.bounds
        c = p.centroid
        rows.append(
            {
                id_key: i,
                "area": float(p.area),
                "centroid_x": float(c.x),
                "centroid_y": float(c.y),
                "xmin": float(minx),
                "ymin": float(miny),
                "xmax": float(maxx),
                "ymax": float(maxy),
                "n_exterior_points": int(len(p.exterior.coords) - 1),
            }
        )
    df = pd.DataFrame(rows)

    colors = (
        "#4E79A7",
        "#F28E2B",
        "#E15759",
        "#76B7B2",
        "#59A14F",
        "#EDC948",
        "#B07AA1",
        "#FF9DA7",
        "#9C755F",
        "#BAB0AC",
        "#86BCB6",
        "#D37295",
    )

    fig, ax = plt.subplots()
    for op in outline_polys:
        ring = np.asarray(op.exterior.coords)
        ax.add_collection(
            PolyCollection(
                [ring[:, :2]],
                facecolors="none",
                edgecolors="0.55",
                linewidths=0.4,
                alpha=0.8,
            )
        )

    order = sorted(range(len(draw_polys)), key=lambda i: draw_polys[i].area, reverse=True)
    for i in order:
        p = draw_polys[i]
        ring = np.asarray(p.exterior.coords)
        color = colors[i % len(colors)]
        ax.add_collection(
            PolyCollection(
                [ring[:, :2]],
                facecolors=color,
                edgecolors="k",
                linewidths=0.4,
                alpha=0.55,
            )
        )
        for interior in p.interiors:
            hole = np.asarray(interior.coords)
            ax.add_collection(
                PolyCollection(
                    [hole[:, :2]],
                    facecolors="white",
                    edgecolors="k",
                    linewidths=0.3,
                    alpha=1.0,
                )
            )

    full_xmin = float(df["xmin"].min())
    full_xmax = float(df["xmax"].max())
    full_ymin = float(df["ymin"].min())
    full_ymax = float(df["ymax"].max())

    if zoom_to_polygons != None and crop != None:
        raise ValueError("Use only one of zoom_to_polygons or crop.")

    if zoom_to_polygons != None:
        if isinstance(zoom_to_polygons, (int, np.integer)):
            zoom_ids = [int(zoom_to_polygons)]
        else:
            zoom_ids = [int(x) for x in zoom_to_polygons]
        for pid in zoom_ids:
            if pid < 0 or pid >= len(draw_polys):
                raise ValueError(f"zoom_to_polygons id {pid} out of range")
        xs, ys = [], []
        for pid in zoom_ids:
            minx, miny, maxx, maxy = draw_polys[pid].bounds
            xs.extend([minx, maxx])
            ys.extend([miny, maxy])
        pad = 0.05 * max(max(xs) - min(xs), max(ys) - min(ys), 1e-9)
        xmin, xmax = min(xs) - pad, max(xs) + pad
        ymin, ymax = min(ys) - pad, max(ys) + pad
    elif crop != None:
        center, span = crop
        cx, cy = center
        xmin, xmax = cx - span, cx + span
        ymin, ymax = cy - span, cy + span
    else:
        pad = 0.02 * max(full_xmax - full_xmin, full_ymax - full_ymin, 1e-9)
        xmin, xmax = full_xmin - pad, full_xmax + pad
        ymin, ymax = full_ymin - pad, full_ymax + pad

    if labeling:
        from shapely.geometry import Point as ShapelyPoint

        xspan = max(xmax - xmin, 1e-12)
        yspan = max(ymax - ymin, 1e-12)
        dx = 0.035 * xspan
        dy = 0.035 * yspan
        occupied: list[tuple[float, float]] = []
        min_sep = 0.04 * max(xspan, yspan)

        for i in sorted(
            range(len(draw_polys)), key=lambda k: draw_polys[k].area, reverse=True
        ):
            p = draw_polys[i]
            color = colors[i % len(colors)]
            minx_p, miny_p, maxx_p, maxy_p = p.bounds
            anchor_x, anchor_y = float(maxx_p), float(maxy_p)
            if not p.intersects(ShapelyPoint(anchor_x, anchor_y)):
                nearest = p.exterior.interpolate(
                    p.exterior.project(ShapelyPoint(anchor_x, anchor_y))
                )
                anchor_x, anchor_y = float(nearest.x), float(nearest.y)

            text_x = anchor_x + dx
            text_y = anchor_y + dy
            for _ in range(12):
                conflict = False
                for ox, oy in occupied:
                    if (text_x - ox) ** 2 + (text_y - oy) ** 2 < min_sep**2:
                        text_y += 0.6 * min_sep
                        conflict = True
                        break
                if not conflict:
                    break
            occupied.append((text_x, text_y))

            ax.annotate(
                f"{label_prefix}{i}",
                xy=(anchor_x, anchor_y),
                xytext=(text_x, text_y),
                fontsize=8,
                fontweight="bold",
                ha="left",
                va="bottom",
                color=color,
                clip_on=False,
                arrowprops=dict(
                    arrowstyle="->",
                    color=color,
                    lw=1.0,
                    shrinkA=2,
                    shrinkB=2,
                ),
                bbox=dict(
                    boxstyle="round,pad=0.18",
                    facecolor="white",
                    edgecolor=color,
                    linewidth=1.2,
                    alpha=0.92,
                ),
            )
            ax.plot(
                [anchor_x],
                [anchor_y],
                marker="o",
                markersize=3.5,
                color=color,
                markeredgecolor="k",
                markeredgewidth=0.4,
                zorder=5,
            )

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(title)

    if save != None:
        fig.savefig(str(save), dpi=150, bbox_inches="tight")
    if show:
        plt.show()
    else:
        plt.close(fig)

    return df


def _chip_bbox(polys: list[Polygon], margin_x: float, margin_y: float) -> Polygon:
    union = unary_union(polys)
    minx, miny, maxx, maxy = union.bounds
    return Polygon(
        [
            (minx - margin_x, miny - margin_y),
            (maxx + margin_x, miny - margin_y),
            (maxx + margin_x, maxy + margin_y),
            (minx - margin_x, maxy + margin_y),
        ]
    )


def _scale_polygon(poly: Polygon, mesh_scale: float) -> Polygon:
    if mesh_scale == 1.0:
        return poly
    return shapely_scale(poly, xfact=mesh_scale, yfact=mesh_scale, origin=(0, 0))


# Physical defaults for mesh_gds / mesh_polygons, in micrometers (Palace
# mesh units when L0=1e-6). Length kwargs are always µm; mesh_scale only
# converts geometry coordinates into mesh units.
_MESH_DEFAULTS_UM: dict[str, float] = {
    "substrate_thickness": 500.0,
    "airbox_height": 500.0,
    "margin": 0.0,  # domain flush to metals; use clip=(x1,y1,x2,y2) to shrink ROI
    "volume_mesh_size": 250.0,
    "surface_mesh_size": 20.0,
    # Legacy fixed DistMax. Omitted ``refinement_radius`` now uses grading_slope.
    "refinement_radius": 150.0,
    "grading_slope": _DEFAULT_GRADING_SLOPE,
}

# Back-compat alias (older imports / docs).
_MESH_GDS_DEFAULTS_UM = _MESH_DEFAULTS_UM


def mesh_polygons(
    polygons: list[Polygon],
    surface_map: dict,
    output_mesh: str | Path = "mesh_from_polygons.msh",
    *,
    substrate_thickness: float | None = None,
    airbox_height: float | None = None,
    airbox_height_below: float = 0.0,
    margin: float | None = None,
    margin_x: float | None = None,
    margin_y: float | None = None,
    volume_mesh_size: float | None = None,
    surface_mesh_size: float | None = None,
    custom_surface_mesh: dict[str, float] | None = None,
    refinement_radius: float | None = None,
    grading_slope: float | None = None,
    quality_gate: bool = False,
    mesh_scale: float = 1.0,
    farfield_attr: int | str = "auto",
    substrate_attr: int | str = "auto",
    air_attr: int | str = "auto",
    gap_map: dict | None = None,
    gap_polygons: list[Polygon] | None = None,
    identify_arcs: bool = False,
    fuzzy_value: float | None = None,
    log_label: str = "polygons",
) -> pd.DataFrame:
    """
    Mesh a list of Shapely polygons with MeshWell for Palace.

    Shared CAD/mesh core used by :func:`mesh_gds` and the Quantum Metal
    MeshWell backend. Auto-tags ``substrate``, ``air``, and ``far_field``.
    Metal surfaces come only from ``surface_map`` (no auto ground here —
    callers that want QM-style ground must synthesize a ``ground_plane``
    entry in ``surface_map``).

    Length kwargs (substrate, airbox, margin, mesh sizes, custom sizes,
    refinement radius, ``airbox_height_below``) are always in **µm**.
    ``mesh_scale`` only multiplies polygon coordinates into mesh units.

    Fine metal / GapMap ``custom_surface_mesh`` (or default surface) sizes
    stay uniform on the face (``ConstantInField``) and grade into the
    volume from both the face edges and the face itself, plus a sharper
    corner point field. The face-distance grade keeps the volume just
    under a wide fine face from coarsening while the face stays fine.
    Omitted ``refinement_radius`` grades with ``grading_slope`` (default
    0.30): ``DistMax = (h_vol - h_min) / slope``. Pass ``refinement_radius``
    to pin the old fixed DistMax. Domain-perimeter surfaces
    (``ground_plane``, ``far_field``, or any surface whose outer ring hugs
    the chip bbox — typical after ``clip=``) keep face ``ConstantInField``
    only so a fine ground does not rim the whole domain edge. Gap curves
    still get the halo — with ground skipping it, they carry ground-side
    trench grading. After meshing, Palace/MFEM κ is printed; set
    ``quality_gate=True`` to raise when ``kappa_max >= 50`` or
    ``kappa_p99 >= 8``.

    ``gap_polygons``, when given, replaces the usual
    ``enumerate_gap_pieces(polygons)`` derivation (used for QM etch
    footprints). Named ``gap_map`` ids index into that list.
    """
    (
        generate_mesh,
        PolyPrism,
        PolySurface,
        ConstantInField,
        ThresholdField,
    ) = _require_meshwell()

    from .meshing import Mesh

    polys = list(polygons)
    if len(polys) == 0:
        raise ValueError("polygons must be a non-empty list")

    smap = assign_missing_attrs(
        validate_surface_map(surface_map, n_polygons=len(polys))
    )

    if float(mesh_scale) == 0.0:
        raise ValueError("mesh_scale must be non-zero")

    def _default_um(name: str, value: float | None) -> float:
        if value is None:
            return float(_MESH_DEFAULTS_UM[name])
        return float(value)

    substrate_thickness = _default_um("substrate_thickness", substrate_thickness)
    airbox_height = _default_um("airbox_height", airbox_height)
    margin = _default_um("margin", margin)
    volume_mesh_size = _default_um("volume_mesh_size", volume_mesh_size)
    surface_mesh_size = _default_um("surface_mesh_size", surface_mesh_size)
    # None → slope-based DistMax. Explicit value keeps the legacy fixed radius.
    if refinement_radius is not None:
        refinement_radius = float(refinement_radius)
    if grading_slope is None:
        grading_slope = float(_MESH_DEFAULTS_UM["grading_slope"])
    else:
        grading_slope = float(grading_slope)
    if refinement_radius is None and grading_slope <= 0.0:
        raise ValueError("grading_slope must be > 0 when refinement_radius is omitted")
    airbox_height_below = float(airbox_height_below)

    if margin_x is None:
        margin_x = margin
    if margin_y is None:
        margin_y = margin
    if custom_surface_mesh is None:
        custom_surface_mesh = {}
    else:
        # Custom sizes are µm, same as other length kwargs.
        custom_surface_mesh = {
            str(k): float(v) for k, v in custom_surface_mesh.items()
        }
    if gap_map == None:
        gap_map = {}
    if float(substrate_thickness) <= 0:
        raise ValueError("substrate_thickness must be > 0")
    if float(airbox_height) <= 0:
        raise ValueError("airbox_height must be > 0")
    if float(airbox_height_below) < 0:
        raise ValueError("airbox_height_below must be >= 0 (0 keeps prior behavior)")

    # Interior gap pieces: explicit list (QM etches) or derived from metals.
    if gap_polygons is None:
        gap_pieces = enumerate_gap_pieces(polys)
    else:
        gap_pieces = list(gap_polygons)
    gmap = validate_gap_map(
        gap_map,
        n_gaps=len(gap_pieces),
        reserved_names=set(smap.keys()),
    )

    # Attribute order:
    #   1) SurfaceMap metals (user / auto)
    #   2) explicitly labeled GapMap attrs (if any)
    #   3) auto substrate / air / far_field after max(metals, labeled gaps);
    #      if no gap attrs are set, after metals only
    #   4) unlabeled GapMap entries auto-filled after far_field
    metal_attrs = {int(v["attr"]) for v in smap.values()}
    max_metal = max(metal_attrs) if metal_attrs else 0
    explicit_gap_attrs = {
        int(entry["attr"])
        for entry in gmap.values()
        if entry.get("attr") is not None
    }
    for attr in explicit_gap_attrs:
        if attr in metal_attrs:
            raise ValueError(
                f"GapMap attr={attr} collides with a SurfaceMap attribute"
            )
    auto_base = (
        max(max_metal, max(explicit_gap_attrs))
        if explicit_gap_attrs
        else max_metal
    )

    if substrate_attr == "auto":
        substrate_attr = int(auto_base) + 1
    else:
        substrate_attr = int(substrate_attr)
    if air_attr == "auto":
        air_attr = int(substrate_attr) + 1
    else:
        air_attr = int(air_attr)
    if farfield_attr == "auto":
        farfield_attr = int(air_attr) + 1
    else:
        farfield_attr = int(farfield_attr)

    reserved = {
        "substrate": int(substrate_attr),
        "air": int(air_attr),
        "far_field": int(farfield_attr),
    }
    reserved_attr_set = set(reserved.values())
    for name, entry in smap.items():
        for rname, rattr in reserved.items():
            if int(entry["attr"]) == rattr:
                raise ValueError(
                    f"SurfaceMap[{name!r}] attr={rattr} collides with auto-tagged {rname!r}"
                )
    for attr in explicit_gap_attrs:
        for rname, rattr in reserved.items():
            if attr == rattr:
                raise ValueError(
                    f"GapMap attr={attr} collides with auto-tagged {rname!r}"
                )

    gmap = assign_missing_attrs(
        gmap,
        start=int(farfield_attr) + 1,
        used=metal_attrs | reserved_attr_set,
    )
    for name, entry in gmap.items():
        attr = int(entry["attr"])
        if attr in metal_attrs:
            raise ValueError(
                f"GapMap[{name!r}] attr={attr} collides with a SurfaceMap attribute"
            )
        if attr in reserved_attr_set:
            raise ValueError(
                f"GapMap[{name!r}] attr={attr} collides with a reserved attribute"
            )

    # Geometry in mesh units (µm by default). Snap ~1 nm to kill micro-edges
    # that break OCC wires without collapsing real JJ-scale features.
    scale = float(mesh_scale)
    snap = max(1e-3, 1e-6 * scale)
    scaled_polys: list[Any] = []
    for p in polys:
        cleaned = _clean_polygon(_scale_polygon(p, scale), snap=snap)
        if not cleaned:
            raise ValueError(
                "A SurfaceMap polygon became empty after cleaning/scaling; "
                "check GDS units and mesh_scale."
            )
        scaled_polys.append(
            cleaned[0] if len(cleaned) == 1 else unary_union(cleaned)
        )

    # Margins are µm → convert to native design/GDS units before the bbox,
    # then scale the chip into mesh units with the polygons.
    margin_x_native = float(margin_x) / scale
    margin_y_native = float(margin_y) / scale
    chip_parts = _clean_polygon(
        _scale_polygon(_chip_bbox(polys, margin_x_native, margin_y_native), scale),
        snap=snap,
    )
    if not chip_parts:
        raise ValueError("Failed to build chip bounding box polygon")
    chip = chip_parts[0]

    # Length kwargs are already µm (mesh units) — do not multiply by mesh_scale.
    z_sub = -float(substrate_thickness)
    z_air = float(airbox_height)
    z_air_below = z_sub - float(airbox_height_below)
    h_vol = float(volume_mesh_size)
    h_surf = float(surface_mesh_size)
    h_refine_fixed = None if refinement_radius is None else float(refinement_radius)

    # Guard against accidentally tiny sizes (e.g. old mm values like 0.02
    # passed as if they were µm) which request billions of elements.
    _minx, _miny, _maxx, _maxy = chip.bounds
    chip_span = max(_maxx - _minx, _maxy - _miny, 1e-30)
    est_surf_elems = (chip_span / max(h_surf, 1e-30)) ** 2
    if est_surf_elems > 5.0e7:
        raise ValueError(
            "Mesh size is far too fine for this layout and would hang for a very "
            f"long time (chip span ≈ {chip_span:.4g} µm, "
            f"surface_mesh_size={h_surf:.4g} µm, rough surface-element estimate "
            f"~{est_surf_elems:.1e}). "
            "Length kwargs are always in µm (defaults: surface_mesh_size=20, "
            "volume_mesh_size=250). mesh_scale only converts geometry "
            "(µm GDS → 1, nm GDS → 0.001, mm / Quantum Metal → 1000)."
        )

    # Remap footprints keep real metal holes (so trenches are not voted as
    # metal). CAD metals are exterior-only per piece: holed grounds otherwise
    # dangle off the substrate/air interface and miss custom_surface_mesh.
    # Default: one PolySurface per piece (shared physical_name). Opt-in
    # SurfaceMap ``union=True`` Shapely-merges touching pieces first so
    # meander-flank ground banks become one face (still-disjoint components
    # stay separate). Every interior gap piece joins the nest as a carver
    # (named gap_map → sizing/tags; unnamed → CAD-only z0_gap_cad_*).
    # z0_background is the highest surface order.
    name_geoms: dict[str, Any] = {}
    metal_pieces_cad: list[tuple[str, Polygon]] = []
    for name, entry in smap.items():
        selected = []
        for idx in entry["polygons"]:
            selected.extend(_flatten_polygons(scaled_polys[idx]))
        if not selected:
            raise ValueError(f"SurfaceMap[{name!r}] produced no geometry")
        cleaned_parts: list[Polygon] = []
        for part in selected:
            cleaned_parts.extend(_clean_polygon(part, snap=snap))
        if not cleaned_parts:
            raise ValueError(f"SurfaceMap[{name!r}] became empty after cleaning")

        if bool(entry.get("union", False)) and len(cleaned_parts) > 1:
            n_before = len(cleaned_parts)
            merged = unary_union(cleaned_parts)
            unioned: list[Polygon] = []
            for part in _flatten_polygons(merged):
                unioned.extend(_clean_polygon(part, snap=snap))
            if not unioned:
                raise ValueError(
                    f"SurfaceMap[{name!r}] became empty after union=True merge"
                )
            cleaned_parts = unioned
            print(
                f"SurfaceMap[{name!r}] union=True: {n_before} pieces → "
                f"{len(cleaned_parts)} after Shapely merge"
            )

        name_geoms[name] = (
            cleaned_parts[0]
            if len(cleaned_parts) == 1
            else MultiPolygon(cleaned_parts)
        )
        for part in cleaned_parts:
            filled_parts = _flatten_polygons(_fill_holes(part))
            cad_parts: list[Polygon] = []
            for fp in filled_parts:
                cad_parts.extend(_clean_polygon(fp, snap=snap))
            if not cad_parts:
                raise ValueError(
                    f"SurfaceMap[{name!r}] became empty after hole fill for CAD"
                )
            for cad in cad_parts:
                metal_pieces_cad.append((name, cad))

    # Named gap footprints for remap / custom sizing (ids match inspect).
    gap_geoms: dict[str, Any] = {}
    gid_to_gap_name: dict[int, str] = {}
    for name, entry in gmap.items():
        parts: list[Polygon] = []
        for gid in entry["gaps"]:
            gid_to_gap_name[int(gid)] = name
            scaled_parts = _clean_polygon(
                _scale_polygon(gap_pieces[int(gid)], mesh_scale), snap=snap
            )
            parts.extend(scaled_parts)
        if not parts:
            raise ValueError(f"GapMap[{name!r}] became empty after scaling/cleaning")
        gap_geoms[name] = parts[0] if len(parts) == 1 else unary_union(parts)

    # All interior gaps carve the nest. Named keep GapMap names; others are
    # CAD-only (physical_name z0_gap_cad_{id}) so metal-only CPW trenches stay
    # split from filled grounds and remapped as untagged dielectric.
    gap_pieces_cad: list[tuple[str, Polygon]] = []
    for gid, gap_poly in enumerate(gap_pieces):
        cad_name = gid_to_gap_name.get(int(gid), f"z0_gap_cad_{int(gid)}")
        scaled_parts = _clean_polygon(
            _scale_polygon(gap_poly, mesh_scale), snap=snap
        )
        if not scaled_parts:
            raise ValueError(
                f"Interior gap id {gid} became empty after scaling/cleaning"
            )
        for part in scaled_parts:
            gap_pieces_cad.append((cad_name, part))

    # Subtract other SurfaceMap footprints (original, holes kept) and all gap
    # pieces from filled metal CAD. Filling ground holes otherwise re-emits
    # island/pad regions as ground, and a dangling gap PolySurface leaves
    # trenches owned by solid ground so ConstantInField never sizes them.
    if gap_pieces_cad or len(name_geoms) > 1:
        gap_union = (
            unary_union([g for _, g in gap_pieces_cad])
            if gap_pieces_cad
            else None
        )
        trimmed: list[tuple[str, Polygon]] = []
        for name, geom in metal_pieces_cad:
            diff: Any = geom
            others = [name_geoms[n] for n in name_geoms if n != name]
            if others:
                diff = diff.difference(unary_union(others))
            if gap_union is not None and not getattr(gap_union, "is_empty", True):
                diff = diff.difference(gap_union)
            parts: list[Polygon] = []
            for part in _flatten_polygons(diff):
                parts.extend(_clean_polygon(part, snap=snap))
            if not parts:
                raise ValueError(
                    f"SurfaceMap[{name!r}] disappeared after subtracting other "
                    "metals/gaps for CAD; check SurfaceMap / gap ids."
                )
            for part in parts:
                trimmed.append((name, part))
        metal_pieces_cad = trimmed

    ordered_names = sorted(
        name_geoms.keys(),
        key=lambda n: (float(name_geoms[n].area), smap[n]["attr"], n),
    )
    if not ordered_names:
        raise ValueError("No SurfaceMap surfaces to mesh")
    ordered_gap_names = sorted(
        gap_geoms.keys(),
        key=lambda n: (float(gap_geoms[n].area), gmap[n]["attr"], n),
    )

    def _nest_sort_key(item: tuple[str, Polygon]) -> tuple:
        n, geom = item
        if n in smap:
            return (float(geom.area), 0, int(smap[n]["attr"]), n)
        if n in gmap:
            return (float(geom.area), 1, int(gmap[n]["attr"]), n)
        # CAD-only unnamed gaps: after metals/named gaps of equal area.
        return (float(geom.area), 2, 0, n)

    # Shared area-ascending ladder so islands and trenches carve filled grounds.
    nest_pieces: list[tuple[str, Polygon]] = sorted(
        metal_pieces_cad + gap_pieces_cad, key=_nest_sort_key
    )
    if fuzzy_value == None:
        fuzzy_value = float(snap)
    else:
        fuzzy_value = float(fuzzy_value)
    # Oversized fuzzy collapses sub-gap clearances (e.g. ~35 nm metal–metal
    # with fuzzy=0.1 µm) and Gmsh reports overlapping facets on a surface.
    min_metal_gap = _min_geometry_gap(name_geoms)
    if min_metal_gap != None and fuzzy_value >= 0.5 * float(min_metal_gap):
        safe = min(max(float(snap), 0.25 * float(min_metal_gap)), 0.49 * float(min_metal_gap))
        print(
            "warning: fuzzy_value={:g} is >= half the smallest SurfaceMap "
            "metal–metal gap ({:g} mesh units); clamping to {:g} to avoid "
            "OCC/Gmsh overlapping-facet failures. Omit fuzzy_value to use "
            "snap={:g}, or pass a value << that gap.".format(
                float(fuzzy_value), float(min_metal_gap), float(safe), float(snap)
            )
        )
        fuzzy_value = float(safe)

    output_path = Path(output_mesh)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    print(
        "meshing {} (MeshWell): chip_span={:.4g}, h_vol={:.4g}, h_surf={:.4g}, "
        "mesh_scale={:g} (mesh units)".format(
            log_label, chip_span, h_vol, h_surf, float(mesh_scale)
        )
    )

    entities: list[Any] = []
    for i, (name, geom) in enumerate(nest_pieces):
        entities.append(
            PolySurface(
                polygons=geom,
                physical_name=name,
                mesh_order=float(i + 1),
                identify_arcs=identify_arcs,
                point_tolerance=snap,
            )
        )
    # Full-chip CAD filler (highest surface order). Not a Palace group.
    entities.append(
        PolySurface(
            polygons=chip,
            physical_name="z0_background",
            mesh_order=float(len(nest_pieces) + 1),
            identify_arcs=identify_arcs,
            point_tolerance=snap,
        )
    )
    entities.append(
        PolyPrism(
            polygons=chip,
            buffers={z_sub: 0.0, 0.0: 0.0},
            physical_name="substrate",
            mesh_order=100.0,
            identify_arcs=identify_arcs,
            point_tolerance=snap,
        )
    )
    entities.append(
        PolyPrism(
            polygons=chip,
            buffers={0.0: 0.0, z_air: 0.0},
            physical_name="air",
            mesh_order=100.0,
            identify_arcs=identify_arcs,
            point_tolerance=snap,
        )
    )
    # Optional vacuum under the substrate (same Palace "air" attr after remap).
    # Default airbox_height_below=0 skips this so existing stacks are unchanged.
    if float(airbox_height_below) > 0:
        entities.append(
            PolyPrism(
                polygons=chip,
                buffers={z_air_below: 0.0, z_sub: 0.0},
                physical_name="air_below",
                mesh_order=100.0,
                identify_arcs=identify_arcs,
                point_tolerance=snap,
            )
        )

    # SurfaceMap metals and named gap_map surfaces stay uniform on the face.
    # Curve, face, and corner ThresholdFields grade metals *and* gaps into
    # the volume. The face field measures distance from the surface, so the
    # volume under a wide fine face cannot coarsen while the face stays fine.
    # Skip only domain-perimeter surfaces (ground_plane / far_field, or any
    # surface whose outer ring hugs the chip after clip=) — those would rim
    # the whole domain edge. Gaps keep the halo: ground skips it, so gap
    # curves own the ground-side CPW wall grading.
    resolution_specs: dict[str, list] = {}
    for name in list(ordered_names) + list(ordered_gap_names):
        size = float(custom_surface_mesh.get(name, surface_mesh_size))
        specs = [ConstantInField(apply_to="surfaces", resolution=size)]
        geom = name_geoms.get(name)
        if geom is None:
            geom = gap_geoms.get(name)
        halo_on = size < h_vol and _use_curve_size_halo(name, geom, chip, snap)
        if halo_on and (h_refine_fixed is None or h_refine_fixed > 0):
            distmax = _halo_distmax(size, h_vol, grading_slope, h_refine_fixed)
            if distmax > 0:
                specs.append(
                    ThresholdField(
                        apply_to="curves",
                        sizemin=size,
                        sizemax=h_vol,
                        distmin=0.0,
                        distmax=distmax,
                    )
                )
                # Distance from the face, not only from its edges. A wide
                # fine face otherwise sits on volume tets that have already
                # grown toward h_vol at the face center.
                specs.append(
                    ThresholdField(
                        apply_to="surfaces",
                        sizemin=size,
                        sizemax=h_vol,
                        distmin=0.0,
                        distmax=distmax,
                    )
                )
                # Extra-fine size at CAD vertices (90° singularities). Chord
                # endpoints on smooth arcs also get this field; h_corner stays
                # close to the edge size so the cost stays modest.
                h_corner = float(_CORNER_SIZE_FACTOR) * size
                if h_corner < h_vol:
                    corner_dist = _halo_distmax(
                        h_corner, h_vol, grading_slope, h_refine_fixed
                    )
                    if corner_dist > 0:
                        specs.append(
                            ThresholdField(
                                apply_to="points",
                                sizemin=h_corner,
                                sizemax=h_vol,
                                distmin=0.0,
                                distmax=corner_dist,
                            )
                        )
        resolution_specs[name] = specs

    try:
        generate_mesh(
            entities,
            dim=3,
            output_mesh=output_path,
            default_characteristic_length=h_vol,
            point_tolerance=snap,
            fuzzy_value=float(fuzzy_value),
            progress_bars=True,
            n_threads=1,
            resolution_specs=resolution_specs,
            # Intermediate MSH 4.1 keeps OCC entity adjacency so remap can
            # call getBoundary; final write below is MSH 2.2 for Palace/MFEM.
            gmsh_version=4.1,
        )
    except Exception as e:
        msg = str(e)
        raise RuntimeError(
            "MeshWell/OpenCASCADE failed while building the mesh "
            f"({type(e).__name__}: {msg}). "
            "Common causes: invalid/overlapping GDS polygons or mesh_scale "
            "mismatch. Check SurfaceMap polygons via inspect_gds(...)."
        ) from e

    _remap_palace_physical_groups(
        output_path,
        surface_attrs={n: int(smap[n]["attr"]) for n in ordered_names},
        surface_geoms=name_geoms,
        substrate_attr=int(substrate_attr),
        air_attr=int(air_attr),
        farfield_attr=int(farfield_attr),
        chip_span=chip_span,
        gap_attrs={n: int(gmap[n]["attr"]) for n in ordered_gap_names} if ordered_gap_names else None,
        gap_geoms=gap_geoms if gap_geoms else None,
    )

    _report_mesh_quality(output_path, quality_gate=bool(quality_gate))

    mesh_attributes = Mesh.get_mesh_attributes(str(output_path))
    return mesh_attributes.sort_values("ID")



def mesh_gds(
    gds_file: str | Path,
    surface_map: dict,
    output_mesh: str | Path = "mesh_from_gds.msh",
    *,
    layers: Any = None,
    cell_name: str | None = None,
    substrate_thickness: float | None = None,
    airbox_height: float | None = None,
    airbox_height_below: float = 0.0,
    margin: float | None = None,
    margin_x: float | None = None,
    margin_y: float | None = None,
    volume_mesh_size: float | None = None,
    surface_mesh_size: float | None = None,
    custom_surface_mesh: dict[str, float] | None = None,
    refinement_radius: float | None = None,
    grading_slope: float | None = None,
    quality_gate: bool = False,
    mesh_scale: float = 1.0,
    farfield_attr: int | str = "auto",
    substrate_attr: int | str = "auto",
    air_attr: int | str = "auto",
    gap_map: dict | None = None,
    identify_arcs: bool = False,
    fuzzy_value: float | None = None,
    clip: Any = None,
    clip_to_polygons: list[int] | int | None = None,
    clip_pad: float = 0.0,
) -> pd.DataFrame:
    """
    Mesh a GDS layout with MeshWell for Palace.

    Auto-tags ``substrate``, ``air``, and ``far_field``. Metal surfaces come
    only from ``surface_map`` (no auto ground plane). Optional ``gap_map``
    entries become named z=0 surfaces (tag + mesh size); anything not in
    ``gap_map`` stays the plain substrate/air interface (no catch-all gap
    physical group).

    See :func:`mesh_polygons` for the shared MeshWell core and unit notes.
    ``layers`` selects GDS ``(layer, datatype)`` pairs (default: all layers).

    ``clip=(x1, y1, x2, y2)`` hard-trims metals in layout coordinates before
    meshing (same as :func:`inspect_gds`). SurfaceMap / GapMap ids must come
    from an inspect pass that used the **same** clip box.
    """
    layer_list = resolve_gds_layers(
        gds_file, layers=layers, cell_name=cell_name
    )
    polys = load_gds_polygons(
        gds_file,
        layers=layer_list,
        cell_name=cell_name,
        clip=clip,
        clip_to_polygons=clip_to_polygons,
        clip_pad=clip_pad,
    )
    if len(polys) == 0:
        raise ValueError(
            f"No polygons found on layers={layer_list} in {gds_file}"
        )
    return mesh_polygons(
        polys,
        surface_map,
        output_mesh=output_mesh,
        substrate_thickness=substrate_thickness,
        airbox_height=airbox_height,
        airbox_height_below=airbox_height_below,
        margin=margin,
        margin_x=margin_x,
        margin_y=margin_y,
        volume_mesh_size=volume_mesh_size,
        surface_mesh_size=surface_mesh_size,
        custom_surface_mesh=custom_surface_mesh,
        refinement_radius=refinement_radius,
        grading_slope=grading_slope,
        quality_gate=quality_gate,
        mesh_scale=mesh_scale,
        farfield_attr=farfield_attr,
        substrate_attr=substrate_attr,
        air_attr=air_attr,
        gap_map=gap_map,
        identify_arcs=identify_arcs,
        fuzzy_value=fuzzy_value,
        log_label="GDS",
    )



def _face_sample_xy(gmsh, face_tag: int) -> np.ndarray | None:
    """XY samples for a face: triangle centroids first, else mesh nodes.

    Boundary nodes lie on shared metal/gap edges and bias footprint votes;
    element centroids sit in the face interior and classify trenches correctly.
    """
    try:
        etypes, _, enodes = gmsh.model.mesh.getElements(2, int(face_tag))
        all_tags, all_coords, _ = gmsh.model.mesh.getNodes()
    except Exception:
        return None
    id_to_xy = {
        int(t): (float(all_coords[3 * i]), float(all_coords[3 * i + 1]))
        for i, t in enumerate(all_tags)
    }
    cents: list[list[float]] = []
    for typ, nod in zip(etypes, enodes):
        if int(typ) != 2:
            continue
        nod = list(nod)
        for i in range(0, len(nod), 3):
            try:
                p0 = id_to_xy[int(nod[i])]
                p1 = id_to_xy[int(nod[i + 1])]
                p2 = id_to_xy[int(nod[i + 2])]
            except KeyError:
                continue
            cents.append(
                [
                    (p0[0] + p1[0] + p2[0]) / 3.0,
                    (p0[1] + p1[1] + p2[1]) / 3.0,
                ]
            )
    if cents:
        pts = np.asarray(cents, dtype=float)
        if len(pts) > 250:
            pts = pts[:: max(1, len(pts) // 250)]
        return pts
    try:
        _tags, coords, _p = gmsh.model.mesh.getNodes(
            2, int(face_tag), includeBoundary=True
        )
    except Exception:
        return None
    if coords is None or len(coords) < 3:
        return None
    pts = np.asarray(coords, dtype=float).reshape(-1, 3)[:, :2]
    if len(pts) > 250:
        pts = pts[:: max(1, len(pts) // 250)]
    return pts


def _classify_z0_face(
    gmsh,
    face_tag: int,
    ordered_names: list[str],
    surface_geoms: dict[str, Any],
) -> str | None:
    """Vote a shared z=0 face into a named footprint, or ``None`` if untagged."""
    from shapely.geometry import Point

    if not ordered_names:
        return None

    pts = _face_sample_xy(gmsh, face_tag)
    if pts is None or len(pts) == 0:
        return None

    votes = {name: 0 for name in ordered_names}
    miss_votes = 0
    for x, y in pts:
        p = Point(float(x), float(y))
        hit = None
        for name in ordered_names:  # small features first
            geom = surface_geoms[name]
            if geom.covers(p) or geom.contains(p):
                hit = name
                break
        if hit == None:
            miss_votes += 1
        else:
            votes[hit] += 1

    best_name = max(ordered_names, key=lambda n: votes[n])
    best = votes[best_name]
    if best <= 0:
        return None
    if best > miss_votes:
        return best_name
    # Dangling large grounds often collect exterior samples on the same
    # face; accept if the metal still has a clear plurality of in-footprint
    # votes (>= half of samples).
    total = best + miss_votes
    if best >= 0.5 * max(total, 1) and best >= max(votes.values()):
        return best_name
    return None


def _remap_palace_physical_groups(
    mesh_path: Path,
    surface_attrs: dict[str, int],
    surface_geoms: dict[str, Any],
    substrate_attr: int,
    air_attr: int,
    farfield_attr: int,
    chip_span: float,
    gap_attrs: dict[str, int] | None = None,
    gap_geoms: dict[str, Any] | None = None,
) -> None:
    """Tag shared z=0 faces by SurfaceMap / optional GapMap footprints.

    Unmapped z=0 interface faces stay untagged (no catch-all gap group).
    """
    import gmsh

    z_tol = max(1e-6, 1e-9 * float(chip_span))
    ordered_names = sorted(
        surface_attrs.keys(),
        key=lambda n: (float(surface_geoms[n].area), surface_attrs[n], n),
    )
    gap_attrs = gap_attrs or {}
    gap_geoms = gap_geoms or {}
    ordered_gap_names = sorted(
        gap_attrs.keys(),
        key=lambda n: (float(gap_geoms[n].area), gap_attrs[n], n),
    )
    gmsh.initialize()
    try:
        gmsh.open(str(mesh_path))
        by_name: dict[str, tuple[int, list[int]]] = {}
        for dim, tag in gmsh.model.getPhysicalGroups():
            name = gmsh.model.getPhysicalName(dim, tag)
            ents = [int(x) for x in gmsh.model.getEntitiesForPhysicalGroup(dim, tag)]
            if name in by_name:
                prev_dim, prev_ents = by_name[name]
                if int(prev_dim) != int(dim):
                    raise RuntimeError(
                        f"Physical name {name!r} appears on multiple dimensions"
                    )
                by_name[name] = (int(dim), prev_ents + ents)
            else:
                by_name[name] = (int(dim), ents)

        if "substrate" not in by_name or "air" not in by_name:
            raise RuntimeError(
                "MeshWell mesh is missing substrate/air volume groups"
            )

        sub_vols = by_name["substrate"][1]
        # Optional under-substrate vacuum is meshed as air_below, then folded
        # into the Palace "air" attribute (same material).
        air_vols = list(by_name["air"][1])
        if "air_below" in by_name and by_name["air_below"][0] == 3:
            air_vols.extend(by_name["air_below"][1])

        def _boundary_faces(vols: list[int]) -> set[int]:
            faces: set[int] = set()
            for v in vols:
                for dim, tag in gmsh.model.getBoundary(
                    [(3, int(v))], combined=False, oriented=False, recursive=False
                ):
                    if int(dim) == 2:
                        faces.add(int(tag))
            return faces

        # Metal / gap tagging only on the metal plane (z=0). The substrate /
        # air_below interface at z=-t_sub is intentionally left untagged.
        shared = _boundary_faces(sub_vols) & _boundary_faces(air_vols)
        z0_shared: list[int] = []
        for tag in shared:
            try:
                _xmin, _ymin, zmin, _xmax, _ymax, zmax = gmsh.model.getBoundingBox(
                    2, tag
                )
            except Exception:
                continue
            if abs(zmin) <= z_tol and abs(zmax) <= z_tol:
                z0_shared.append(tag)

        # MeshWell name(s) for each face before we rewrite groups.
        face_mw_names: dict[int, list[str]] = {}
        for name, (dim, ents) in by_name.items():
            if dim != 2:
                continue
            for tag in ents:
                face_mw_names.setdefault(int(tag), []).append(name)

        name_to_faces: dict[str, list[int]] = {n: [] for n in ordered_names}
        named_gap_faces: dict[str, list[int]] = {n: [] for n in ordered_gap_names}
        for tag in z0_shared:
            mw_metal = [
                n for n in face_mw_names.get(tag, []) if n in surface_attrs
            ]
            mw_gap = [
                n for n in face_mw_names.get(tag, []) if n in gap_attrs
            ]
            # Footprint classify first (triangle centroids). Blind MeshWell
            # metal trust is wrong when a named-gap PolySurface dangles and
            # the filled ground still owns the trench interface face.
            metal_label = _classify_z0_face(
                gmsh, tag, ordered_names, surface_geoms
            )
            gap_label = (
                _classify_z0_face(gmsh, tag, ordered_gap_names, gap_geoms)
                if ordered_gap_names
                else None
            )
            if metal_label != None:
                # Islands / pads win over gap footprints on the same face.
                label = metal_label
            elif gap_label != None:
                label = gap_label
            elif len(mw_metal) == 1:
                label = mw_metal[0]
            elif len(mw_gap) == 1:
                label = mw_gap[0]
            else:
                label = None
            if label == None:
                continue  # untagged volume interface
            if label in named_gap_faces:
                named_gap_faces[label].append(tag)
            elif label in name_to_faces:
                name_to_faces[label].append(tag)

        for name in ordered_names:
            if not name_to_faces[name]:
                raise ValueError(
                    f"SurfaceMap[{name!r}] has no shared z=0 interface face after "
                    "classification; check polygon ids / mesh_scale."
                )
        for name in ordered_gap_names:
            if not named_gap_faces[name]:
                raise ValueError(
                    f"GapMap[{name!r}] has no shared z=0 gap face after "
                    "classification; check gap ids vs inspect_gds(gaps_only=True)."
                )
        existing = list(gmsh.model.getPhysicalGroups())
        if existing:
            gmsh.model.removePhysicalGroups(existing)

        def _add(dim: int, ents: list[int], attr: int, name: str) -> None:
            if not ents:
                return
            gmsh.model.addPhysicalGroup(dim, sorted(set(ents)), int(attr))
            gmsh.model.setPhysicalName(dim, int(attr), name)

        _add(3, sub_vols, substrate_attr, "substrate")
        _add(3, air_vols, air_attr, "air")
        metal_faces: set[int] = set()
        for name, attr in surface_attrs.items():
            faces = name_to_faces[name]
            metal_faces.update(faces)
            _add(2, faces, attr, name)
        tagged_gap_faces: set[int] = set()
        for name, attr in gap_attrs.items():
            faces = named_gap_faces[name]
            tagged_gap_faces.update(faces)
            _add(2, faces, attr, name)

        # Exterior box faces from MeshWell boundary groups (…___None).
        # z=0 interface faces (metals, named gaps, untagged trenches) are
        # skipped via the z≈0 bbox filter below.
        far_faces: list[int] = []
        for name, (dim, ents) in by_name.items():
            if dim != 2 or not name.endswith("___None"):
                continue
            for tag in ents:
                if tag in metal_faces or tag in tagged_gap_faces:
                    continue
                try:
                    _xmin, _ymin, zmin, _xmax, _ymax, zmax = gmsh.model.getBoundingBox(
                        2, tag
                    )
                except Exception:
                    continue
                if abs(zmin) <= z_tol and abs(zmax) <= z_tol:
                    continue
                far_faces.append(tag)
        _add(2, far_faces, farfield_attr, "far_field")

        # Final Palace/MFEM-facing file must be MSH 2.2. Intermediate MeshWell
        # output stays 4.1 so entity adjacency survives gmsh.open for remap.
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.option.setNumber("Mesh.SaveAll", 0)
        gmsh.write(str(mesh_path))
    finally:
        if gmsh.isInitialized():
            gmsh.finalize()
