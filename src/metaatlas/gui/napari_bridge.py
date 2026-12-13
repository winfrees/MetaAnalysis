"""Open a dataset in IBIF napari (task M7.4): desktop only; the web path is a browser
OME-Zarr viewer (M9).

`open_dataset(viewer, request, store_root, objects)` adds to a napari viewer, in this process:
- the dataset's IBIF napari workspace, when the object table came from one (images, labels,
  measurements, as saved);
- otherwise its image files that napari can read;
- its objects as a points layer at their centroids (µm, scaled to the dataset's voxel size),
  coloured by cell type, with every object's features as properties;
- the experiment's labels and phenotypes when the request names a run's cell types;
- Visium (E2.8): the tissue image (hires, else lowres) scaled to µm, and the spots as a
  points layer in µm at their true diameter, coloured by cluster, with every spot's columns as
  properties.

`request` is `DatasetsVM.napari_request()`. Returns the names of the layers added.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

IMAGE_SUFFIXES = (".tif", ".tiff", ".ome.tif", ".ome.tiff", ".zarr", ".czi", ".lif", ".nd2", ".png")
PALETTE = ["#3b7dd8", "#d8603b", "#3ba55c", "#9b59b6", "#e0a030", "#16a2b8", "#7f7f7f", "#c0392b"]


def napari_available() -> bool:
    try:
        import napari  # noqa: F401
        return True
    except ImportError:
        return False


def _scale(request):
    z, y, x = (v if v else 1.0 for v in (request.get("voxel_um") or [None, None, None]))
    return z, y, x


def _rgb(path):
    from PIL import Image
    with Image.open(path) as im:
        return np.asarray(im.convert("RGB"))


def open_visium(viewer, request: dict, objects=None) -> list[str]:
    """The H&E (scaled to µm) and the spots at their true size (µm), in one physical frame."""
    geo = request["visium"]
    added = []
    images = geo.get("images") or {}
    res = "hires" if "hires" in images else ("lowres" if "lowres" in images else None)
    if res:
        im = images[res]
        u = float(im["um_per_px"])
        # pixel (row, col) of the image -> µm: napari puts pixel i's centre at i * scale, as Space Ranger does
        layer = viewer.add_image(_rgb(im["path"]), rgb=True, name=f"{request['dataset']} H&E ({res})",
                                 scale=(u, u))
        added.append(layer.name)
    if objects is not None and len(objects):
        pts = objects[["centroid_y_um", "centroid_x_um"]].to_numpy(float)
        types = objects["cell_type"].fillna("(none)").astype(str).to_numpy() if "cell_type" in objects \
            else np.array(["spot"] * len(objects))
        names = sorted(set(types))
        cmap = {t: PALETTE[i % len(PALETTE)] for i, t in enumerate(names)}
        props = {c: objects[c].to_numpy() for c in objects.columns if objects[c].dtype.kind in "biufO"}
        props["cluster"] = types
        layer = viewer.add_points(pts, name=f"{request['dataset']} spots", size=float(geo["spot_diameter_um"]),
                                  face_color=[cmap[t] for t in types], properties=props, opacity=0.7)
        added.append(layer.name)
    return added


def open_dataset(viewer, request: dict, manifest_root=None, objects=None) -> list[str]:
    if request.get("visium"):
        return open_visium(viewer, request, objects)
    added = []
    root = Path(manifest_root) if manifest_root else None
    ws = request.get("workspace")
    if ws:
        try:
            from ibif_napari import _workspace
            _workspace.load(viewer, ws)
            added.append(f"workspace {Path(ws).name}")
        except (ImportError, AttributeError, OSError) as e:
            added.append(f"(workspace not opened: {e})")
    else:
        for rel in request.get("images", []):
            p = (root / rel) if root else Path(rel)
            if p.exists() and p.name.lower().endswith(IMAGE_SUFFIXES):
                layers = viewer.open(str(p), name=f"{request['dataset']} {p.name}")
                added += [ly.name for ly in (layers or [])]
    if objects is not None and len(objects):
        z, y, x = _scale(request)
        cols = [c for c in ("centroid_z_um", "centroid_y_um", "centroid_x_um") if c in objects.columns
                and objects[c].notna().any()]
        if len(cols) >= 2:
            pts = objects[cols].to_numpy(float)
            scale = {"centroid_z_um": z, "centroid_y_um": y, "centroid_x_um": x}
            pts = pts / np.array([scale[c] for c in cols])           # µm -> pixels of the dataset
            types = objects["cell_type"].fillna("(none)").astype(str).to_numpy() if "cell_type" in objects \
                else np.array(["object"] * len(objects))
            names = sorted(set(types))
            cmap = {t: PALETTE[i % len(PALETTE)] for i, t in enumerate(names)}
            props = {c: objects[c].to_numpy() for c in objects.columns if objects[c].dtype.kind in "biufO"}
            props["cell_type"] = types
            layer = viewer.add_points(pts, name=f"{request['dataset']} objects", size=6,
                                      face_color=[cmap[t] for t in types], properties=props,
                                      scale=tuple(scale[c] for c in cols))
            added.append(layer.name)
    return added
