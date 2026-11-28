"""Read a dataset's image for a pipeline (M3): TIFF / OME-TIFF / ImageJ TIFF, .npy, .npz.

Every image comes back with axes T, C, Z, Y, X (missing axes have size 1), so a pipeline step
always sees one channel at a time as a (Z, Y, X) volume, or (Y, X) for 2D data.

The axes are read from the file (TIFF series axes, e.g. `TZCYX`) or given with the option
`axes` (e.g. `CZYX` for a .npy file). Microscope formats (ND2, CZI, LIF) open in IBIF napari;
for a pipeline, export them as OME-TIFF for now.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

AXES = "TCZYX"
_ALIAS = {"S": "C", "I": "Z", "Q": "Z"}  # samples -> channels; tifffile's generic axes -> Z


class ImageError(ValueError):
    pass


def _default_axes(ndim):
    return {2: "YX", 3: "ZYX", 4: "CZYX", 5: "TCZYX"}.get(ndim)


def to_tczyx(data, axes: str):
    axes = "".join(_ALIAS.get(a, a) for a in axes.upper())
    if len(axes) != data.ndim:
        raise ImageError(f"axes {axes!r} do not match an image with {data.ndim} dimensions")
    unknown = set(axes) - set(AXES)
    if unknown or len(set(axes)) != len(axes):
        raise ImageError(f"cannot use axes {axes!r}: each of {AXES} at most once")
    for a in AXES:
        if a not in axes:
            data = data[np.newaxis]
            axes = a + axes
    return np.transpose(data, [axes.index(a) for a in AXES])


def read_image(path, axes: str | None = None, key: str = "image"):
    """(array with axes TCZYX, the axes found in the file)."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in (".tif", ".tiff"):
        try:
            import tifffile
        except ImportError as e:
            raise ImageError("reading TIFF needs tifffile") from e
        with tifffile.TiffFile(path) as tf:
            series = tf.series[0]
            found = series.axes
            data = series.asarray()
    elif suffix == ".npy":
        data = np.load(path, allow_pickle=False)
        found = None
    elif suffix == ".npz":
        with np.load(path, allow_pickle=False) as z:
            if key not in z.files:
                raise ImageError(f"{path.name} has no array {key!r} (arrays: {', '.join(z.files)})")
            data = z[key]
        found = None
    else:
        raise ImageError(f"{path.name}: pipelines read TIFF, .npy or .npz images; export "
                         "microscope files (ND2, CZI, LIF) as OME-TIFF")
    use = axes or found or _default_axes(data.ndim)
    if use is None:
        raise ImageError(f"{path.name}: give the axes of a {data.ndim}D array with axes=…")
    return to_tczyx(np.asarray(data), use), (found or use)
