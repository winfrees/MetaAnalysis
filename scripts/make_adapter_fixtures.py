"""Write the adapter fixtures with the real IBIF napari and vtea-core code (VV-IO-01, 02).

The fixtures are what those tools write when they measure the synthetic scene of
`metaatlas.vv.synth.objects`, so the V&V checks test MetaAnalysis against the tools' actual
output, not against our idea of it. They are committed (small CSV / Parquet files) so the
suite runs without either tool installed; re-run this script when the pinned versions
change (see UPSTREAM.md, U6) and review the diff.

    # an environment with vtea-core, and the IBIF napari source on the path:
    PYTHONPATH=../Napari_Cellpose/src python scripts/make_adapter_fixtures.py

Writes src/metaatlas/vv/fixtures/adapters/ :
    scene.npz                    nuclei, cells, image[T, C, Z, Y, X], spacing, channel names
    ibif/nuclei.csv              Measurements, nuclei layer, µm, T = 0 and 1
    ibif/nuclei_px.csv           the same with no voxel size (px), for VV-IO-05
    ibif/all_objects.csv         the joined table (nuclei + cells), as "All objects"
    ibif/typed.csv               the joined table with phenotype columns (Cytometry export)
    ibif/sample.ibif/            a workspace: workspace.json + measurements/*.csv
    vtea/objects.csv, .parquet   vtea-core extract_measurements_by_channel + export_table
    vtea/objects.dictionary.csv  its data dictionary
    versions.json                the versions of the tools that wrote them
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from metaatlas.vv.synth.objects import CHANNELS, SPACING, phenotype, scene  # noqa: E402

OUT = ROOT / "src" / "metaatlas" / "vv" / "fixtures" / "adapters"
LAYER = "scene {}"  # IBIF napari names channel layers after the file: "scene DAPI"


def _git(path):
    try:
        return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return None


def main():
    from ibif_napari import __version__ as ibif_version
    from ibif_napari._measure import combine, measure_block
    from vtea_core.data.spacing import Spacing
    from vtea_core.export.table import export_table
    from vtea_core.measurements.regionprops import extract_measurements_by_channel

    if OUT.exists():
        shutil.rmtree(OUT)
    (OUT / "ibif").mkdir(parents=True)
    (OUT / "vtea").mkdir()
    nuclei, cells, image = scene()
    np.savez_compressed(OUT / "scene.npz", nuclei=nuclei, cells=cells, image=image,
                        spacing=np.array(SPACING), channels=np.array(CHANNELS))

    def ibif(labels, t, units="µm", spacing=SPACING):
        chans = {LAYER.format(n): image[t, c] for c, n in enumerate(CHANNELS)}
        tab = measure_block(labels, chans, spacing=spacing, units=units)
        tab.insert(0, "T", t)  # as measure_layer does for a layer with a time axis
        return tab

    nuc = pd.concat([ibif(nuclei, t) for t in (0, 1)], ignore_index=True)
    nuc.to_csv(OUT / "ibif" / "nuclei.csv", index=False)
    pd.concat([ibif(nuclei, t, "px", None) for t in (0, 1)], ignore_index=True) \
        .to_csv(OUT / "ibif" / "nuclei_px.csv", index=False)
    cel = pd.concat([ibif(cells, t) for t in (0, 1)], ignore_index=True)
    joined = combine({"nuclei": nuc, "cells": cel})
    joined.to_csv(OUT / "ibif" / "all_objects.csv", index=False)
    typed = joined.copy()
    cells_view = typed.rename(columns={f"cells: {LAYER.format(n)} mean": f"{n} mean" for n in CHANNELS})
    pheno = phenotype(cells_view)
    typed["phenotype"] = pheno
    typed["phenotype path"] = np.where(pheno == "Other", "Other", "Immune > " + pheno)
    typed["phenotype level 1"] = np.where(pheno == "Other", "Other", "Immune")
    typed["phenotype level 2"] = np.where(pheno == "Other", "unlabelled", pheno)
    typed["CD68 bright"] = typed[f"cells: {LAYER.format('CD68')} mean"] > 400
    typed.to_csv(OUT / "ibif" / "typed.csv", index=False)

    ws = OUT / "ibif" / "sample.ibif"
    (ws / "measurements").mkdir(parents=True)
    tables = {"nuclei": nuc, "cells": cel, "All objects (one row per label)": joined}
    files = {}
    for name, tab in tables.items():
        rel = "measurements/" + "".join(ch if ch.isalnum() or ch in " -_." else "_" for ch in name).strip() + ".csv"
        tab.to_csv(ws / rel, index=False)
        files[name] = rel
    # the keys save_workspace writes (ibif_napari/_workspace.py), without image layers
    (ws / "workspace.json").write_text(json.dumps({
        "format": "ibif-napari workspace", "version": 1, "layers": [],
        "dims": {"ndisplay": 2, "order": [0, 1, 2, 3], "point": [0, 0, 0, 0], "axis_labels": ["T", "Z", "Y", "X"]},
        "camera": {"center": [0, 0, 0], "zoom": 1.0, "angles": [0, 0, 90]},
        "measurements": files}, indent=1), encoding="utf-8", newline="\n")

    frame = extract_measurements_by_channel(nuclei, image[0], channel_axis=0,
                                            spacing=Spacing(tuple(SPACING)))
    export_table(frame, OUT / "vtea" / "objects.csv")
    export_table(frame, OUT / "vtea" / "objects.parquet", dictionary=False)

    import vtea_core
    versions = {"ibif_napari": ibif_version, "ibif_napari_commit": _git(Path(sys.modules["ibif_napari"].__file__).parent),
                "vtea_core": getattr(vtea_core, "__version__", None),
                "vtea_core_commit": _git(Path(vtea_core.__file__).parent),
                "numpy": np.__version__, "pandas": pd.__version__}
    (OUT / "versions.json").write_text(json.dumps(versions, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"fixtures written to {OUT}")
    print(json.dumps(versions, indent=2))


if __name__ == "__main__":
    main()
