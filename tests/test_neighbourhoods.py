"""The window engine (E3.1) and the niche tier (E3.9)."""
import json
import shutil

import numpy as np
import pandas as pd
import pytest

from metaatlas.integrate import neighbourhoods as nb


def test_spec_validation():
    with pytest.raises(ValueError):
        nb.WindowSpec(layout="grid")
    with pytest.raises(ValueError):
        nb.WindowSpec(slab="thin")
    with pytest.raises(ValueError):
        nb.WindowSpec(diameter_um=0)
    assert nb.WindowSpec().record()["diameter_um"] == 55.0


def test_hex_lattice():
    pts = nb.hex_lattice(0, 300, 0, 300, 100)
    rows = sorted({round(y, 9) for y in pts[:, 1]})
    assert np.allclose(np.diff(rows), 100 * np.sqrt(3) / 2)
    first = pts[np.isclose(pts[:, 1], 0)][:, 0]
    second = pts[np.isclose(pts[:, 1], rows[1])][:, 0]
    assert np.allclose(first, [0, 100, 200, 300]) and np.allclose(second, [50, 150, 250])


def test_disc_rect_area():
    r = 10.0
    full = np.pi * r * r
    assert nb.disc_rect_area(50, 50, r, 0, 100, 0, 100) == pytest.approx(full, rel=1e-10)
    assert nb.disc_rect_area(0, 50, r, 0, 100, 0, 100) == pytest.approx(full / 2, rel=1e-10)      # on an edge
    assert nb.disc_rect_area(0, 0, r, 0, 100, 0, 100) == pytest.approx(full / 4, rel=1e-10)       # on a corner
    assert nb.disc_rect_area(-20, 50, r, 0, 100, 0, 100) == 0.0
    # a segment: the disc centred 5 inside an edge
    seg = r * r * np.arccos(5 / r) - 5 * np.sqrt(r * r - 25)
    assert nb.disc_rect_area(5, 50, r, 0, 100, 0, 100) == pytest.approx(full - seg, rel=1e-9)


def _cells():
    return pd.DataFrame({"x": [0, 10, 27.5, 27.6, 100, 100, 200], "y": [0, 0, 0, 0, 100, 100, 200],
                         "z": [1, 2, 3, 4, 5, 15, 25], "type": ["A", "B", "A", "B", "A", "C", "C"]})


def test_windows_counts_slabs_and_members():
    cells = _cells()
    w, m = nb.windows(cells.drop(columns="z"), nb.WindowSpec(layout="cells", edge="keep", min_covered=0))
    first = w.iloc[0]                       # around (0, 0): itself, the cell at 10 and the one at 27.5 (radius)
    assert first["cells"] == 3 and first["n:A"] == 2 and first["n:B"] == 1
    assert set(m.loc[m["window"] == first["window"], "cell"]) == {0, 1, 2}
    assert np.allclose(nb.fractions(w).iloc[0][["A", "B"]], [2 / 3, 1 / 3])
    s, _ = nb.windows(cells, nb.WindowSpec(layout="cells", slab="stack", slab_um=10, edge="keep", min_covered=0),
                      z_extent=(0, 30))
    at = s[(s["x"] == 100) & (s["y"] == 100)]
    assert sorted(at["slab"].unique()) == [0, 1, 2] and set(at["thickness_um"]) == {10.0}
    per = at.drop_duplicates("slab").set_index("slab")
    assert per.loc[0, "n:A"] == 1 and per.loc[1, "n:C"] == 1 and per.loc[2, "cells"] == 0
    d, _ = nb.windows(cells, nb.WindowSpec(edge="drop"))
    assert (d["covered"] >= 0.5).all()
    k, _ = nb.windows(cells, nb.WindowSpec(edge="keep", min_covered=0))
    assert len(k) >= len(d) and (k["covered"] > 0).all()


def test_dataset_cells_with_hierarchy():
    from metaatlas.integrate.hierarchy import Hierarchy, build_mappings
    h = Hierarchy.build([{"name": "Cell", "cl": "CL:0000000"}, {"name": "Immune", "cl": "CL:0000738", "parent": "Cell"},
                         {"name": "Macrophage", "cl": "CL:0000235", "parent": "Immune"}])
    maps = build_mappings([{"source": "s", "label": "MAC", "to": "Macrophage"}], h)
    frame = pd.DataFrame({"centroid_x_um": [1.0, 2.0], "centroid_y_um": [1.0, 2.0], "centroid_z_um": [None, None],
                          "cell_type": ["MAC", "X"], "cell_type_source": ["s", "s"]})
    c = nb.dataset_cells(frame, (h, maps), depth=1)          # the root is depth 0
    assert list(c["type"]) == ["Immune", "(unmapped)"] and "z" not in c.columns
    assert list(nb.dataset_cells(frame)["type"]) == ["MAC", "X"]


def test_niche_tier(atlas, tmp_path):
    from metaatlas.vv.synth import niches as sn
    folder = tmp_path / "n"
    shutil.copytree(atlas, folder)
    info = sn.add(folder)
    assert info["datasets"] == 2 * len(pd.read_csv(folder / "truth" / "donors.csv"))
    d = pd.read_csv(folder / "truth" / "niche_donors.csv")
    # the planted effects: the injury niche is commoner in AKI, the fibrotic niche in CKD
    p = d.drop_duplicates(["donor", "niche"]).pivot_table(index="cohort", columns="niche", values="planted")
    assert p.loc["AKI", "injury"] > p.loc["REF", "injury"] and p.loc["CKD", "fibrotic"] > p.loc["REF", "fibrotic"]
    ds = pd.read_csv(folder / "manifest" / "datasets.csv")
    three = ds[ds["id"].str.endswith("-niche3d")].iloc[0]["id"]
    tab = pd.read_csv(folder / "manifest" / "data" / "niches" / f"{three}.objects.csv")
    assert tab["centroid Z (µm)"].between(0, sn.DEPTH_UM).all() and set(tab["phenotype"]) <= set(sn.TYPES)
    truth = pd.read_csv(folder / "truth" / "niches" / f"{three}.csv")
    assert len(truth) == len(tab) and set(truth["niche"]) <= set(sn.NICHES)
    assert json.loads((folder / "truth" / "niches.json").read_text())["depth_um"] == sn.DEPTH_UM


# ---- niche types (E3.3, E3.4) -------------------------------------------------------------------


def _toy_windows(rng, n=300, mods=("a",)):
    """Windows from three clearly different compositions over types X, Y, Z."""
    comps = {"n1": [0.8, 0.1, 0.1], "n2": [0.1, 0.8, 0.1], "n3": [0.1, 0.1, 0.8]}
    out = {}
    for mod in mods:
        rows = []
        for i in range(n):
            k = list(comps)[i % 3]
            c = rng.multinomial(30, comps[k])
            rows.append({"window": i, "cells": 30, "n:X": c[0], "n:Y": c[1], "n:Z": c[2], "truth": k})
        out[mod] = pd.DataFrame(rows)
    return out


def test_kmeans_and_ari():
    from metaatlas.integrate import niches as N
    assert N.ari([0, 0, 1, 1], [1, 1, 0, 0]) == 1.0
    assert abs(N.ari([0, 1, 0, 1], [0, 0, 1, 1]) + 0.5) < 1e-12
    rng = np.random.default_rng(0)
    X = np.vstack([rng.normal(0, 0.1, (50, 2)), rng.normal(5, 0.1, (50, 2))])
    c, lab, _ = N.kmeans(X, 2, seed=1)
    assert N.ari(lab, [0] * 50 + [1] * 50) == 1.0


def test_define_assign_and_unassigned():
    from metaatlas.integrate import niches as N
    W = _toy_windows(np.random.default_rng(1), mods=("a", "b"))
    d0, _ = N.define(W, ["X", "Y", "Z"], k=(2, 3, 4), seed=2)        # the rule: the largest k at least 0.8 stable
    assert d0.k == max(int(k) for k, v in d0.stability.items() if v >= 0.8)
    d, train = N.define(W, ["X", "Y", "Z"], k=3, seed=2)               # the curator's k
    assert d.k == 3 and N.ari(train["niche"], train["truth"]) == 1.0
    assert all(abs(sum(s.values()) - 1) < 1e-9 for s in d.modality_share)
    a = N.assign(d, W["b"], "b")
    assert N.ari(a["niche"], a["truth"]) == 1.0 and (a["niche"] != "(unassigned)").mean() > 0.98
    odd = pd.DataFrame({"cells": [30], "n:X": [15], "n:Y": [15], "n:Z": [0]})
    assert N.assign(d, odd, "b")["niche"].iloc[0] == "(unassigned)"
    with pytest.raises(ValueError):
        N.define({"a": W["a"].assign(cells=1)}, ["X", "Y", "Z"], min_cells=5)
    with pytest.raises(ValueError):
        d.rename(["one"])


def test_registry(tmp_path):
    from metaatlas.integrate import niches as N
    W = _toy_windows(np.random.default_rng(3))
    reg = N.NicheRegistry(tmp_path)
    d, _ = N.define(W, ["X", "Y", "Z"], name="toy", k=3, seed=4)
    v1 = reg.register(d)
    assert v1.ref == "toy@1" and reg.register(d).ref == "toy@1"
    v2 = reg.register(d.rename(["x-rich", "y-rich", "z-rich"]))
    assert v2.ref == "toy@2" and reg.get("toy").version == 2 and reg.get("toy@1").names == d.names
    assert set(N.assign(reg.get("toy@1"), W["a"], "a")["definition"]) == {"toy@1"}
    with pytest.raises(KeyError):
        reg.get("toy@9")


def test_disc_rect_areas_closed_form_matches_quadrature():
    from scipy.integrate import quad
    rng = np.random.default_rng(5)
    r = 27.5
    cx, cy = rng.uniform(-30, 130, 200), rng.uniform(-30, 130, 200)
    got = nb.disc_rect_areas(cx, cy, r, 0, 100, 0, 80)

    def ref(x0, y0):
        def chord(x):
            h = np.sqrt(max(r * r - (x - x0) ** 2, 0.0))
            return max(0.0, min(80, y0 + h) - max(0, y0 - h))
        a, b = max(0, x0 - r), min(100, x0 + r)
        kinks = [x0 + sgn * np.sqrt(max(r * r - (yy - y0) ** 2, 0)) for yy in (0, 80) for sgn in (-1, 1)] + [x0]
        pts = [p for p in kinks if a < p < b] or None     # the chord's kinks, for an accurate reference
        return quad(chord, a, b, points=pts, limit=200, epsabs=1e-11, epsrel=1e-12)[0] if a < b else 0.0
    want = np.array([ref(a, b) for a, b in zip(cx, cy, strict=True)])
    assert np.allclose(got, want, rtol=1e-8, atol=1e-8)


def test_mixture_and_rules():
    from metaatlas.integrate import niches as N
    W = _toy_windows(np.random.default_rng(6))
    d, _ = N.define(W, ["X", "Y", "Z"], k=3, seed=1)
    assert len(d.weights) == 3 and abs(sum(d.weights) - 1) < 1e-9
    assert np.allclose(sorted(max(c) for c in d.mean_composition), [0.8] * 3, atol=0.05)
    lik = N.assign(d, W["a"], "a")
    cen = N.assign(d, W["a"], "a", rule="centroid")
    assert set(lik["rule"]) == {"likelihood"} and set(cen["rule"]) == {"centroid"}
    assert N.ari(lik["niche"], lik["truth"]) == 1.0 and lik["confidence"].between(0, 1).all()
    plain, _ = N.define(W, ["X", "Y", "Z"], k=3, seed=1, refine=None)
    assert plain.weights == [] and set(N.assign(plain, W["a"], "a")["rule"]) == {"centroid"}
    with pytest.raises(ValueError):
        N.assign(plain, W["a"], "a", rule="likelihood")


def test_abundance_and_concordance():
    from metaatlas.integrate import niches as N
    d = N.NicheDefinition(name="t", types=["X"], centroids=[[0.0], [1.0]], p_unassigned=1e-3, modality_means={},
                          names=["a", "b"], mean_composition=[[1.0], [1.0]], modality_share=[{}, {}], version=3)
    w = pd.DataFrame({"donor": ["d1"] * 4 + ["d2"] * 2, "modality": ["m"] * 6, "cells": [2, 3, 4, 5, 1, 1],
                      "n:X": [2, 3, 4, 5, 1, 1], "niche": ["a", "a", "b", "(unassigned)", "(unassigned)", "(unassigned)"]})
    ab = N.abundance(w, d).set_index(["donor", "niche"])
    assert ab.loc[("d1", "a"), "windows"] == 2 and ab.loc[("d1", "a"), "proportion"] == pytest.approx(2 / 3)
    assert ab.loc[("d1", "b"), "cells"] == 4 and ab.loc[("d1", "a"), "unassigned"] == 1
    assert np.isnan(ab.loc[("d2", "a"), "proportion"]) and set(ab["definition"]) == {"t@3"}   # NA, never 0
    rng = np.random.default_rng(2)
    rows = []
    for i in range(12):
        p = rng.uniform(0.2, 0.8)
        for mod, q in (("A", p), ("B", p + 0.1)):
            n = 100
            k = int(round(q * n))
            rows += [{"donor": f"d{i}", "modality": mod, "definition": "t@3", "niche": "a", "windows": k, "total": n,
                      "proportion": k / n}, {"donor": f"d{i}", "modality": mod, "definition": "t@3", "niche": "b",
                                             "windows": n - k, "total": n, "proportion": (n - k) / n}]
    c = N.concordance(pd.DataFrame(rows), "A", "B").set_index("niche")
    assert c.loc["a", "bias"] == pytest.approx(0.1, abs=0.011) and c.loc["b", "bias"] == pytest.approx(-0.1, abs=0.011)
    assert set(c["definition"]) == {"t@3"} and c.loc["a", "n_donors"] == 12


def test_niche_specs():
    from pydantic import ValidationError

    from metaatlas.experiments.spec import Design
    from metaatlas.integrate.spec import IntegrationSpec
    base = {"name": "x", "release": "r1", "select": {"cohorts": ["REF"]}, "modalities": {"im": ["multiplex-if"]},
            "hierarchy": {"nodes": [{"name": "Cell", "cl": "CL:0000000"}]}}
    plain = IntegrationSpec(**base)
    with_n = IntegrationSpec(**base, niches={"definition": "k@1"})
    assert plain.hash() != with_n.hash() and "niches" not in plain.model_dump(exclude_none=True)
    with pytest.raises(ValidationError):
        IntegrationSpec(**base, niches={"definition": "k@1", "modalities": ["nope"]})
    with pytest.raises(ValidationError):
        IntegrationSpec(**base, niches={"definition": "k@1", "window": {"layout": "grid"}})
    d = Design(outcomes=[{"niche": {"definition": "k@1", "window": {"diameter_um": 40}}}])
    assert d.parsed_outcomes()[0][0] == "niche"
    with pytest.raises(ValidationError):
        Design(outcomes=[{"niche": {"definition": "k@1", "window": {"slab": "thin"}}}])
