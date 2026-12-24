"""E3.11: adjacent sections (integrate.adjacent, the catalogue link, the spec's limits)."""
import json

import numpy as np
import pandas as pd
import pytest
from pydantic import ValidationError

from metaatlas.catalog.manifest import read_affine
from metaatlas.catalog.models import Dataset
from metaatlas.integrate import adjacent as A
from metaatlas.integrate.spec import Adjacent


def _tissue(rng, n=6000):
    """Cells in an asymmetric shape (an L with a hole), so a rotation is identifiable."""
    xy = rng.uniform(0, 1000, (n * 2, 2))
    keep = ((xy[:, 0] < 400) | (xy[:, 1] < 350)) & (np.hypot(xy[:, 0] - 200, xy[:, 1] - 700) > 120)
    return xy[keep][:n]


def test_status_and_limits():
    assert A.status(10, 20, 100) == "ok"
    assert A.status(40, 20, 100) == "flagged"
    assert A.status(150, 20, 100) == "refused"
    assert A.status(None, 20, 100) == "refused"
    with pytest.raises(ValidationError):
        Adjacent(modality="visium", flag_um=100, refuse_um=20)
    assert Adjacent(modality="visium").limits()["flag_um"] == 20.0


def test_catalogue_link():
    base = {"id": "D1-visium", "specimen": "S1", "modality": "visium"}
    d = Dataset(**base, adjacent="D1-if", adjacent_distance_um=10)
    assert d.data()["adjacent"] == "D1-if"
    assert "adjacent" not in Dataset(**base).data()          # older records keep their hash
    for bad in ({"adjacent": "D1-visium", "adjacent_distance_um": 10}, {"adjacent": "D1-if"},
                {"adjacent_distance_um": 10}):
        with pytest.raises(ValidationError):
            Dataset(**base, **bad)


def test_read_affine(tmp_path):
    f = tmp_path / "a.json"
    f.write_text(json.dumps({"matrix": [[1, 0, 5], [0, 1, -3], [0, 0, 1]]}))
    assert read_affine(f) == [[1, 0, 5], [0, 1, -3]]
    for body in ({"matrix": [[1, 0], [0, 1]]}, {"matrix": [[0, 0, 0], [0, 0, 0]]}):
        f.write_text(json.dumps(body))
        with pytest.raises(ValueError):
            read_affine(f)


def test_register_recovers_a_similarity():
    rng = np.random.default_rng(3)
    vis = _tissue(rng)
    M = A.similarity(12.0, 1.02, 40.0, -25.0, (500, 500))
    adj = A.apply(M, _tissue(rng))                     # another sample of the same tissue, moved
    g = A.Grid(-100, 1100, -100, 1100, 10)
    he = A.Density(vis, 10, 15).at(g.xy).reshape(g.shape)
    reg = A.register(he, g, A.Density(adj, 10, 15))
    pts = rng.uniform(0, 1000, (200, 2))
    err = np.hypot(*(A.apply(reg["matrix"], pts) - A.apply(M, pts)).T)
    assert np.sqrt((err ** 2).mean()) < 8.0
    assert abs(reg["rotation_deg"] - 12.0) < 1.5
    assert reg["uncertainty_um"] > 0 and reg["score"] > 0.5
    back = A.to_visium(reg["matrix"])(A.apply(reg["matrix"], pts))
    assert np.allclose(back, pts)


def test_spot_counts_and_compare():
    rng = np.random.default_rng(1)
    cells = rng.uniform(0, 600, (8000, 2))
    types = np.where(cells[:, 0] < 300, "A", "B")
    spots = np.array([[100.0, 300.0], [500.0, 300.0], [300.0, 300.0], [5.0, 5.0]])
    dens = A.Density(cells, 10, 15)
    c = A.spot_counts(spots, cells, types, ["A", "B"], dens, lambda xy: xy)
    assert c.loc[0, "n:B"] == 0 and c.loc[1, "n:A"] == 0 and c.loc[2, "n:A"] > 0 and c.loc[2, "n:B"] > 0
    assert c.loc[0, "coverage"] == 1.0 and c.loc[3, "coverage"] < 0.8          # a corner spot is an edge spot
    P = pd.DataFrame({"A": [1.0, 0.0, 0.5, 0.5], "B": [0.0, 1.0, 0.5, 0.5]})
    tab, s = A.compare(P, c, np.array([True, True, True, False]))
    assert s["spots_compared"] == 3 and s["dominant_agreement"] == pytest.approx(1.0, abs=0.34)
    assert (tab["ccc"] > 0.9).all() and (tab["mae"] < 0.1).all()
    assert A.ccc([1, 2, 3], [1, 2, 3]) == pytest.approx(1.0)


def test_inside_fills_gaps_smaller_than_a_spot_only():
    g = np.stack(np.meshgrid(np.arange(0, 800, 8.0), np.arange(0, 800, 8.0)), -1).reshape(-1, 2)
    far = lambda c, r: np.hypot(*(g - c).T) > r                                                       # noqa: E731
    cells = g[far((200, 200), 28) & far((550, 550), 75)]                    # a small thin place and a real hole
    dens = A.Density(cells, 10, 10)
    points = np.array([[200.0, 200.0], [550.0, 550.0], [400.0, 100.0], [-60.0, 400.0]])
    assert dens.at(points[:1])[0] < 0.5 * dens.level                        # thin by itself
    assert dens.inside(points).tolist() == [True, False, True, False]
    assert dens.inside(points, gap_um2=0).tolist() == [False, False, True, False]
