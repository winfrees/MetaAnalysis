"""E4.10: per-donor progression, its concordance between technologies, and regions."""
import numpy as np
import pandas as pd
import pytest

from metaatlas.unsupervised import progression as P

INFO = {"method": "slingshot", "lineage_of_end": {"A": 1, "B": 2}}


def _cells(rng, donors, n=300, noise=0.0, swap=False):
    rows = []
    for k, (d, (m, f)) in enumerate(donors.items()):
        pt = np.clip(rng.normal(m, 0.1, n) + rng.normal(0, noise), 0, 1)
        past = rng.random(n) < 0.6
        on_b = rng.random(n) < f
        w1 = np.where(past, np.where(on_b, 0.1, 1.0), 1.0)
        w2 = np.where(past, np.where(on_b, 1.0, 0.1), 1.0)
        rows.append(pd.DataFrame({"dataset": f"ds{k}", "donor": d, "row": np.arange(n), "pseudotime": pt,
                                  "weight_1": w1, "weight_2": w2, "lineage": np.where(on_b, 2, 1)}))
    return pd.concat(rows, ignore_index=True)


def _donors(rng, n=15):
    return {f"D{i:02d}": (rng.uniform(0.2, 0.8), rng.uniform(0.2, 0.8)) for i in range(n)}


def test_donor_progression_measures():
    t = pd.DataFrame({"unit": ["u"] * 4, "pseudotime": [0.1, 0.2, 0.3, np.nan],
                      "weight_1": [1.0, 0.1, 1.0, 1.0], "weight_2": [1.0, 1.0, 0.1, 1.0]})
    out, notes = P.donor_progression(t, INFO)
    v = out.set_index("measure")["value"]
    assert v[P.PSEUDOTIME] == pytest.approx(0.2)
    assert v["share A"] == pytest.approx(0.5) and v["share B"] == pytest.approx(0.5)
    assert out.set_index("measure")["cells"]["share A"] == 2
    out, notes = P.donor_progression(t, INFO, min_cells=5)
    assert out.empty and notes
    out, _ = P.donor_progression(t, {"method": "dpt"})
    assert list(out["measure"]) == [P.PSEUDOTIME]


def test_concordance_agrees_on_shared_donors_and_not_when_shuffled():
    rng = np.random.default_rng(0)
    donors = _donors(rng)
    a = P.cells_progression(_cells(rng, donors), INFO, "rna", reps=50)
    b = P.cells_progression(_cells(rng, donors), INFO, "protein", reps=50)
    assert set(a["measure"]) == {P.PSEUDOTIME, "share A", "share B"}
    assert (a["var"] > 0).all()
    cc = P.concordance(pd.concat([a, b]), reps=200)
    assert set(cc["verdict"]) == {"agree"}
    assert (cc["ccc"] > 0.9).all() and (cc["expected_low"] < cc["expected_ccc"]).all()
    perm = dict(zip(sorted(donors), rng.permutation(sorted(donors)), strict=True))
    cc = P.concordance(pd.concat([a, b.assign(unit=b["unit"].map(perm))]), reps=200)
    assert (cc.set_index("measure").loc[P.PSEUDOTIME, "verdict"]) == "disagree"


def test_pseudotime_is_standardised_so_scale_differences_agree():
    rng = np.random.default_rng(1)
    donors = _donors(rng)
    a = P.cells_progression(_cells(rng, donors), INFO, "rna", reps=50)
    b = P.cells_progression(_cells(rng, donors), INFO, "visium", reps=50)
    m = b["measure"] == P.PSEUDOTIME
    b.loc[m, "value"] = 0.3 + 0.4 * b.loc[m, "value"]
    b.loc[m, "var"] *= 0.16
    row = P.concordance(pd.concat([a, b]), reps=200).set_index("measure").loc[P.PSEUDOTIME]
    assert row["scale"] == "standardised" and row["verdict"] == "agree"
    assert abs(row["bias"]) < 1e-9


def test_spots_progression_and_regions():
    rng = np.random.default_rng(2)
    ref = {"states": {"type": "PT", "columns": {"s1": {"pseudotime": 0.1, "lineage": None},
                                                "s2": {"pseudotime": 0.8, "lineage": "PT failed"},
                                                "s3": {"pseudotime": 0.7, "lineage": "PT repaired"}}}}
    n = 60
    x = rng.dirichlet([1, 1, 1], n)
    pt = x @ np.array([0.1, 0.8, 0.7])
    spots = pd.DataFrame({"dataset": "v1", "donor": "D1", "barcode": [f"b{i}" for i in range(n)],
                          "PT": rng.uniform(0.02, 0.9, n), "s1": x[:, 0], "s2": x[:, 1], "s3": x[:, 2],
                          "pseudotime": pt, "region": np.where(np.arange(n) < 30, "cortex", "injury")})
    out = P.spots_progression(spots, ref, reps=20).set_index("measure")
    keep = spots["PT"] >= 0.05
    w = spots["PT"][keep]
    assert out.loc[P.PSEUDOTIME, "value"] == pytest.approx((spots["pseudotime"][keep] * w).sum() / w.sum())
    f = (spots["s2"] * spots["PT"])[keep].sum() / ((spots["s2"] + spots["s3"]) * spots["PT"])[keep].sum()
    assert out.loc["share PT failed", "value"] == pytest.approx(f)
    reg = P.by_region(spots, region="region", weight="PT").set_index("region")
    assert set(reg.index) == {"cortex", "injury"}
    assert reg.loc["cortex", "cells"] == pytest.approx(spots["PT"][:30].sum())
    cells = _cells(rng, {"D1": (0.5, 0.5)}, n=100).assign(region=lambda d: np.where(d["row"] < 50, "a", "b"))
    reg = P.by_region(cells, INFO, region="region")
    assert {"share A", "share B"} <= set(reg.columns) and reg["cells"].sum() == 100
