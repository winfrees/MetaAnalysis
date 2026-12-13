"""E3.3 gene programmes: scores, records, and the programme split of composition niches."""
import numpy as np
import pandas as pd
import pytest

from metaatlas.integrate import niches as N
from metaatlas.integrate.programmes import Programme, ProgrammeRegistry, scores

TYPES = ["A", "B", "C"]


def test_scores_formula_and_na():
    counts = np.array([[4, 0, 6, 90], [0, 0, 0, 100], [1, 1, 0, 0]], float)
    genes = ["g1", "g2", "g3", "other"]
    p = Programme(name="p", genes={"g1": 1.0, "g2": 1.0, "g3": 2.0})
    got = scores(counts, genes, [p])["p"].to_numpy()
    lib = counts.sum(1)
    want = np.log1p((counts[:, 0] + counts[:, 1] + 2 * counts[:, 2]) / 4 / lib * 1e4)
    assert np.allclose(got, want)
    off = Programme(name="off", genes={"g1": 1.0, "x": 1.0, "y": 1.0})       # 1/3 measured < 0.5
    assert scores(counts, genes, [off])["off"].isna().all()
    with pytest.raises(ValueError):
        Programme(name="bad", genes={"g1": -1.0})


def test_registry_versions(tmp_path):
    reg = ProgrammeRegistry(tmp_path)
    a = reg.register(Programme(name="p", genes={"g1": 1.0}))
    assert a.version == 1 and reg.register(Programme(name="p", genes={"g1": 1.0})).version == 1
    b = reg.register(Programme(name="p", genes={"g1": 1.0, "g2": 1.0}))
    assert b.version == 2 and reg.get("p@1").genes == {"g1": 1.0} and reg.get("p").version == 2


def _windows(rng, n, comp, prog=None):
    c = rng.multinomial(12, comp, size=n)
    w = pd.DataFrame({f"n:{t}": c[:, i] for i, t in enumerate(TYPES)})
    w["cells"] = c.sum(1)
    if prog is not None:
        w["p:inj"] = prog
    return w


def test_split_by_programme_and_group_in_imaging():
    rng = np.random.default_rng(0)
    one, two = [0.8, 0.1, 0.1], [0.1, 0.1, 0.8]
    high = rng.random(200) < 0.4
    spots = pd.concat([_windows(rng, 200, one, np.where(high, 2.0, 0.5) + rng.normal(0, 0.2, 200)),
                       _windows(rng, 150, two, 0.5 + rng.normal(0, 0.2, 150))], ignore_index=True)
    imaging = pd.concat([_windows(rng, 150, one), _windows(rng, 150, two)], ignore_index=True)
    d, train = N.define({"visium": spots, "if2d": imaging}, TYPES, k=2, seed=1, programmes=["inj@1"])
    assert len(d.settings["splits"]) == 1
    sp = d.settings["splits"][0]
    assert len(d.names) == 3 and sp["high"].endswith("(inj high)")
    v = train[train["modality"] == "visium"].iloc[:200]
    acc = np.mean((v["niche"] == sp["high"]).to_numpy() == high)
    assert acc > 0.95
    g = N.equivalent_groups(d)
    pair = [x for x in g if len(x) == 2]
    assert len(pair) == 1 and {d.names[j] for j in pair[0]} == {sp["niche"], sp["high"]}
    group = N.group_name(d, pair[0])
    a = N.assign(d, imaging, modality="if2d")
    first = a.iloc[:150]
    assert (first["niche"] == group).mean() > 0.9 and first.loc[first["niche"] == group, "equivalent_group"].all()
    assert not a.iloc[150:]["niche"].str.contains(" | ", regex=False).any()
    b = N.assign(d, spots, modality="visium")
    assert not b["niche"].str.contains(" | ", regex=False).any()
    assert np.mean((b.iloc[:200]["niche"] == sp["high"]).to_numpy() == high) > 0.95


def test_no_split_without_bimodality_and_digest_unchanged():
    rng = np.random.default_rng(1)
    spots = pd.concat([_windows(rng, 200, [0.8, 0.1, 0.1], rng.normal(1, 0.3, 200)),
                       _windows(rng, 200, [0.1, 0.1, 0.8], rng.normal(1, 0.3, 200))], ignore_index=True)
    d, _ = N.define({"visium": spots}, TYPES, k=2, seed=1, programmes=["inj@1"])
    assert d.settings["splits"] == [] and len(d.names) == 2
    plain, _ = N.define({"visium": spots.drop(columns=["p:inj"])}, TYPES, k=2, seed=1)
    assert "programmes" not in plain.content() and N.equivalent_groups(plain) == [[0], [1]]
