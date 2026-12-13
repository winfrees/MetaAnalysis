"""E2.6: spatial statistics over spots (stats.spot_spatial) and their experiment outcomes."""
import numpy as np
import pytest

from metaatlas.experiments.spec import Autocorrelation, Spatial
from metaatlas.stats import spot_spatial as ss


def _lattice(rows=16, cols=16):
    return np.array([(c * 100 + (r % 2) * 50, r * 86.6) for r in range(rows) for c in range(cols)], float)


def test_weights_are_the_six_nearest_on_the_lattice():
    xy = _lattice()
    W = ss.weights(xy, 150)
    assert (W != W.T).nnz == 0 and W.diagonal().sum() == 0
    deg = np.asarray(W.sum(1)).ravel()
    assert deg.max() == 6 and np.median(deg) == 6
    assert ss.weights(xy, 50).nnz == 0


def test_moran_matches_dense_formula_and_flags_constant_genes():
    rng = np.random.default_rng(0)
    xy = _lattice()
    W = ss.weights(xy, 150)
    X = np.c_[rng.normal(size=len(xy)), xy[:, 0] / 100 + rng.normal(size=len(xy)) * 0.2, np.full(len(xy), 3.0)]
    r = ss.morans_i(X, W, ["noise", "gradient", "flat"]).set_index("gene")
    Wd = W.toarray()
    for j, g in enumerate(["noise", "gradient"]):
        z = X[:, j] - X[:, j].mean()
        assert r.loc[g, "I"] == pytest.approx(len(z) / Wd.sum() * z @ Wd @ z / (z @ z), rel=1e-12)
    assert r.loc["gradient", "z"] > 10 and abs(r.loc["noise", "z"]) < 4
    assert np.isnan(r.loc["flat", "I"]) and r.loc["noise", "expected"] == pytest.approx(-1 / (len(xy) - 1))


def test_soft_enrichment_finds_co_located_mixtures():
    rng = np.random.default_rng(1)
    xy = _lattice(20, 20)
    left = xy[:, 0] < xy[:, 0].mean()
    P = np.where(left[:, None], [0.5, 0.5, 0.0], [0.0, 0.1, 0.9]) + rng.uniform(0, 0.05, (len(xy), 3))
    P /= P.sum(1, keepdims=True)
    e = ss.enrichment(P, ss.weights(xy, 150), ["a", "b", "c"], 100, rng).set_index(["from", "to"])
    assert e.loc[("a", "b"), "z"] > 3 and e.loc[("a", "c"), "z"] < -3 and e.loc[("c", "c"), "z"] > 3
    # one-hot mixtures: the hard statistic (mean count of `to` neighbours per `from` spot)
    lab = np.array(list("abc"))[P.argmax(1)]
    one = (lab[:, None] == np.array(list("abc"))).astype(float)
    W = ss.weights(xy, 150)
    soft = ss.enrichment(one, W, list("abc"), 20, rng).set_index(["from", "to"])["observed"]
    Wd = W.toarray()
    for a in "abc":
        for b in "abc":
            ia, ib = lab == a, lab == b
            if ia.any():
                assert soft[(a, b)] == pytest.approx(Wd[np.ix_(ia, ib)].sum() / ia.sum())


def test_outcome_specs():
    s = Spatial(**{"from": "Podocyte", "to": "Endothelial", "radius_um": 150, "source": "spots",
                   "result": "rctd@atlas@1"})
    assert s.source == "spots"
    with pytest.raises(ValueError, match="names its deconvolution result"):
        Spatial(**{"from": "a", "to": "b", "source": "spots"})
    with pytest.raises(ValueError, match="source: spots"):
        Spatial(**{"from": "a", "to": "b", "result": "x@y"})
    assert Autocorrelation(genes=["LRP2"]).radius_um == 150
    with pytest.raises(ValueError):
        Autocorrelation(genes=[])
