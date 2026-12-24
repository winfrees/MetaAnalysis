"""E4.0: sketching and projection."""
import numpy as np
import pandas as pd

from metaatlas.unsupervised import methods as M
from metaatlas.unsupervised import sketch as SK


def test_sketch_is_stratified_seeded_and_floored():
    g = np.array(["a"] * 9000 + ["b"] * 900 + ["c"] * 20)
    s = SK.sketch_indices(g, 1000, seed=1, floor=50)
    assert np.array_equal(s, SK.sketch_indices(g, 1000, seed=1, floor=50))
    assert not np.array_equal(s, SK.sketch_indices(g, 1000, seed=2, floor=50))
    vc = pd.Series(g[s]).value_counts()
    assert vc["c"] == 20 and vc["b"] == 90 and 900 <= vc["a"] <= 910
    assert np.array_equal(SK.sketch_indices(g[:10], 50), np.arange(10))


def test_projection_reproduces_the_sketch_and_recovers_blobs():
    rng = np.random.default_rng(0)
    n, k, dim = 20000, 4, 12
    truth = rng.integers(0, k, n)
    centres = rng.normal(0, 4, (k, dim))
    batch = rng.integers(0, 2, n)
    X = centres[truth] + rng.normal(0, 1, (n, dim)) + batch[:, None] * 1.5
    sk = SK.sketch_indices(batch, 2000, seed=0)
    Xs = X[sk]
    Z = M.scale(Xs)
    P, load, _ = M.pca(Z, 6)
    mu, sd = SK.scaling(Xs)
    Pa = SK.project_scores(X, mu, sd, Z.mean(0), load, scale=True)
    assert np.allclose(Pa[sk], P, atol=1e-8)
    keys = pd.DataFrame({"b": batch})
    H = M.harmony(P, keys.iloc[sk].astype(str), seed=0)
    Ha = Pa + SK.batch_shift(P, H, keys.iloc[sk], keys)
    lab_s = M.leiden(M.graph_edges(M.knn(H, 15)), len(H), 0.2, 0)
    nn = SK.neighbours(H, Ha, 15)
    lab, conf = SK.vote(lab_s, nn)
    from sklearn.metrics import adjusted_rand_score
    assert adjusted_rand_score(truth, lab) > 0.95
    assert np.median(conf) > 0.9
    assert adjusted_rand_score(lab[sk], lab_s) > 0.95


def test_project_trajectory_averages_neighbours():
    cells = pd.DataFrame({"dataset": "d", "row": np.arange(6), "donor": "D"})
    mask = np.array([True, True, True, False, False, False])
    table = pd.DataFrame({"dataset": "d", "row": [0, 1], "donor": "D", "pseudotime": [0.2, 0.6],
                          "weight_1": [1.0, 0.2], "weight_2": [0.0, 0.8], "lineage": [1, 2], "cluster": [0, 1]})
    nn = np.array([[0, 1], [1, 0], [2, 2], [0, 1], [2, 2], [1, 1]])
    out = SK.project_trajectory(table, nn, cells, mask)
    pr = out[out["projected"]].set_index("row")
    assert set(pr.index) == {3, 5}
    assert pr.at[3, "pseudotime"] == 0.4 and pr.at[5, "pseudotime"] == 0.6 and pr.at[5, "lineage"] == 2
