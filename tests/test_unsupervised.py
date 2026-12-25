"""E4: unsupervised methods, cell states and the analysis spec (VV-UNS-* run the whole pipeline on S5)."""
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from metaatlas.unsupervised import AnalysisSpec, CellState, StateRegistry
from metaatlas.unsupervised import methods as M
from metaatlas.unsupervised.states import members, parse_rule


def _blobs(n=300, k=3, dim=10, seed=0):
    rng = np.random.default_rng(seed)
    centres = rng.normal(0, 6, (k, dim))
    lab = np.repeat(np.arange(k), n // k)
    return centres[lab] + rng.normal(0, 1, (len(lab), dim)), lab


def test_normalise_scale_and_pca():
    X = sp.csr_matrix(np.array([[1, 3, 0], [2, 2, 4], [0, 5, 5]], float))
    L = M.log_cp10k(X).toarray()
    assert np.allclose(L[0], np.log1p(np.array([1, 3, 0]) / 4 * 1e4))
    Z = M.scale(np.random.default_rng(1).normal(size=(50, 8)))
    assert np.allclose(Z.mean(0), 0, atol=1e-12)
    P, V, ve = M.pca(Z, 5)
    U, S, _ = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    assert np.allclose(np.abs(P), np.abs(U[:, :5] * S[:5]), atol=1e-10)
    assert np.all(np.diff(ve) <= 1e-12) and ve.sum() <= 1 + 1e-12
    assert np.all(V[np.argmax(np.abs(V), 0), np.arange(5)] > 0)        # signs fixed


def test_hvg_prefers_variable_genes():
    rng = np.random.default_rng(0)
    X = rng.poisson(5, (400, 30)).astype(float)
    X[:200, 3] *= 8                                                   # gene 3 differs between two groups
    L = M.log_cp10k(sp.csr_matrix(X))
    hv = M.hvg(L, np.tile(["a", "b"], 200), 5)                        # batches across the groups
    assert 3 in hv and len(hv) == 5
    assert 3 not in M.hvg(L, np.repeat(["a", "b"], 200), 5)            # within-batch: a batch difference is not variable


def test_leiden_finds_blobs_and_is_seeded():
    pytest.importorskip("leidenalg")
    P, lab = _blobs()
    e = M.graph_edges(M.knn(P, 15))
    a = M.leiden(e, len(P), 0.3, seed=0)
    assert M.ari(a, lab) > 0.99
    assert np.array_equal(a, M.leiden(e, len(P), 0.3, seed=0))
    st = M.stability(P, a, np.repeat(np.arange(10), 30), 0.3, seeds=2, repeats=2)
    assert st["ari_seeds"] > 0.99 and st["ari_leave_donors_out"] > 0.95


def test_mixing_and_conservation_metrics():
    P, lab = _blobs()
    rng = np.random.default_rng(0)
    mixed = rng.integers(0, 2, len(P))
    assert M.lisi(P, mixed, 30).mean() > 1.8                         # batches mixed
    assert M.lisi(P, lab, 30).mean() < 1.05                          # types apart
    assert M.kbet(P, mixed, seed=0) < 0.15 and M.kbet(P, lab, seed=0) > 0.9
    assert M.silhouette(P, lab) > 0.5
    merged = P.copy()
    merged[lab == 1] = P[lab == 0] + rng.normal(0, 0.1, P[lab == 0].shape)
    q = M.label_conservation(P, merged, lab)
    assert q["over_corrected"] and not M.label_conservation(P, P, lab)["over_corrected"]


def test_dominated_flags_one_donor_cluster():
    lab = np.array([0] * 50 + [1] * 50)
    donors = pd.DataFrame({"donor": ["a", "b"] * 25 + ["c"] * 50})
    d = M.dominated(lab, donors, 0.5)
    assert d.set_index("cluster")["flagged"].to_dict() == {0: False, 1: True}


def test_diffusion_pseudotime_orders_a_line():
    rng = np.random.default_rng(0)
    t = np.sort(rng.random(400))
    P = np.column_stack([np.cos(3 * t), np.sin(3 * t), rng.normal(0, 0.02, 400)])
    dc, lam = M.diffusion_map(P, 15, 5)
    pt = M.dpt(dc, lam, int(np.argmin(t)))
    from scipy.stats import spearmanr
    assert spearmanr(pt, t).statistic > 0.95 and pt.min() == 0 and pt.max() == 1


def test_declared_pseudotime_ignores_side_branches():
    pt = np.array([[0.1, 0.1], [0.5, np.nan], [np.nan, 0.9], [0.3, 0.8]])
    w = np.array([[1, 1], [1, 0], [0, 1], [0, 1]], float)
    out = M.declared_pseudotime(pt, w, [0])
    assert np.allclose(out, [0.1, 0.5, np.nan, 0.3], equal_nan=True)


def test_states_rules_within_and_registry(tmp_path):
    assert parse_rule("LRP2 > 4 and HAVCR1 <= 2.5") == [("LRP2", ">", 4.0), ("HAVCR1", "<=", 2.5)]
    with pytest.raises(ValueError):
        parse_rule("LRP2 high")
    with pytest.raises(ValueError):
        CellState("x", {"labels": ["PT"], "rule": "A > 1"})
    pt = CellState("PT", {"labels": ["PT"]})
    hi = CellState("hi", {"rule": "A > 1", "within": "PT"})
    cl = CellState("c", {"clusters": [1]})
    labels = np.array(["PT", "PT", "EC", "PT"], dtype=object)
    expr = {"A": np.array([2.0, 0.5, 3.0, 1.5])}
    assert members(hi, labels, expr.get, others={"PT": pt}).tolist() == [True, False, False, True]
    assert members(cl, labels, clusters={0.5: np.array([0, 1, 1, 0])}, resolution=0.5).tolist() == \
        [False, True, True, False]
    with pytest.raises(ValueError):
        members(CellState("z", {"rule": "B > 1"}), labels, lambda g: np.full(4, np.nan))
    reg = StateRegistry(tmp_path)
    a = reg.register(hi)
    assert a.version == 1 and reg.register(hi).version == 1
    b = reg.register(CellState("hi", {"rule": "A > 2", "within": "PT"}))
    assert b.version == 2 and reg.get("hi@1").definition["rule"] == "A > 1" and reg.versions("hi") == [1, 2]


def test_spec_validates_states_and_trajectories():
    base = {"name": "a", "release": "r1", "select": {"cohorts": ["REF"]}, "states": {"PT": {"labels": ["PT"]}, "h": {"rule": "A > 1"}},
            "trajectories": [{"name": "t", "scope": "PT", "start": "h", "ends": ["h"]}]}
    s = AnalysisSpec.model_validate(base)
    assert s.integrate.method == "harmony" and s.hash() == AnalysisSpec.model_validate(base).hash()
    with pytest.raises(ValueError):
        AnalysisSpec.model_validate({**base, "trajectories": [{"name": "t", "scope": "PT", "start": "nope",
                                                                "ends": ["h"]}]})
    with pytest.raises(ValueError):
        AnalysisSpec.model_validate({**base, "cluster": {"resolution": []}})
    with pytest.raises(ValueError):
        AnalysisSpec.model_validate({**base, "states": {"x": {"labels": []}}, "trajectories": []})


def test_pseudotime_slopes_take_out_the_shared_curve():
    from metaatlas.experiments.aggregate import pseudotime_slopes
    rows = []
    for unit, shift, extra in (("a", 0.0, 0.0), ("b", 0.3, 0.0), ("c", 0.0, 2.0)):
        for b in range(5):
            x = (b + 0.5) / 5
            # a curved shared profile; unit c also rises by `extra` per unit pseudotime
            cpm = 2 ** (8 - 6 * (x - 0.5) ** 2 + extra * x)
            rows.append({"unit": unit, "bin": b, "centre": x, "gene": "G", "count": cpm * 10 * (1 + shift),
                         "library": 1e7, "cells": 50})
    sl = pseudotime_slopes(pd.DataFrame(rows), min_cells=10, min_bins=3).set_index("unit")["slope"]
    assert abs(sl["a"] - sl["b"]) < 1e-6            # a level difference is not a slope
    assert sl["c"] - sl["a"] == pytest.approx(2.0, abs=0.05)
    few = pseudotime_slopes(pd.DataFrame(rows).assign(cells=5), min_cells=10)
    assert few.empty


# ---- feature spaces (E4.1) ----------------------------------------------------------------------

def test_space_of_picks_the_technology():
    from metaatlas.unsupervised.features import space_of
    assert space_of(["snrnaseq", "visium"]) == "rna"
    assert space_of(["xenium"]) == "xenium"
    assert space_of(["3d-cytometry", "multiplex-if"]) == "imaging"
    assert space_of(["xenium"], "rna") == "rna"
    with pytest.raises(ValueError, match="imaging and sequencing"):
        space_of(["snrnaseq", "multiplex-if"])


def test_log_per_area_and_robust_scale():
    from metaatlas.unsupervised.features import log_per_area, robust_scale
    X = sp.csr_matrix(np.array([[2, 0], [3, 6]], float))
    L = log_per_area(X, [50.0, 300.0]).toarray()
    assert np.allclose(L, np.log1p(np.array([[4, 0], [1, 2]], float)))
    # a gain per site on the bright cells only (background untouched) is removed by the quantile scale
    rng = np.random.default_rng(0)
    bright = rng.random(4000) < 0.3
    y = np.arcsinh((100 + 1500 * bright) * np.exp(rng.normal(0, 0.2, 4000)) / 150)
    g = np.repeat(["A", "B"], 2000)
    y2 = np.where(g == "B", np.arcsinh((100 + 1500 * 1.6 * bright) * np.exp(rng.normal(0, 0.2, 4000)) / 150), y)
    Z = robust_scale(y2[:, None], g)[:, 0]
    a, b = Z[(g == "A") & bright].mean(), Z[(g == "B") & bright].mean()
    raw = y2[(g == "B") & bright].mean() - y2[(g == "A") & bright].mean()
    assert abs(a - b) < 0.05 < raw


def test_imaging_columns_pool_by_target_and_list_the_rest():
    from metaatlas.unsupervised.features import imaging_columns

    def dic(rows):
        return pd.DataFrame([{"column": c, "kind": "intensity", "objects": "cells", "marker": m, "stat": "mean",
                              "target_hgnc": h} for c, m, h in rows])
    d = {"a": dic([("cells: DAPI mean", "DAPI", None), ("cells: CD3E mean", "CD3E", "HGNC:1674"),
                   ("cells: CD3E (2) mean", "CD3E", "HGNC:1674"), ("cells: SOX9 mean", "SOX9", "HGNC:11204")]),
         "b": dic([("cells: CD3E mean", "CD3E", "HGNC:1674"), ("cells: DAPI mean", "DAPI", None)])}
    cols, excluded = imaging_columns(d)
    assert cols == {"CD3E": {"a": ["cells: CD3E mean", "cells: CD3E (2) mean"], "b": ["cells: CD3E mean"]}}
    assert excluded == [{"feature": "SOX9", "reason": "not on every panel", "datasets": ["a"]}]
    with pytest.raises(ValueError, match="SOX9"):
        imaging_columns(d, markers=["SOX9"])


def test_partition_methods_and_settings():
    pytest.importorskip("vtea_core")
    P, lab = _blobs(300, 3, seed=2)
    for m in ("kmeans", "gmm"):
        got, _ = M.partition(P, m, 3, seed=0)
        assert M.ari(got, lab) > 0.99
    got, extra = M.partition(P, "auto", (2, 6), seed=0)
    assert set(extra["bic"]) == set(range(2, 7))
    from metaatlas.unsupervised.spec import Cluster
    assert Cluster(method="kmeans", n=[5, 3]).settings() == [3.0, 5.0]
    assert Cluster(method="auto", n=[2, 8]).settings() == [0.0]
    with pytest.raises(ValueError, match="give n"):
        Cluster(method="gmm")
    with pytest.raises(ValueError, match="not one of the settings"):
        Cluster(resolution=[0.5], choose=1.0)


def _domain_grid(noise=1.0, seed=0):
    """Two regions on a hexagonal lattice (left and right halves), 2-D profiles, a fifth of the
    spots shallow (noisier)."""
    from metaatlas.vv.synth.visium import lattice
    rng = np.random.default_rng(seed)
    xy = lattice(0, 1500, 0, 1500)[:, :2]
    lab = (xy[:, 0] > 750).astype(int)
    depth = np.where(rng.random(len(xy)) < 0.2, 0.1, 1.0)
    Y = np.c_[lab * 2.0, np.zeros(len(xy))] + rng.normal(0, noise, (len(xy), 2)) / np.sqrt(depth)[:, None]
    return xy, lab, depth, Y


def test_domains_smoothing_helps_and_zero_is_the_plain_mixture():
    from metaatlas.unsupervised import domains as D
    xy, lab, depth, Y = _domain_grid()
    W = D.section_weights(xy, np.zeros(len(xy)), 150)
    assert np.allclose(np.asarray(W.sum(1)).ravel()[(xy[:, 0] > 200) & (xy[:, 0] < 1300) & (xy[:, 1] > 200)
                                                     & (xy[:, 1] < 1300)], 6)         # six neighbours inside
    plain = D.fit(Y, W, 2, 0.0, depth=depth)
    alone = D.fit(Y, None, 2, 0.0, depth=depth)
    assert np.allclose(plain["q"], alone["q"])
    smooth = D.fit(Y, W, 2, 3.0, depth=depth)
    a0, a3 = M.ari(plain["q"].argmax(1), lab), M.ari(smooth["q"].argmax(1), lab)
    assert a3 > a0 + 0.1 and a3 > 0.8
    shallow = depth < 1
    assert M.ari(smooth["q"][shallow].argmax(1), lab[shallow]) > M.ari(plain["q"][shallow].argmax(1), lab[shallow])
    assert smooth["t"][0] > 0                          # the technical term is found
    assert np.allclose(smooth["q"].sum(1), 1) and smooth["q"].sum(0)[0] >= smooth["q"].sum(0)[1]
    # sections never neighbour each other
    W2 = D.section_weights(np.r_[xy, xy], np.r_[np.zeros(len(xy)), np.ones(len(xy))], 150).tocoo()
    assert np.all((W2.row < len(xy)) == (W2.col < len(xy)))
    # a start from the truth stays there
    o = D.fit(Y, W, 2, 3.0, depth=depth, init=lab)
    assert M.ari(o["q"].argmax(1), lab) >= a3 - 0.02
    with pytest.raises(ValueError):
        D.fit(Y, W, 1)


def test_regress_depth_and_calibration():
    from metaatlas.unsupervised import domains as D
    rng = np.random.default_rng(3)
    tot = rng.lognormal(8, 0.5, 400)
    Y = np.c_[np.log1p(tot) * 3 + rng.normal(0, 1, 400), rng.normal(0, 1, 400)]
    R = D.regress_depth(Y, tot)
    assert abs(np.corrcoef(R[:, 0], np.log1p(tot))[0, 1]) < 1e-8
    assert np.allclose(R.mean(0), Y.mean(0)) and np.allclose(D.regress_depth(Y, np.ones(400)), Y)
    c = D.calibration([0.55, 0.65, 0.97, 0.99], [True, False, True, True])
    assert [r["spots"] for r in c] == [1, 1, 2] and c[-1]["correct"] == 1.0


def test_domains_spec_and_clusters_of_domains(tmp_path):
    from metaatlas.experiments import aggregate
    from metaatlas.experiments.spec import Clusters
    s = AnalysisSpec.model_validate({"name": "d", "release": "r1", "select": {"cohorts": ["REF"]}, "domains": {"n": 3}, "reduce": {"scale": False}})
    assert s.domains.smoothing == 3.0 and s.domains.depth == "regress" and not s.reduce.scale
    with pytest.raises(ValueError):
        AnalysisSpec.model_validate({"name": "d", "release": "r1", "select": {"cohorts": ["REF"]}, "domains": {"n": 1}})
    run = tmp_path / "analyses" / "a" / "runs" / "r1"
    run.mkdir(parents=True)
    (run / "run.json").write_text('{"version": 1, "finished": "x"}')
    pd.DataFrame({"dataset": ["d1", "d1", "d2"], "row": [0, 1, 0], "p_0": [0.9, 0.2, 0.5],
                  "p_1": [0.1, 0.8, 0.5]}).to_parquet(run / "domains.parquet")
    units = pd.DataFrame({"dataset_id": ["d1", "d2"], "unit": ["u1", "u2"]})

    class Store:
        root = tmp_path / "objects"
    tab, notes = aggregate.clusters(Store(), units, Clusters(analysis="a", of="domains"))
    got = tab.set_index(["unit", "cell_type"])["count"]
    assert got[("u1", "domain 0")] == pytest.approx(1.1) and got[("u2", "domain 1")] == pytest.approx(0.5)
    assert tab.groupby("unit")["proportion"].sum().round(12).eq(1).all() and "expected spots" in notes[-1]
    (run / "domains.parquet").unlink()
    with pytest.raises(ValueError, match="no spatial domains"):
        aggregate.clusters(Store(), units, Clusters(analysis="a", of="domains"))


def test_gradient_between_domains():
    from metaatlas.unsupervised import domains as D
    rng = np.random.default_rng(0)
    a, b = np.zeros(3), np.array([2.0, 0, 0])
    Y = np.vstack([a + rng.normal(0, 0.01, (20, 3)), b + rng.normal(0, 0.01, (20, 3)), [[1.0, 5, 0]]])
    q = np.zeros((41, 2))
    q[:20, 0] = q[20:40, 1] = 1
    q[40] = 0.0                    # a spot of neither domain: not in their means
    g, info = D.gradient(Y, q, None, 0, 1, steps=0)
    assert np.allclose(g[:20], 0, atol=0.02) and np.allclose(g[20:40], 1, atol=0.02)
    assert abs(g[40] - 0.5) < 0.02 and info["distance"] == pytest.approx(2, abs=0.02)
    # smoothing: a spot between neighbours at 0 and 1 moves toward their mean; an isolated one keeps its value
    W = sp.csr_matrix(([1.0, 1.0], ([0, 0], [1, 20])), shape=(41, 41))
    gs, _ = D.gradient(Y, q, W, 0, 1, steps=1)
    assert gs[0] == pytest.approx(0.5 * g[0] + 0.25 * (g[1] + g[20]))
    assert gs[5] == g[5]
    with pytest.raises(ValueError, match="has no spots"):
        D.gradient(Y, np.c_[q[:, 0], np.zeros(41)], None, 0, 1)
    with pytest.raises(ValueError, match="two different domains"):
        AnalysisSpec.model_validate({"name": "x", "release": "r1", "select": {}, "domains": {
            "n": 3, "gradients": [{"start": 1, "end": 1}]}})
    with pytest.raises(ValueError, match="twice"):
        AnalysisSpec.model_validate({"name": "x", "release": "r1", "select": {}, "domains": {
            "n": 3, "gradients": [{"start": 0, "end": 1}, {"start": 0, "end": 1}]}})


def test_label_transfer_confidence_support_and_cross_validation():
    from metaatlas.unsupervised import transfer as TR
    rng = np.random.default_rng(1)
    centres = {"A": (0, 0), "B": (6, 0), "C": (0, 6)}

    def blob(c, n):
        return rng.normal(centres[c], 0.5, (n, 2))
    H_ref = np.vstack([blob("A", 100), blob("B", 100)])
    lab = np.array(["A"] * 100 + ["B"] * 100)
    donors = np.tile(["d1", "d2", "d3", "d4"], 50)
    H_q = np.vstack([blob("A", 50), blob("B", 50), blob("C", 50)])
    clusters = np.r_[np.zeros(100, int), np.ones(100, int), np.zeros(50, int), np.ones(50, int), np.full(50, 2)]
    ref_mask = np.r_[np.ones(200, bool), np.zeros(150, bool)]
    sup = TR.support(clusters, ref_mask)
    assert sup[2] == 0 and sup[0] == pytest.approx(sup[1])
    out, classes = TR.transfer(H_ref, lab, H_q, k=10, query_support=sup.reindex(clusters[200:]).to_numpy())
    assert classes == ["A", "B"]
    assert (out["label"][:50] == "A").all() and (out["label"][50:100] == "B").all()
    assert (out["status"][100:] == TR.NOVEL).all() and out["label"][100:].isna().all()
    assert np.allclose(out[["p:A", "p:B"]].sum(axis=1), 1) and (out["confidence"][:100] > 0.99).all()
    # without clusters nothing is novel; a high bar leaves cells unlabelled as low confidence
    out2, _ = TR.transfer(H_ref, lab, H_q, k=10, min_confidence=1.01)
    assert (out2["status"] == TR.LOW).all() and out2["label"].isna().all()
    cv = TR.leave_donor_out(H_ref, lab, donors, k=10)
    assert cv["donors"] == 4 and cv["accuracy"] == 1.0 and cv["recall"] == {"A": 1.0, "B": 1.0}
    assert TR.leave_donor_out(H_ref, lab, np.full(200, "d1"))["accuracy"] is None
    with pytest.raises(ValueError, match="give a modality or datasets"):
        AnalysisSpec.model_validate({"name": "x", "release": "r1", "select": {},
                                     "transfer": {"reference": {}, "query": {"modality": ["xenium"]}}})


def test_correspondence_links_and_combination():
    """E4.9: markers by profile correlation, labels by composition, the same cells corrected
    for chance; the combined match and a flag where the links disagree."""
    from metaatlas.unsupervised import correspondence as C
    genes = ["A", "B", "C"]
    prot = pd.DataFrame([[5, 0, 0], [0, 4, 1], [0, 1, 6]], index=[10, 11, 12], columns=genes, dtype=float)
    rna = pd.DataFrame([[0, 3, 0], [9, 1, 1], [1, 0, 8]], index=[0, 1, 2], columns=genes, dtype=float)
    mk = C.marker_link(prot, rna)
    assert mk.idxmax(axis=1).tolist() == [1, 0, 2]
    with pytest.raises(ValueError, match="shared target"):
        C.marker_link(prot[["A"]], rna)
    # labels, through a mapping onto coarser nodes
    mp = {"PT-S1": "PT", "PT-S3": "PT"}
    pc = C.composition([10, 10, 11, 12, 12], pd.Series(["PT-S1", "PT-S3", "EC", "Pod", None]).map(lambda x: mp.get(x, x)))
    rc = C.composition([1, 0, 2], ["PT", "EC", "Pod"])
    lb = C.label_link(pc, rc)
    assert lb.loc[10, 1] == pytest.approx(1.0) and lb.loc[10, 0] == 0 and lb.loc[12].idxmax() == 2
    # the same cells: protein 10 and 11 both lie in RNA 1 (a split type scores fully); random links score ~0
    p = np.array([10] * 50 + [11] * 50 + [12] * 100)
    r = np.array([1] * 48 + [0] * 2 + [1] * 50 + [2] * 95 + [0] * 5)
    cl, ct = C.cell_link(p, r)
    assert cl.loc[11, 1] == pytest.approx(1.0) and cl.loc[10, 1] > 0.9 and cl.loc[10, 2] == 0
    assert int(ct.to_numpy().sum()) == 200
    rng = np.random.default_rng(0)
    big_p, big_r = rng.integers(0, 3, 20000), rng.integers(0, 4, 20000)
    assert C.cell_link(big_p, big_r)[0].to_numpy().max() < 0.05
    # combined: protein 11's markers say RNA 0, its cells RNA 1 -> flagged
    pairs, m = C.combine({"markers": mk, "labels": lb, "cells": cl})
    assert len(pairs) == 9 and {"markers", "labels", "cells", "score"} <= set(pairs.columns)
    m = m.set_index("protein_cluster")
    assert m.loc[10, "match"] == 1 and m.loc[12, "match"] == 2 and not m.loc[10, "disagree"]
    assert m.loc[11, "best_markers"] == 0 and m.loc[11, "best_cells"] == 1 and m.loc[11, "disagree"]
    assert (m["confidence"] >= 0).all()
    with pytest.raises(ValueError, match="no link"):
        C.combine({"markers": None})


def test_domains_keep_the_better_of_two_starts():
    from metaatlas.unsupervised import domains as D
    for seed in range(4):
        xy, _, depth, Y = _domain_grid(noise=1.6, seed=seed)
        W = D.section_weights(xy, np.zeros(len(xy)), 150)
        r = D.fit(Y, W, 3, 3.0, depth=depth, seed=seed)
        assert r["start"] in ("spots", "neighbours")
        one = D.fit(Y, W, 3, 3.0, depth=depth, init=D._init(Y, 3, seed).argmax(1))
        assert r["objective"] >= one["objective"] - 1e-3 * abs(one["objective"])
    assert D.fit(Y, W, 3, 0.0, depth=depth)["start"] == "spots"              # without a prior: the plain mixture


def test_an_undeclared_side_branch_does_not_take_cells_of_the_trunk():
    pytest.importorskip("vtea_core")
    rng = np.random.default_rng(2)
    s = rng.uniform(0, 10, 1200)
    up = rng.random(1200) < 0.5
    y = np.where(s > 5, (s - 5) * np.where(up, 1, -1), 0.0)
    P = np.vstack([np.c_[s, y, np.zeros(1200)] + rng.normal(0, 0.15, (1200, 3)),
                   np.c_[np.full(12, 4.0), np.zeros(12), np.full(12, 40.0)] + rng.normal(0, 0.15, (12, 3))])
    lab = np.r_[np.where(s < 2.5, 0, np.where(s < 5, 1, np.where(up, 2, 3))), np.full(12, 4)]
    assert M.trajectory(P, lab, 0, [2, 3]).n_lineages == 3                 # the 12 outliers make a third
    traj, inside = M.declared_trajectory(P, lab, 0, [2, 3])
    assert traj.n_lineages == 2 and inside[:1200].all() and not inside[1200:].any()
    assert np.isfinite(M.declared_pseudotime(traj.pseudotime, traj.weights, [0, 1])).all()


def test_pseudotime_slopes_do_not_differ_for_a_shared_curve():
    """Groups placed differently along a gene's bell-shaped curve, with levels of their own and not
    every unit in every bin: no difference in slope, but a planted one is found."""
    from scipy import stats

    from metaatlas.experiments.aggregate import pseudotime_slopes
    rng = np.random.default_rng(8)
    rows = []
    for u in range(40):
        late = u >= 20
        pt = np.clip(rng.beta(3, 3 if late else 6, 700), 0, 1)
        b = np.minimum((pt * 5).astype(int), 4)
        level = rng.normal(0, 0.4, 60)
        for j in range(5):
            x = pt[b == j]
            if not len(x):
                continue
            bell = (1 + 5 * np.exp(-0.5 * ((x - 0.45) / 0.2) ** 2))[:, None] * np.exp(level) * 3e-4
            bell[:, 0] *= np.exp(1.5 * late * x)
            rows.append(pd.DataFrame({"unit": f"u{u:02d}", "bin": j, "centre": x.mean(), "gene": [f"g{k:02d}" for k in range(60)],
                                      "count": rng.poisson(bell.sum(0) * 5000), "library": 5000.0 * len(x), "cells": len(x)}))
    s = pseudotime_slopes(pd.concat(rows)).pivot(index="unit", columns="gene", values="slope")
    p = stats.ttest_ind(s.to_numpy()[s.index >= "u20"], s.to_numpy()[s.index < "u20"]).pvalue
    assert p[0] < 1e-6 and (p[1:] < 0.05).mean() <= 0.10


def test_start_cells_are_not_mislabelled_cells_at_the_far_end():
    rng = np.random.default_rng(4)
    s = np.sort(rng.uniform(0, 1, 800))
    P = np.c_[4 * s, rng.normal(0, 0.15, (800, 2))]
    start = s < 0.4
    start[-1] = True                                       # the marker rule also picks the very last cell
    P[-1, 0] = 6
    dc, lam = M.diffusion_map(P, 15, 5)
    i = M.start_cells(dc, lam, 2, start)
    t = M.mean_dpt(dc, lam, i)
    assert 15 <= len(i) <= 20 and (s[i] < 0.4).all() and np.corrcoef(t, s)[0, 1] > 0.9
    assert t.min() == 0 and t.max() == 1
    assert (i == M.start_cells(dc, lam, 2, start)).all()
