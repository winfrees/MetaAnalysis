"""Checks for extension E2, step 1 (single-cell views): VV-VIZ-01, 02, 06 and 07.

They use tier S3 (snRNA-seq AnnData with a planted UMAP and PCA and a doublet score), through
`LocalService`, against an independent reading of the `.h5ad` files with anndata and NumPy.
"""
from __future__ import annotations

import inspect
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import Context, Result

GENES = ["LRP2", "NPHS1", "CD68", "PECAM1"]


def _service(ctx):
    from ...service.local import LocalService
    from .integration import setup
    folder, cat, run = setup(ctx)
    return folder, cat, LocalService(cat)


def _h5ad(folder, ds):
    import anndata
    a = anndata.read_h5ad(folder / "manifest" / "data" / f"{ds}.h5ad")
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    return a, X.astype(np.float64)      # counts, computed in double precision as the store does


def _snrna(cat):
    return sorted(d["id"] for d in cat.records("dataset") if d["modality"] == "snrnaseq"
                  and d.get("qc") in ("passed", None, ""))


def _norm(X):
    lib = X.sum(1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log1p(np.where(lib > 0, X / lib * 1e4, np.nan))


# ---- VV-VIZ-01 ----------------------------------------------------------------------------


def viz01_views_exact(ctx: Context) -> Result:
    res = Result()
    folder, cat, svc = _service(ctx)
    sets = _snrna(cat)
    donor_of = {d["id"]: d["donor"] for d in svc.datasets()}
    # embedding: the file's UMAP, cell for cell
    bad_emb = []
    for ds in sets:
        a, _ = _h5ad(folder, ds)
        e = svc.dataset_embedding(ds, basis="umap", max_points=10 ** 7)
        got = np.array([[r["x"], r["y"]] for r in e["rows"]])
        if got.shape != a.obsm["X_umap"].shape or not np.allclose(got, a.obsm["X_umap"], rtol=0, atol=1e-6) \
                or [r["value"] for r in e["rows"]] != list(a.obs["cell_type"].astype(str)):
            bad_emb.append(ds)
    res.add("the embedding view shows the file's embedding and labels, cell for cell", not bad_emb,
            f"{len(sets) - len(bad_emb)} of {len(sets)} datasets", "all (≤ 1e-6)")
    # dot plot over all of them, against anndata + NumPy
    body = {"release": "r1", "datasets": sets, "genes": GENES}
    dp = pd.DataFrame(svc.dotplot(body)["rows"]).set_index(["gene", "type"])
    vals, X_all, labels = [], [], []
    for ds in sets:
        a, X = _h5ad(folder, ds)
        g = [list(a.var_names).index(x) for x in GENES]
        vals.append(_norm(X)[:, g])
        X_all.append(X[:, g])
        labels += list(a.obs["cell_type"].astype(str))
    V, C, L = np.vstack(vals), np.vstack(X_all), np.array(labels)
    err_frac, err_mean = 0.0, 0.0
    for j, gene in enumerate(GENES):
        for t in np.unique(L):
            m = L == t
            ref_f, ref_m = float((C[m, j] > 0).mean()), float(np.nanmean(V[m, j]))
            row = dp.loc[(gene, t)]
            err_frac = max(err_frac, abs(row["fraction"] - ref_f))
            err_mean = max(err_mean, abs(row["mean"] - ref_m) / max(abs(ref_m), 1e-12))
    res.add("dot plot fractions and means equal NumPy on the files", err_frac == 0 and err_mean < 1e-12,
            f"fraction error {err_frac:.1e}; relative mean error {err_mean:.1e}", "exact; 1e-12")
    # heat map per donor (pseudobulk log2 CPM within a type) and violin donor means
    t0 = "PT-S1"
    hm = pd.DataFrame(svc.heatmap({**body, "type": t0})["rows"]).set_index(["gene", "donor"])
    vi = svc.violin({"release": "r1", "datasets": sets, "gene": "LRP2", "cohorts": ["REF", "AKI", "CKD"],
                     "types": [t0]})
    vd = pd.DataFrame(vi["donors"]).set_index("donor")
    err_hm, err_vi = 0.0, 0.0
    per_donor = {}
    for ds in sets:
        a, X = _h5ad(folder, ds)
        m = a.obs["cell_type"].astype(str).to_numpy() == t0
        d = donor_of[ds]
        s = per_donor.setdefault(d, [np.zeros(X.shape[1]), [], list(a.var_names)])
        s[0] += X[m].sum(0)
        s[1].append(_norm(X)[m, list(a.var_names).index("LRP2")])
    for d, (sums, vlist, names) in per_donor.items():
        lib = sums.sum()
        for gene in GENES:
            ref = np.log2(sums[names.index(gene)] / lib * 1e6 + 1)
            err_hm = max(err_hm, abs(hm.loc[(gene, d), "log2cpm"] - ref) / max(ref, 1e-12))
        if d in vd.index:
            err_vi = max(err_vi, abs(vd.loc[d, "mean"] - float(np.nanmean(np.concatenate(vlist)))))
    res.add("heat map donor values (pseudobulk log2 CPM) and violin donor means equal NumPy",
            err_hm < 1e-12 and err_vi < 1e-12, f"heat map {err_hm:.1e} (relative); donor means {err_vi:.1e}", "1e-12")
    # QC histograms
    bad_qc = []
    for ds in sets:
        a, _ = _h5ad(folder, ds)
        q = {x["metric"]: x for x in svc.dataset_qc(ds)["distributions"]}
        for col in ("total_counts", "n_genes_by_counts", "doublet_score"):
            counts, _ = np.histogram(a.obs[col].to_numpy(float), bins=40)
            if [h["cells"] for h in q[col]["histogram"]] != counts.tolist():
                bad_qc.append(f"{ds}:{col}")
    res.add("QC histograms equal NumPy's histograms of the file's QC columns", not bad_qc,
            f"{3 * len(sets) - len(bad_qc)} of {3 * len(sets)}", "all")
    return res


# ---- VV-VIZ-02 ----------------------------------------------------------------------------


def viz02_binning(ctx: Context) -> Result:
    from ... import views
    res = Result()
    folder, cat, svc = _service(ctx)
    bad_sum, bad_members = [], []
    checked = 0
    for ds in _snrna(cat):
        a, _ = _h5ad(folder, ds)
        x, y = a.obsm["X_umap"][:, 0].astype(float), a.obsm["X_umap"][:, 1].astype(float)
        e = svc.dataset_embedding(ds, max_points=100, bins=15)
        if sum(r["cells"] for r in e["rows"]) != a.n_obs:
            bad_sum.append(ds)
        size = max(x.max() - x.min(), y.max() - y.min()) / 15
        ix, iy = np.floor((x - x.min()) / size).astype(int), np.floor((y - y.min()) / size).astype(int)
        for r in e["rows"][:: max(1, len(e["rows"]) // 6)]:
            want = set(np.asarray(a.obs_names)[(ix == r["ix"]) & (iy == r["iy"])])
            b = svc.dataset_bin(ds, view="umap", ix=r["ix"], iy=r["iy"], bins=15, limit=10000)
            checked += 1
            if {c["id"] for c in b["rows"]} != want or b["cells"] != r["cells"]:
                bad_members.append(f"{ds}:{r['ix']},{r['iy']}")
    res.add("bin counts sum to the number of cells", not bad_sum, f"{len(bad_sum)} datasets wrong", "none")
    res.add("a clicked bin lists exactly its cells", not bad_members, f"{checked - len(bad_members)} of {checked} bins",
            "all")
    # quantitative bins: the mean of the cells inside
    ds = _snrna(cat)[0]
    a, X = _h5ad(folder, ds)
    e = svc.dataset_embedding(ds, color="gene:LRP2", max_points=100, bins=10)
    v = X[:, list(a.var_names).index("LRP2")]
    x, y = a.obsm["X_umap"][:, 0].astype(float), a.obsm["X_umap"][:, 1].astype(float)
    err = 0.0
    for r in e["rows"]:
        m = views.bin_members(x, y, r["ix"], r["iy"], 10)
        err = max(err, abs(r["value"] - float(v[m].mean())))
    res.add("a binned gene view gives each bin its cells' mean count", err < 1e-9, f"{err:.1e}", "1e-9")
    return res


# ---- VV-VIZ-06 ----------------------------------------------------------------------------

E2_ENDPOINTS = ("dataset_embedding", "dataset_bin", "genes", "dotplot", "heatmap", "violin", "dataset_qc")


def viz06_web_path(ctx: Context) -> Result:
    from ...gui import plotspec
    from ...service import ENDPOINTS, contract
    res = Result()
    folder, cat, svc = _service(ctx)
    src = inspect.getsource(contract.cases)
    missing = [e for e in E2_ENDPOINTS if e not in ENDPOINTS or f'("{e}"' not in src]
    res.add("every new endpoint is declared and has contract cases (in-process against REST, run by VV-GUI-04)",
            not missing, ", ".join(missing) or f"{len(E2_ENDPOINTS)} endpoints", "all")
    sets = _snrna(cat)
    specs = [svc.dataset_embedding(sets[0])["spec"], svc.dataset_embedding(sets[0], max_points=50)["spec"],
             svc.dotplot({"release": "r1", "datasets": sets, "genes": GENES})["spec"],
             svc.heatmap({"release": "r1", "datasets": sets, "genes": GENES})["spec"],
             svc.violin({"release": "r1", "datasets": sets, "gene": "LRP2", "cohorts": ["REF", "AKI"],
                         "contrast": ["AKI", "REF"], "types": ["PT-S1"]})["spec"]]
    specs += list(svc.dataset_qc(sets[0])["specs"].values())
    probs = [p for s in specs for p in plotspec.problems(s)]
    res.add("every view is a valid plot specification", not probs, "; ".join(probs[:3]) or f"{len(specs)} valid",
            "no problems")
    notes = Path(__file__).resolve().parents[2] / "gui" / "web"
    text = (notes / "datasets.md").read_text(encoding="utf-8") + (notes / "genes.md").read_text(encoding="utf-8")
    paths = [ENDPOINTS[e].path for e in E2_ENDPOINTS]
    absent = [p for p in paths if f"`{p}`" not in text]
    res.add("the web-readiness notes list every new endpoint", not absent, ", ".join(absent) or "all listed", "all")
    return res


# ---- VV-VIZ-07 ----------------------------------------------------------------------------


def viz07_scale(ctx: Context) -> Result:
    import scipy.sparse as sp

    from ... import views
    from ...expression import ExpressionStore
    res = Result()
    n = int(ctx.limits["viz07_cells"])
    rng = np.random.default_rng([ctx.spec.seed, 77])
    genes = [f"G{i:03d}" for i in range(30)]
    m = sp.random(n, len(genes), density=0.3, format="csc", random_state=np.random.RandomState(7),
                  data_rvs=lambda k: rng.integers(1, 20, k)).astype(np.int32)
    es = ExpressionStore(ctx.scratch("viz07"))
    feats = pd.DataFrame({"id": genes, "name": genes, "type": "Gene Expression"})
    emb = rng.normal(0, 3, (n, 2)).astype(np.float32)
    es.write("big", m, feats, [str(i) for i in range(n)], embeddings={"umap": emb})
    t = time.perf_counter()
    e = es.embedding("big", "umap")
    labels = rng.integers(0, 12, n).astype(str)
    rows, mode, _ = views.points_or_bins(e[:, 0], e[:, 1], labels, "nominal", max_points=50000, bins=200)
    t_emb = time.perf_counter() - t
    t = time.perf_counter()
    g = es.genes("big", ["G007"])
    t_gene = time.perf_counter() - t
    ok_counts = sum(r["cells"] for r in rows) == n and np.array_equal(g["G007"].to_numpy(),
                                                                      m[:, 7].toarray().ravel())
    res.metrics.update(cells=n, embedding_seconds=round(t_emb, 3), gene_seconds=round(t_gene, 3), bins=len(rows))
    res.add(f"the embedding of {n:,} cells is binned in under 3 s", t_emb < 3.0, f"{t_emb:.2f} s ({mode})", "< 3 s")
    res.add(f"a gene over {n:,} cells is read in under 1 s", t_gene < 1.0, f"{t_gene:.3f} s", "< 1 s")
    res.add("and both are exact (every cell binned; the gene's counts)", ok_counts, "exact", "exact")
    return res


CHECKS = {f.__name__: f for f in (viz01_views_exact, viz02_binning, viz06_web_path, viz07_scale)}
