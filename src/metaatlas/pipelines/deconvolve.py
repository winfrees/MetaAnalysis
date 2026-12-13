"""Deconvolution as a pipeline step (extension E2, task E2.5): the `deconvolution` adapter.

    metaatlas_pipeline_version: 1
    name: rctd-visium
    version: 1
    adapter: deconvolution
    requires: {modality: [visium], qc: [passed]}
    steps:
      - method: rctd                       # nnls (built in), rctd, cell2location, enigma
        reference: atlas-snrna@1           # a registered reference (metaatlas reference build), with its version
        result: rctd                       # optional: the stored result's method name (default: method)
        settings: {doublet_mode: full}     # passed to the method
        command: [conda, run, -n, metaatlas-rctd, Rscript, "{scripts}/rctd.R", "{input}", "{output}"]
        timeout: 14400

The step runs on each Visium dataset that fits the contract. Its result is stored as
`<result>@<reference>` in the deconvolution store (`metaatlas.deconvolution`), checked as an
imported table is. The method, its settings, the reference and the command are in the step, so
they are in the pipeline's hash and each step's cache key. A changed reference is a new
version, so it is never a cached result. The data's checksums are in the key too. Runs go
through the engine, like any pipeline: locally, in a process pool, or as a SLURM array.

**Built in: `nnls`.** Non-negative least squares of each spot's counts on the reference's
signatures (genes measured in both), normalised to proportions. It is fast, has no
dependencies, and serves as a baseline and as the end-to-end test of the machinery
(VV-VIZ-09). It does not model over-dispersion, platform effects or doublets as RCTD and
cell2location do.

**External methods** run `command`. The placeholders are:
- `{input}`: a folder with the spots;
- `{output}`: an empty folder;
- `{reference}`: the reference's folder;
- `{scripts}`: the wrapper scripts shipped with metaatlas (`metaatlas.pipelines.deconv_scripts`).

The input folder holds:

| File | Contents |
|---|---|
| `spots/matrix.mtx.gz`, `spots/genes.tsv`, `spots/barcodes.tsv` | counts of the spots under tissue (genes × spots), restricted to the genes both measure |
| `spots/positions.csv` | barcode, x_um, y_um (spot centres in µm) |
| `spots.h5ad` | the same as AnnData (spots × genes, `obsm["spatial"]` in µm), when anndata is installed |
| `job.json` | method, settings, reference name and folder, the shared genes, the dataset |

The program writes `proportions.csv` (rows sum to 1) or `abundances.csv` (estimated cells, as
cell2location gives) to `{output}`: a barcode column and one column per reference type.
Standard output and error are kept with the step. See docs/deconvolution.md for the
environments the wrappers need, and how to install them.
"""
from __future__ import annotations

import gzip
import io
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

METHODS = ("nnls", "rctd", "cell2location", "enigma")
SCRIPTS = Path(__file__).resolve().parent / "deconv_scripts"
MIN_GENES = 20


class DeconvolutionAdapter:
    name = "deconvolution"

    def versions(self):
        import scipy
        return {"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__}

    def steps(self, spec):
        from .adapters import StepError
        if len(spec.steps) != 1:
            raise StepError("a deconvolution pipeline has one step")
        s = spec.steps[0]
        if s.get("method") not in METHODS:
            raise StepError(f"method must be one of {', '.join(METHODS)}")
        ref = s.get("reference") or ""
        if "@" not in ref:
            raise StepError("reference: name@version (a registered reference; the version keeps results reproducible)")
        if s["method"] != "nnls" and not s.get("command"):
            raise StepError(f"method {s['method']}: give the command that runs it (see docs/deconvolution.md)")
        if any(c in str(s.get("result", s["method"])) for c in "/\\:@"):
            raise StepError("result: a name without slashes, colons or @")
        return [s.get("name", "deconvolve")]

    def depends(self, spec, index):
        return []

    def _spots(self, ctx):
        from ..catalog.manifest import uri_to_path
        from ..io.visium import Outs
        from .adapters import StepError
        f = next((f for f in ctx.files if f.get("format") == "visium"), None)
        if f is None:
            raise StepError(f"{ctx.dataset['id']}: no Visium output (a file with format visium)")
        o = Outs.open(uri_to_path(f["uri"]))
        m, feats, barcodes = o.matrix()
        pos = o.positions()
        under = pos[pos["in_tissue"].astype(int) == 1]
        idx = pd.Series(np.arange(len(barcodes)), index=barcodes)
        under = under[under["barcode"].isin(idx.index)]
        mpp = o.microns_per_pixel()
        m = m[idx.loc[under["barcode"]].to_numpy()]
        xy = pd.DataFrame({"barcode": under["barcode"].to_numpy(),
                           "x_um": under["pxl_col_in_fullres"].to_numpy(float) * mpp,
                           "y_um": under["pxl_row_in_fullres"].to_numpy(float) * mpp})
        gene = feats["type"].to_numpy() == "Gene Expression"
        return m[:, np.flatnonzero(gene)], list(feats["name"].to_numpy()[gene]), xy

    def run(self, spec, index, ctx):
        from .adapters import StepError
        s = spec.steps[0]
        if ctx.store is None:
            raise StepError("the step needs the store folder (for the reference)")
        ref_dir = Path(ctx.store) / "references" / s["reference"]
        if not (ref_dir / "reference.json").exists():
            raise StepError(f"no reference {s['reference']!r} (build it: metaatlas reference build)")
        sig = pd.read_parquet(ref_dir / "signatures.parquet")
        m, genes, xy = self._spots(ctx)
        shared = [g for g in genes if g in set(sig.index)]
        if len(shared) < int(s.get("min_genes", MIN_GENES)):
            raise StepError(f"only {len(shared)} genes are measured in both the spots and the reference")
        col = {g: i for i, g in enumerate(genes)}
        m = m.tocsc()[:, [col[g] for g in shared]].tocsr()
        if s["method"] == "nnls":
            table, kind = nnls(m, sig.loc[shared]), "proportions"
            table.insert(0, "barcode", xy["barcode"].to_numpy())
        else:
            table, kind = self._external(s, ctx, m, shared, xy, ref_dir)
        table.to_csv(ctx.out / "result.csv", index=False)
        (ctx.out / "deconvolution.json").write_text(json.dumps(
            {"method": s["method"], "result": s.get("result", s["method"]), "reference": s["reference"],
             "kind": kind, "genes_used": len(shared), "spots": int(len(xy)), "dataset": ctx.dataset["id"]},
            indent=1) + "\n", encoding="utf-8", newline="\n")

    def _external(self, s, ctx, m, genes, xy, ref_dir):
        import scipy.io
        import scipy.sparse as sp

        from .adapters import StepError
        work = ctx.out / "input"
        (work / "spots").mkdir(parents=True)
        buf = io.BytesIO()
        scipy.io.mmwrite(buf, sp.coo_matrix(m.T))
        (work / "spots" / "matrix.mtx.gz").write_bytes(gzip.compress(buf.getvalue(), mtime=0))
        pd.Series(genes).to_csv(work / "spots" / "genes.tsv", index=False, header=False)
        xy["barcode"].to_csv(work / "spots" / "barcodes.tsv", index=False, header=False)
        xy.to_csv(work / "spots" / "positions.csv", index=False)
        try:
            import anndata
            a = anndata.AnnData(X=sp.csr_matrix(m, dtype=np.float32), obs=pd.DataFrame(index=xy["barcode"].to_numpy()),
                                var=pd.DataFrame(index=genes))
            a.obsm["spatial"] = xy[["x_um", "y_um"]].to_numpy(float)
            a.write_h5ad(work / "spots.h5ad")
        except ImportError:
            pass
        (work / "job.json").write_text(json.dumps({"method": s["method"], "settings": s.get("settings", {}),
                                                   "reference": s["reference"], "reference_folder": str(ref_dir),
                                                   "genes": genes, "dataset": ctx.dataset["id"]}, indent=1),
                                       encoding="utf-8", newline="\n")
        outdir = ctx.out / "output"
        outdir.mkdir()
        subst = {"{input}": str(work), "{output}": str(outdir), "{reference}": str(ref_dir), "{scripts}": str(SCRIPTS)}
        cmd = []
        for a in s["command"]:
            a = str(a)
            for k, v in subst.items():
                a = a.replace(k, v)
            cmd.append(a)
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=s.get("timeout", 14400),
                                  env={**os.environ, "METAATLAS_DATASET": ctx.dataset["id"]})
        except FileNotFoundError as e:
            raise StepError(f"{cmd[0]!r} not found: is the method's environment installed? "
                            "(docs/deconvolution.md)") from e
        (ctx.out / "stdout.txt").write_text(proc.stdout, encoding="utf-8")
        (ctx.out / "stderr.txt").write_text(proc.stderr, encoding="utf-8")
        if proc.returncode != 0:
            raise StepError(f"{s['method']} exited with status {proc.returncode}: {proc.stderr.strip()[-800:]}")
        found = [k for k in ("proportions", "abundances") if (outdir / f"{k}.csv").exists()]
        if not found:
            raise StepError(f"{s['method']} wrote no proportions.csv or abundances.csv")
        kind = found[0]
        t = pd.read_csv(outdir / f"{kind}.csv")
        t = t.rename(columns={t.columns[0]: "barcode"})
        unknown = set(t["barcode"].astype(str)) - set(xy["barcode"])
        if unknown:
            raise StepError(f"{s['method']} returned {len(unknown)} barcode(s) that are not spots under tissue")
        import shutil
        shutil.rmtree(work)
        return t, kind

    def objects(self, spec, folders, dataset, channels):
        return None        # results go to the deconvolution store (collect), not to object tables

    def collect(self, catalog, spec, dataset, folder, step_key) -> dict | None:
        """Store a step's result in the deconvolution store (once per step key)."""
        from ..deconvolution import DeconvolutionStore
        s = spec.steps[0]
        st = DeconvolutionStore.of(catalog)
        method = s.get("result", s["method"])
        old = st.meta(dataset, f"{method}@{s['reference']}")
        if old and old.get("step_key") == step_key:
            return old
        from ..references import ReferenceRegistry
        try:
            states = (ReferenceRegistry.of(catalog).get(s["reference"]).get("states") or {}).get("columns") or {}
        except Exception:       # an external reference not in the registry: no states
            states = {}
        return st.import_table(catalog, dataset, Path(folder) / "result.csv", method, s["reference"],
                               mapping={k: v["type"] for k, v in states.items()} or None,
                               replace=True, origin=f"pipeline {spec.ref}",
                               extra={"pipeline": spec.ref, "pipeline_hash": spec.hash(), "step_key": step_key,
                                      "method_settings": s.get("settings", {}), "algorithm": s["method"]})


def nnls(counts, signatures: pd.DataFrame) -> pd.DataFrame:
    """Per spot: non-negative least squares of its counts on the signatures (genes × types),
    as proportions. Spots with no counts get none (all 0: reported at import)."""
    from scipy.optimize import nnls as _nnls
    A = signatures.to_numpy(float)
    X = counts.toarray() if hasattr(counts, "toarray") else np.asarray(counts, float)
    out = np.zeros((X.shape[0], A.shape[1]))
    for i, y in enumerate(X):
        if y.sum() <= 0:
            continue
        w, _ = _nnls(A, y.astype(float))
        out[i] = w / w.sum() if w.sum() > 0 else 0.0
    return pd.DataFrame(out, columns=[str(c) for c in signatures.columns])
