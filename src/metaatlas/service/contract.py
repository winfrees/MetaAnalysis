"""Contract cases (task M7.13, requirement VV-GUI-04): for every endpoint, requests whose
answers must be identical from `LocalService` and from `RestService` against the server.

`cases(service)` gives, for the demo store (`metaatlas-vv demo`), a list of
`(endpoint, kwargs, mode)`:
- "equal": both return equal JSON;
- "error": both raise `ServiceError` with the same status;
- "job": both start a job that ends "done" with results of the same shape.

`check(local, rest)` runs them all and returns one row per case; `missing()` lists endpoints
without a case (there must be none).
"""
from __future__ import annotations

from . import ENDPOINTS, ServiceError


def cases(service) -> list[tuple[str, dict, str]]:
    from ..vv.synth.demo import EXPERIMENT, INTEGRATION, NICHE_INTEGRATION
    datasets = service.datasets()
    ds = next(d["id"] for d in datasets if d["modality"] == "multiplex-if")
    xen = next(d["id"] for d in datasets if d["modality"] == "xenium")
    sn = next(d["id"] for d in datasets if d["modality"] == "snrnaseq" and not d["id"].endswith("-s5"))   # S3, with embeddings
    vis = next(d["id"] for d in datasets if d["modality"] == "visium")
    sel = {"release": "r1", "modality": ["snrnaseq"], "cohorts": ["REF", "AKI"]}
    exp = service.experiments()[0]
    runs = service.integrations()
    integ = next(r for r in runs if r["integration"] == INTEGRATION["name"])
    nich = next(r for r in runs if r["integration"] == NICHE_INTEGRATION["name"])
    nn = nich["integration"], nich["run_id"]
    nds = service.integration_niches(*nn)["datasets"]
    if2d, nvis = (next(r["dataset"] for r in nds if r["modality"] == m) for m in ("if2d", "visium"))
    ans = service.analyses()  # none where the demo was built without the unsupervised extras
    pipes = service.pipelines()
    ref_a, ref_b = (f"{p['name']}@{p['version']}" for p in pipes[:2])
    small = {**EXPERIMENT, "name": "contract-exp", "design": {**EXPERIMENT["design"], "outcomes": [{"composition": {}}],
                                                               "models": {"composition": ["propeller"]}}}
    integ_spec = {**INTEGRATION, "name": "contract-int", "plugins": []}
    return [
        ("info", {}, "equal"),
        ("releases", {}, "equal"),
        ("tree", {"release": "r1"}, "equal"),
        ("tree", {"release": "no-such-release"}, "error"),
        ("coverage", {"release": "r1"}, "equal"),
        ("cohorts", {}, "equal"),
        ("cohort_preview", {"body": {"query": 'sex == "female"', "donors": ["D0001", "X9"]}}, "equal"),
        ("cohort_preview", {"body": {"query": "sex =="}}, "error"),
        ("cohort_balance", {"cohort": ["REF", "AKI"]}, "equal"),
        ("cohort_balance", {"cohort": ["NOPE"]}, "error"),
        ("datasets", {"where": 'modality == "snrnaseq"', "cohort": ["AKI"]}, "equal"),
        ("datasets", {"where": "modality =="}, "error"),
        ("dataset", {"dataset": ds, "release": "r1"}, "equal"),
        ("dataset", {"dataset": "no/such dataset"}, "error"),
        ("dataset_objects", {"dataset": ds, "limit": 25}, "equal"),
        ("dataset_qc", {"dataset": xen, "release": "r1"}, "equal"),
        ("dataset_qc", {"dataset": ds}, "error"),
        ("dataset_genes", {"dataset": xen, "q": "LR", "limit": 10}, "equal"),
        ("dataset_genes", {"dataset": ds}, "error"),
        ("dataset_spatial", {"dataset": xen}, "equal"),
        ("dataset_spatial", {"dataset": xen, "color": "gene:LRP2", "max_points": 50, "bins": 10}, "equal"),
        ("dataset_spatial", {"dataset": xen, "color": "gene:NOT-A-GENE"}, "error"),
        ("dataset_qc", {"dataset": sn}, "equal"),
        ("dataset_spots", {"dataset": vis}, "equal"),
        ("dataset_spots", {"dataset": vis, "color": "gene:HAVCR1", "res": "none"}, "equal"),
        ("dataset_spots", {"dataset": xen}, "error"),
        ("dataset_spots", {"dataset": vis, "color": "deconv:synthetic@noisy:dominant", "res": "none"}, "equal"),
        ("dataset_spots", {"dataset": vis, "color": "deconv:synthetic@noisy:Podocyte", "res": "none"}, "equal"),
        ("dataset_spots", {"dataset": vis, "color": "deconv:nope@x:PT"}, "error"),
        ("dataset_image", {"dataset": vis, "res": "hires", "x0": 300.0, "x1": 700.0, "y0": 300.0, "y1": 700.0,
                           "max_px": 256}, "equal"),
        ("dataset_image", {"dataset": vis, "res": "nope"}, "error"),
        ("dataset_embedding", {"dataset": sn, "basis": "umap", "color": "cell_type"}, "equal"),
        ("dataset_embedding", {"dataset": sn, "color": "gene:LRP2", "max_points": 100, "bins": 12}, "equal"),
        ("dataset_embedding", {"dataset": sn, "basis": "tsne"}, "error"),
        ("dataset_bin", {"dataset": sn, "view": "umap", "ix": 3, "iy": 3, "bins": 12, "limit": 20}, "equal"),
        ("dataset_bin", {"dataset": sn, "view": "nope"}, "error"),
        ("genes", {"q": "LRP", "limit": 5}, "equal"),
        ("dotplot", {"body": {**sel, "genes": ["LRP2", "CD68"]}}, "equal"),
        ("dotplot", {"body": {**sel}}, "error"),
        ("heatmap", {"body": {**sel, "genes": ["LRP2", "CD68"], "type": "PT-S1"}}, "equal"),
        ("violin", {"body": {**sel, "gene": "LRP2", "types": ["PT-S1"], "contrast": ["AKI", "REF"]}}, "equal"),
        ("violin", {"body": {**sel, "gene": "NOT-A-GENE"}}, "error"),
        ("region_summary", {"body": {**sel, "gene": "LRP2"}}, "equal"),
        ("region_summary", {"body": {"release": "r1", "modality": ["visium"], "result": "synthetic@noisy", "type": "Podocyte"}}, "equal"),
        ("region_summary", {"body": {**sel, "gene": "NOT-A-GENE"}}, "error"),
        ("region_summary", {"body": {**sel, "type": "PT"}}, "error"),
        ("pipelines", {}, "equal"),
        ("pipeline", {"ref": ref_b}, "equal"),
        ("pipeline", {"ref": "nope@1"}, "error"),
        ("pipeline_diff", {"a": ref_a, "b": ref_b}, "equal"),
        ("register_pipeline", {"body": {"spec": {"name": "bad"}}}, "error"),
        ("experiment_plan", {"body": small}, "equal"),
        ("experiment_plan", {"body": {"name": "x"}}, "error"),
        ("experiments", {}, "equal"),
        ("experiment_results", {"name": exp["experiment"], "run": exp["run_id"]}, "equal"),
        ("experiment_results", {"name": "nope", "run": "x"}, "error"),
        ("experiment_diff", {"name": exp["experiment"], "a": exp["run_id"], "b": exp["run_id"]}, "equal"),
        ("runs", {}, "equal"),
        ("run", {"run_id": "no-such-run"}, "error"),
        ("cancel_run", {"run_id": "no-such-run"}, "error"),
        ("jobs", {}, "equal"),
        ("job", {"job_id": "nope"}, "error"),
        ("start_experiment", {"body": small}, "job"),
        ("start_integration", {"body": integ_spec}, "job"),
        ("hierarchy_check", {"body": INTEGRATION["hierarchy"]}, "equal"),
        ("hierarchy_check", {"body": {"nodes": [{"name": "A", "cl": "CL:0000000"}, {"name": "B", "cl": "CL:0000000"}]}},
         "equal"),
        ("integration_labels", {"release": "r1"}, "equal"),
        ("cl_lookup", {"q": "macrophage", "limit": 5}, "equal"),
        ("integrations", {"name": integ["integration"]}, "equal"),
        ("integration_results", {"name": integ["integration"], "run": integ["run_id"]}, "equal"),
        ("integration_results", {"name": "nope", "run": "x"}, "error"),
        ("dataset_spatial_stats", {"dataset": nvis, "genes": "LRP2,HAVCR1,NOPE"}, "equal"),
        ("dataset_spatial_stats", {"dataset": nvis, "top": 5, "result": "synthetic@noisy", "permutations": 50},
         "equal"),
        ("dataset_spatial_stats", {"dataset": nvis, "radius_um": 0}, "error"),
        ("dataset_spatial_stats", {"dataset": ds}, "error"),
        ("dataset_spatial_stats", {"dataset": nvis, "result": "no@such"}, "error"),
        ("integration_niches", {"name": nn[0], "run": nn[1]}, "equal"),
        ("integration_niches", {"name": nn[0], "run": nn[1], "dataset": nvis}, "equal"),
        ("integration_niches", {"name": nn[0], "run": nn[1], "dataset": if2d}, "equal"),
        ("integration_niches", {"name": nn[0], "run": nn[1], "modality": "visium:corrected"}, "equal"),
        ("integration_niches", {"name": nn[0], "run": nn[1], "modality": "nope"}, "error"),
        ("integration_niches", {"name": integ["integration"], "run": integ["run_id"]}, "error"),
    ] + (_analysis_cases(ans[0]) if ans else [
        ("analyses", {}, "equal"),
        ("analysis_run", {"name": "no-such-analysis", "run": "r"}, "error"),
        ("analysis_embedding", {"name": "no-such-analysis", "run": "r"}, "error"),
        ("analysis_trajectory", {"name": "no-such-analysis", "run": "r", "trajectory": "pt"}, "error"),
        ("analysis_map", {"name": "no-such-analysis", "run": "r", "dataset": "d"}, "error"),
        ("analysis_correspondences", {}, "equal"),
        ("analysis_correspondence", {"cid": "nope"}, "error"),
    ])


def _analysis_cases(an) -> list:
    ar = {"name": an["analysis"], "run": an["run_id"]}
    return [
        ("analyses", {}, "equal"),
        ("analyses", {"name": an["analysis"]}, "equal"),
        ("analysis_run", ar, "equal"),
        ("analysis_run", {"name": an["analysis"], "run": "no-such-run"}, "error"),
        ("analysis_embedding", {**ar, "max_points": 100, "bins": 20}, "equal"),
        ("analysis_embedding", {**ar, "color": "gene:LRP2", "max_points": 100, "bins": 20}, "equal"),
        ("analysis_embedding", {**ar, "color": "pseudotime:pt", "space": "pca", "max_points": 100, "bins": 20}, "equal"),
        ("analysis_embedding", {**ar, "color": "state:PT healthy", "max_points": 100, "bins": 20}, "equal"),
        ("analysis_embedding", {**ar, "color": "nope"}, "error"),
        ("analysis_trajectory", {**ar, "trajectory": "pt", "gene": "SPP1"}, "equal"),
        ("analysis_trajectory", {**ar, "trajectory": "ec"}, "equal"),
        ("analysis_trajectory", {**ar, "trajectory": "nope"}, "error"),
        ("analysis_trajectory", {**ar, "trajectory": "pt", "gene": "NOT-A-GENE"}, "error"),
        ("analysis_map", {**ar, "dataset": "not-in-the-run"}, "error"),
        ("analysis_correspondences", {}, "equal"),
        ("analysis_correspondence", {"cid": "nope"}, "error"),
    ]


def missing(case_list) -> list[str]:
    return sorted(set(ENDPOINTS) - {c[0] for c in case_list})


def _shape(x):
    if isinstance(x, dict):
        return {k: _shape(v) for k, v in x.items() if k not in ("run_id", "folder", "started", "finished",
                                                               "environment", "id", "traceback")}
    if isinstance(x, list):
        return [_shape(x[0])] if x else []
    return type(x).__name__


def _call(svc, name, kw):
    try:
        return "ok", getattr(svc, name)(**kw)
    except ServiceError as e:
        return "error", e.status


def check(local, rest, case_list=None, timeout=300) -> list[dict]:
    rows = []
    for name, kw, mode in case_list or cases(local):
        a_kind, a = _call(local, name, dict(kw))
        b_kind, b = _call(rest, name, dict(kw))
        if mode == "equal":
            ok = a_kind == b_kind == "ok" and a == b
        elif mode == "error":
            ok = a_kind == b_kind == "error" and a == b
        else:
            ok = a_kind == b_kind == "ok"
            if ok:
                ja, jb = local.wait(a["id"], timeout), rest.wait(b["id"], timeout)
                ok = ja["state"] == jb["state"] == "done" and _shape(ja["result"]) == _shape(jb["result"])
                a, b = ja["state"], jb["state"]
        rows.append({"endpoint": name, "path": ENDPOINTS[name].path, "mode": mode, "ok": bool(ok),
                     "local": str(a)[:80] if not ok else "", "rest": str(b)[:80] if not ok else ""})
    return rows
