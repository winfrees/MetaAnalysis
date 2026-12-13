"""Planning and running comparison experiments (tasks M4.2–M4.6).

    from metaatlas.experiments import Experiments, load
    ex = Experiments(catalog)
    plan = ex.plan(load("aki-vs-ref.yaml"))      # selection, groups, confounding, pipeline plans, cost
    print(plan.summary())
    run = ex.run(plan, executor="local", workers=8, retries=2)
    run["folder"]                                # the results, per variant

A run folder (`<store>/experiments/<name>/<run id>/`) holds:
- `experiment.yaml`: the spec;
- `run.json`: provenance, including the release and its catalogue hash, the pipeline hashes, the
  engine runs and the versions;
- `datasets.csv`: every dataset, with why it is or is not used;
- `design.csv`: one row per unit, with its group, covariates and batch;
- `confounding.csv`;
- per variant, `<variant>/composition.csv`, `features.csv`, and their per-dataset versions
  `dataset_composition.csv` and `dataset_features.csv`, ready for the models of M5.
"""
from __future__ import annotations

import datetime
import json
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import yaml

from .. import __version__
from ..engine import Engine
from ..engine.plan import Plan, environment, new_run_id
from ..objects import ObjectStore
from . import aggregate
from .select import Selection, select
from .spec import ExperimentSpec, variants


@dataclass
class Variant:
    id: str
    values: dict
    plan: Plan | None          # None for ingested objects
    store_root: Path


@dataclass
class ExperimentPlan:
    run_id: str
    spec: ExperimentSpec
    release_hash: str
    selection: Selection
    variants: list[Variant] = field(default_factory=list)
    estimate: dict = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    def summary(self) -> str:
        sel = self.selection
        units = len(sel.design)
        groups = sel.design["group"].value_counts().to_dict() if units else {}
        lines = [f"{self.spec.name} on release {self.spec.release}: {len(sel.selected)} dataset(s) selected, "
                 f"{units} {self.spec.design.unit}(s) {groups}; {len(self.variants)} variant(s)"]
        for v in self.variants:
            if v.plan is not None:
                lines.append(f"  {v.id} {v.values or ''}: {v.plan.summary()}")
        if self.estimate:
            e = self.estimate
            known = f"about {e['seconds'] / 60:.1f} min" if e["seconds"] else "no timing history"
            lines.append(f"  estimated run time: {known} for {e['steps_to_run']} step(s)"
                         + (f" ({e['steps_without_history']} without history)" if e["steps_without_history"] else ""))
        lines += [f"  WARNING: {w}" for w in self.warnings]
        return "\n".join(lines)


class Experiments:
    def __init__(self, catalog):
        self.catalog = catalog
        self.engine = Engine(catalog)
        self.root = Path(catalog.store_dir) / "experiments"

    # ---- plan ---------------------------------------------------------------------------

    def plan(self, spec: ExperimentSpec) -> ExperimentPlan:
        release = self.catalog.release(spec.release)  # raises if the release does not exist
        sel = select(self.catalog, spec)
        plan = ExperimentPlan(new_run_id(), spec, release.catalogue_hash, sel)
        for _, row in sel.confounding.iterrows():
            if row["flagged"]:
                plan.warnings.append(f"batch {row['batch']!r} is confounded with the groups "
                                     f"(Cramér's V {row['cramers_v']:.2f} ≥ {row['limit']}): adjust for it or "
                                     "interpret group differences with care")
        for g in spec.select.cohorts:
            n = int((sel.design["group"] == g).sum()) if len(sel.design) else 0
            if n < 3:
                plan.warnings.append(f"group {g} has {n} {spec.design.unit}(s); comparisons need at least 3")
        chosen = list(sel.selected["id"])
        if spec.source.pipeline:
            base = self.catalog.pipeline(spec.source.pipeline)
            for vid, values, pspec in variants(spec, base):
                p = self.engine.plan(pspec, datasets=chosen, seed=spec.seed, release=spec.release)
                plan.variants.append(Variant(vid, values, p, Path(p.tasks[0].objects_root) if p.tasks else
                                             self.engine.objects(pspec).root))
                for f in p.excluded:
                    plan.warnings.append(f"{vid}: {f.dataset} does not fit the pipeline ({'; '.join(f.reasons)})")
            plan.estimate = self._estimate(plan)
        else:
            store = ObjectStore.of(self.catalog)
            files = {}
            for f in self.catalog.records("file", release=spec.release):
                files.setdefault(f["dataset"], set()).add((f["path"], f["sha256"]))
            missing = []
            for d in chosen:
                meta = store.meta(d)
                if meta is None:
                    missing.append((d, "no object table (run metaatlas objects ingest)"))
                elif not {(s["path"], s["sha256"]) for s in meta["sources"]} <= files.get(d, set()):
                    missing.append((d, "its object table was read from files that differ from the release"))
            for d, why in missing:
                plan.warnings.append(f"{d}: {why}; left out")
                i = sel.datasets.index[sel.datasets["id"] == d]
                sel.datasets.loc[i, "selected"] = False
                sel.datasets.loc[i, "reasons"] = why
            plan.variants.append(Variant("base", {}, None, store.root))
        return plan

    def _estimate(self, plan: ExperimentPlan) -> dict:
        """Run time of the steps to run, counting a step the variants share once."""
        import statistics

        from ..pipelines.spec import digest
        timings = self.engine.cache.timings()
        seen, total, unknown = set(), 0.0, 0
        for v in plan.variants:
            for t in v.plan.tasks:
                for s in t.steps:
                    if s.cached or s.key in seen:
                        continue
                    seen.add(s.key)
                    past = timings.get(digest({"adapter": v.plan.spec.adapter, "step": v.plan.spec.steps[s.index]}))
                    if past:
                        total += statistics.median(past)
                    else:
                        unknown += 1
        return {"seconds": round(total, 1), "steps_without_history": unknown, "steps_to_run": len(seen)}

    # ---- run ----------------------------------------------------------------------------

    def run(self, plan: ExperimentPlan, executor=None, workers=None, slurm_config=None, retries=0,
            backoff_seconds=5.0, progress=None, analyse=True) -> dict:
        """Run the pipeline variants, aggregate, and (with contrasts and analyse=True) fit the
        statistical models of M5 into `<run folder>/stats/`."""
        spec = plan.spec
        ex_cfg = dict(spec.executor)
        executor = executor or ex_cfg.get("kind", "serial")
        workers = workers or ex_cfg.get("workers")
        slurm_config = slurm_config or ex_cfg.get("slurm_config")
        folder = self.root / spec.name / plan.run_id
        folder.mkdir(parents=True)
        (folder / "experiment.yaml").write_text(yaml.safe_dump(spec.model_dump(mode="json"), sort_keys=False,
                                                               allow_unicode=True), encoding="utf-8", newline="\n")
        started = _now()
        engine_runs, failed_by_variant = {}, {}
        for v in plan.variants:
            if v.plan is None:
                continue
            r = self.engine.run(v.plan, executor, workers, slurm_config, progress, retries, backoff_seconds)
            engine_runs[v.id] = {"run_id": r["run_id"], "pipeline": r["pipeline"], "pipeline_hash": r["pipeline_hash"],
                                 "summary": r["summary"]}
            failed_by_variant[v.id] = {x["dataset"]: x.get("error") or x["status"] for x in r["results"]
                                       if x["status"] != "ok"}
        sel = plan.selection
        sel.datasets.to_csv(folder / "datasets.csv", index=False)
        sel.design.to_csv(folder / "design.csv", index=False)
        sel.confounding.drop(columns=["table"]).to_csv(folder / "confounding.csv", index=False)
        outcomes = spec.design.parsed_outcomes()
        summary = {}
        for v in plan.variants:
            out = folder / v.id
            out.mkdir()
            failed = failed_by_variant.get(v.id, {})
            if v.plan is not None:
                fit = {t.dataset["id"] for t in v.plan.tasks}
                used = sel.selected[sel.selected["id"].isin(fit) & ~sel.selected["id"].isin(failed)]
            else:
                used = sel.selected
            units = used[["id", "unit"]].rename(columns={"id": "dataset_id"})
            pd.DataFrame([{"dataset": d, "problem": e} for d, e in failed.items()],
                         columns=["dataset", "problem"]).to_csv(out / "failed.csv", index=False)
            store = ObjectStore(v.store_root)
            comps, feats, dcomps, dfeats, spat, dspat, pbs, covs = [], [], [], [], [], [], [], []
            nich, nwin, refs = [], [], {}
            acs, dacs = [], []
            clus, prog, pcells, along, analysis_runs = [], [], [], [], {}
            expr_notes = []
            niche_runs = {}
            for i, (kind, o) in enumerate(outcomes):
                if units.empty:
                    continue
                if getattr(o, "niches", None) is not None and kind in ("feature", "expression"):
                    niche_runs[str(i)] = f"{o.niches.integration}/{aggregate.niche_run(store, o.niches)[0].name}"
                if kind == "composition":
                    comps.append(aggregate.composition(store, units, o).assign(outcome=i))
                    dcomps.append(aggregate.composition(store, units, o, level="dataset").assign(outcome=i))
                elif kind == "feature":
                    feats.append(aggregate.feature(store, units, o).assign(outcome=i))
                    dfeats.append(aggregate.feature(store, units, o, level="dataset").assign(outcome=i))
                elif kind == "expression":
                    pb, cov, notes = aggregate.expression(store, units, o)
                    pbs.append(pb.assign(outcome=i))
                    covs.append(cov.assign(outcome=i))
                    expr_notes += notes
                elif kind == "niche":
                    from ..integrate.niches import NicheRegistry
                    reg = NicheRegistry.of(self.catalog)
                    tab, win = aggregate.niche(store, units, o, reg)
                    nich.append(tab.assign(outcome=i))
                    nwin.append(win.assign(outcome=i))
                    refs[str(i)] = reg.get(o.definition).ref
                elif kind == "clusters":
                    tab, notes = aggregate.clusters(store, units, o)
                    clus.append(tab.assign(outcome=i))
                    expr_notes += notes
                    analysis_runs[str(i)] = str(tab["analysis_run"].iloc[0]) if len(tab) else None
                elif kind == "progression":
                    tab, cl, notes = aggregate.progression(store, units, o)
                    prog.append(tab.assign(outcome=i))
                    pcells.append(cl.assign(outcome=i))
                    expr_notes += notes
                    analysis_runs[str(i)] = str(tab["analysis_run"].iloc[0]) if len(tab) else None
                elif kind == "along_pseudotime":
                    tab, notes = aggregate.along_pseudotime(store, units, o)
                    along.append(tab.assign(outcome=i))
                    expr_notes += notes
                    analysis_runs[str(i)] = str(tab["analysis_run"].iloc[0]) if len(tab) else None
                elif kind == "autocorrelation":
                    u, dtab = aggregate.autocorrelation(store, units, o)
                    acs.append(u.assign(outcome=i))
                    dacs.append(dtab.assign(outcome=i))
                else:
                    u, dtab = aggregate.spatial(store, units, o, seed=spec.seed)
                    spat.append(u.assign(outcome=i))
                    dspat.append(dtab.assign(outcome=i))
            for name, parts in (("composition", comps), ("features", feats), ("spatial", spat),
                                ("dataset_composition", dcomps), ("dataset_features", dfeats),
                                ("dataset_spatial", dspat), ("pseudobulk", pbs), ("expression_coverage", covs),
                                ("niches", nich), ("niche_windows", nwin), ("autocorrelation", acs),
                                ("dataset_autocorrelation", dacs), ("clusters", clus), ("progression", prog),
                                ("progression_cells", pcells), ("along_pseudotime", along)):
                if parts:
                    pd.concat(parts, ignore_index=True).to_csv(out / f"{name}.csv", index=False)
            summary[v.id] = {"values": v.values, "datasets": len(units), "units": int(units["unit"].nunique()) if len(units) else 0,
                             "failed": len(failed)}
            if expr_notes:
                summary[v.id]["expression_notes"] = expr_notes
            if refs:
                summary[v.id]["niche_definitions"] = refs      # outcome -> name@version used
            if niche_runs:
                summary[v.id]["niche_runs"] = niche_runs       # outcome -> integration/run whose niches were used
            if analysis_runs:
                summary[v.id]["analysis_runs"] = analysis_runs  # outcome -> analysis/run whose cells were used (E4)
        used_rel = sel.selected.get("source_release")
        data_releases = ({str(k): int(v) for k, v in used_rel.dropna().value_counts().sort_index().items()}
                         if used_rel is not None else {})
        record = {"experiment": spec.name, "run_id": plan.run_id, "spec_hash": spec.hash(),
                  "release": spec.release, "catalogue_hash": plan.release_hash,
                  "data_releases": data_releases,   # the atlas data releases of the datasets used (E1.11)
                  "source": spec.source.model_dump(), "variants": summary, "engine_runs": engine_runs,
                  "executor": executor, "warnings": plan.warnings, "estimate": plan.estimate,
                  "seed": spec.seed, "environment": environment(), "metaatlas": __version__,
                  "started": started, "finished": _now(), "folder": str(folder)}
        if analyse and spec.design.contrasts:
            from ..stats import analyse as fit_models
            try:
                record["statistics"] = fit_models(folder, spec)
            except ImportError as e:   # an optional model (e.g. Bayesian) whose package is missing
                record["statistics"] = {"error": str(e)}
        (folder / "run.json").write_text(json.dumps(record, indent=1, default=str) + "\n", encoding="utf-8", newline="\n")
        return record

    # ---- records ------------------------------------------------------------------------

    def runs(self, name=None) -> list[dict]:
        if not self.root.exists():
            return []
        out = []
        for exp in sorted(self.root.iterdir()):
            if name and exp.name != name:
                continue
            for r in sorted(exp.iterdir()):
                if (r / "run.json").exists():
                    out.append(json.loads((r / "run.json").read_text(encoding="utf-8")))
        return out

    def folder(self, name, run_id=None) -> Path:
        runs = self.runs(name)
        if not runs:
            raise ValueError(f"no runs of experiment {name!r}")
        if run_id is None:
            return Path(runs[-1]["folder"])
        match = [r for r in runs if r["run_id"].startswith(run_id)]
        if len(match) != 1:
            raise ValueError(f"run {run_id!r} matches {len(match)} runs of {name!r}")
        return Path(match[0]["folder"])

    def diff(self, folder_a: Path, folder_b: Path, variant="base", tolerance=1e-9) -> dict[str, pd.DataFrame]:
        """What changed between two runs: units added or removed, proportions and feature means."""
        out = {}
        da, db = pd.read_csv(folder_a / "design.csv"), pd.read_csv(folder_b / "design.csv")
        ua, ub = set(da["unit"]), set(db["unit"])
        out["units"] = pd.DataFrame([{"unit": u, "change": "added"} for u in sorted(ub - ua)]
                                    + [{"unit": u, "change": "removed"} for u in sorted(ua - ub)],
                                    columns=["unit", "change"])
        for name, keys, value in (("composition", ["outcome", "unit", "cell_type"], "proportion"),
                                  ("features", ["outcome", "feature", "unit", "cell_type"], "mean")):
            pa, pb = folder_a / variant / f"{name}.csv", folder_b / variant / f"{name}.csv"
            if not (pa.exists() and pb.exists()):
                continue
            a, b = pd.read_csv(pa), pd.read_csv(pb)
            keys = [k for k in keys if k in a.columns and k in b.columns]
            m = a.merge(b, on=keys, how="outer", suffixes=("_a", "_b"))
            m["delta"] = m[f"{value}_b"] - m[f"{value}_a"]
            out[name] = m[(m["delta"].abs() > tolerance) | m["delta"].isna()][keys + [f"{value}_a", f"{value}_b", "delta"]] \
                .sort_values(keys).reset_index(drop=True)
        return out


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
