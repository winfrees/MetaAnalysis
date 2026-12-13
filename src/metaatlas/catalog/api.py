"""The catalogue: one place for every cohort, donor, specimen, region, dataset and file (G1).

    cat = Catalog.open("atlas-store")              # a folder: catalog.sqlite inside
    cat = Catalog.open("postgresql+psycopg://…")   # or a server database
    report = cat.import_manifest("manifest/")      # validates everything; writes nothing on error
    cat.datasets("donor.diagnosis == 'AKI' and modality == '3d-cytometry'")
    cat.cohort_donors("AKI")
    cat.freeze("kidney-atlas", "atlas-2026.11")
"""
from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
from sqlalchemy import create_engine, event, select
from sqlalchemy.orm import Session

from ..ontology import Ontologies, RRIDCache
from . import manifest as mf
from . import migrate
from .models import DICT_PREFIX
from .query import evaluate
from .store import Import, PipelineRecord, Record, Release, ReleaseMember, canonical, content_hash

_MISSING = object()

DB_NAME = "catalog.sqlite"
RRID_CACHE = "rrid_cache.tsv"


class CatalogError(RuntimeError):
    pass


@dataclass
class ImportReport:
    atlas: str | None
    issues: list[mf.Issue]
    created: dict[str, int] = field(default_factory=dict)
    updated: dict[str, int] = field(default_factory=dict)
    unchanged: dict[str, int] = field(default_factory=dict)
    written: bool = False
    dry_run: bool = False
    import_id: int | None = None
    missing: dict[str, list[str]] = field(default_factory=dict)   # in the catalogue, not in this manifest
    retired: dict[str, int] = field(default_factory=dict)

    @property
    def errors(self):
        return [i for i in self.issues if i.severity == "error"]

    @property
    def ok(self):
        return not self.errors

    def summary(self):
        def tot(d):
            return sum(d.values())
        if self.errors:
            state = "not imported"
        elif self.dry_run:
            state = "checked (dry run, nothing written)"
        else:
            state = "imported" if self.written else "no changes"

        out = (f"{self.atlas or '?'}: {state}; {len(self.errors)} error(s), "
               f"{len(self.issues) - len(self.errors)} warning(s); created {tot(self.created)}, "
               f"updated {tot(self.updated)}, unchanged {tot(self.unchanged)}")
        if self.retired:
            out += f", retired {tot(self.retired)}"
        elif self.missing:
            n = sum(len(v) for v in self.missing.values())
            out += (f"; {n} record(s) of these sheets are in the catalogue but not in this manifest "
                    "(kept; --retire-missing retires them)")
        return out


@dataclass
class FileCheck:
    key: str
    uri: str
    status: str  # ok | missing | size_changed | checksum_changed
    expected_sha256: str | None
    actual_sha256: str | None = None


class Catalog:
    def __init__(self, url: str, store_dir: Path | None = None):
        self.url = url
        self.store_dir = store_dir
        self.engine = create_engine(url, future=True)
        if self.engine.dialect.name == "sqlite":
            event.listen(self.engine, "connect", lambda c, _: c.execute("PRAGMA foreign_keys=ON"))
        migrate.upgrade(self.engine)
        self.ontologies = Ontologies()

    @classmethod
    def open(cls, target, store_dir=None) -> Catalog:
        """A folder (created if needed; the database is `catalog.sqlite` in it) or a database URL.

        `store_dir` is the folder for the catalogue's side files (the resolved-RRID cache); for
        a folder target it is the folder itself."""
        target = str(target)
        if "://" in target:
            return cls(target, store_dir=Path(store_dir) if store_dir else None)
        folder = Path(target)
        folder.mkdir(parents=True, exist_ok=True)
        return cls(f"sqlite:///{(folder / DB_NAME).resolve()}", store_dir=folder)

    def close(self):
        """Release the database connections."""
        self.engine.dispose()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def _session(self):
        return Session(self.engine, expire_on_commit=False)

    def rrid_cache(self):
        return RRIDCache(self.store_dir / RRID_CACHE if self.store_dir else None)

    # ---- import -----------------------------------------------------------------------

    def _current(self, session, atlas):
        rows = session.scalars(select(Record).where(Record.atlas == atlas, Record.is_current.is_(True)))
        return {(r.kind, r.key): r for r in rows}

    def check_manifest(self, path, hash_files=True) -> mf.Manifest:
        """Validate a manifest against the catalogue without writing anything."""
        sheets, _ = mf.read(path)
        atlas = None
        if "atlas" in sheets and len(sheets["atlas"]) and "id" in sheets["atlas"].columns:
            atlas = sheets["atlas"]["id"].iloc[0]
        with self._session() as s:
            existing = {k: r.data for k, r in self._current(s, atlas).items()} if atlas else {}
        return mf.load(path, existing, self.ontologies, self.rrid_cache(), hash_files=hash_files)

    def import_manifest(self, path, dry_run=False, retire_missing=False) -> ImportReport:
        """Validate and import a manifest. Nothing is written if there is any error.

        Importing the same manifest again changes nothing. A changed entity gets a new
        version. Entities missing from a manifest are kept, since a manifest may be partial,
        and listed in `report.missing` (for the kinds the manifest has).

        With `retire_missing` they are retired instead: a new version marks them retired, and
        they leave the current catalogue (and the next release). This is how a data release
        drops a run (E1.11). It is refused if a record that stays refers to one being retired.
        """
        m = self.check_manifest(path)
        report = ImportReport(m.atlas, m.issues, dry_run=dry_run)
        if m.errors:
            return report
        with self._session() as s, s.begin():
            current = self._current(s, m.atlas)
            listed = {(it.entity.kind, it.entity.key()) for it in m.items}
            kinds = {k for k, _ in listed} - {"atlas"}
            gone = sorted(k for k in current if k[0] in kinds and k not in listed)
            for kind, key in gone:
                report.missing.setdefault(kind, []).append(key)
            if retire_missing and gone:
                still = _references_to(set(gone), {k: r.data for k, r in current.items() if k not in set(gone)},
                                       {(it.entity.kind, it.entity.key()): it.data for it in m.items})
                if still:
                    report.issues = report.issues + [mf.Issue(k[0], None, None, "retired_still_referenced",
                                                              f"{k[1]} is not in the manifest but {by} refers to it; "
                                                              "nothing retired or imported") for k, by in still[:50]]
                    return report
            plan = []
            for it in m.items:
                k = (it.entity.kind, it.entity.key())
                h = content_hash(it.data)
                old = current.get(k)
                if old is not None and old.content_hash == h:
                    report.unchanged[k[0]] = report.unchanged.get(k[0], 0) + 1
                    continue
                bucket = report.updated if old is not None else report.created
                bucket[k[0]] = bucket.get(k[0], 0) + 1
                plan.append((k, it.data, h, old))
            retire = gone if retire_missing else []
            for kind, _ in retire:
                report.retired[kind] = report.retired.get(kind, 0) + 1
            if dry_run or not (plan or retire):
                return report
            imp = Import(atlas=m.atlas, source=str(Path(path).resolve()), source_sha256=m.sha256,
                         summary={"created": report.created, "updated": report.updated,
                                  "unchanged": report.unchanged, "retired": report.retired,
                                  "warnings": len(m.issues) - len(m.errors)})
            s.add(imp)
            s.flush()
            for k in retire:
                old = current[k]
                old.is_current = False
                tomb = {"retired": True, "last_version": old.version}
                s.add(Record(atlas=m.atlas, kind=k[0], key=k[1], version=old.version + 1, data=tomb,
                             content_hash=content_hash(tomb), is_current=False, import_id=imp.id))
            from sqlalchemy import func
            for (kind, key), data, h, old in plan:
                version = 1
                if old is not None:
                    old.is_current = False
                    version = old.version + 1
                else:   # a record retired earlier comes back: continue its versions
                    last = s.scalar(select(func.max(Record.version)).where(
                        Record.atlas == m.atlas, Record.kind == kind, Record.key == key))
                    version = (last or 0) + 1
                s.add(Record(atlas=m.atlas, kind=kind, key=key, version=version, data=data,
                             content_hash=h, is_current=True, import_id=imp.id))
            report.written, report.import_id = True, imp.id
        return report

    # ---- reading ----------------------------------------------------------------------

    def atlases(self):
        with self._session() as s:
            return sorted(set(s.scalars(select(Record.atlas).where(Record.kind == "atlas"))))

    def _resolve_atlas(self, atlas):
        if atlas:
            return atlas
        names = self.atlases()
        if len(names) != 1:
            raise CatalogError(f"name the atlas: the catalogue has {len(names)} ({', '.join(names)})")
        return names[0]

    def records(self, kind, atlas=None, release=None) -> list[dict]:
        """The data of every record of `kind`: current, or as frozen in `release`."""
        atlas = self._resolve_atlas(atlas) if release is None else None
        with self._session() as s:
            if release is None:
                q = select(Record).where(Record.atlas == atlas, Record.kind == kind,
                                         Record.is_current.is_(True))
            else:
                rel = s.get(Release, release)
                if rel is None:
                    raise CatalogError(f"no release {release!r}")
                q = (select(Record).join(ReleaseMember, (ReleaseMember.kind == Record.kind)
                                         & (ReleaseMember.key == Record.key)
                                         & (ReleaseMember.version == Record.version))
                     .where(ReleaseMember.release == release, Record.atlas == rel.atlas,
                            Record.kind == kind))
            rows = s.scalars(q.order_by(Record.key)).all()
            return [{**r.data, "_key": r.key, "_version": r.version} for r in rows]

    def table(self, kind, atlas=None, release=None) -> pd.DataFrame:
        """Records of `kind` as a table; covariates and batch keys become `cov.*` / `batch.*`."""
        rows = self.records(kind, atlas, release)
        prefix, target = DICT_PREFIX.get(kind, (None, None))
        flat = []
        for r in rows:
            r = dict(r)
            if target:
                for k, v in (r.pop(target, None) or {}).items():
                    r[prefix + k] = v
            flat.append(r)
        return pd.DataFrame(flat)

    def query(self, kind, where=None, atlas=None, release=None) -> pd.DataFrame:
        df = self.table(kind, atlas, release)
        if where and len(df):
            df = df[evaluate(df, where)]
        return df.reset_index(drop=True)

    def cohort_donors(self, cohort, atlas=None, release=None) -> list[str]:
        """Donors in a cohort: its static list, donors naming it, and its query (union)."""
        cohorts = {c["id"]: c for c in self.records("cohort", atlas, release)}
        if cohort not in cohorts:
            raise CatalogError(f"no cohort {cohort!r}")
        donors = self.table("donor", atlas, release)
        return sorted(_members(cohorts[cohort], donors))

    def datasets(self, where=None, cohorts=None, atlas=None, release=None) -> pd.DataFrame:
        """Datasets joined with their specimen, region and donor (columns `specimen.*`,
        `region.*`, `donor.*`, and `cohorts`), and with their gene panel (`panel.*`, e.g.
        `panel.family`, a batch key for Xenium; E1.13), filtered by `where` and cohort membership."""
        ds = self.table("dataset", atlas, release)
        if ds.empty:
            return ds
        sp = self.table("specimen", atlas, release)
        rg = self.table("region", atlas, release)
        dn = self.table("donor", atlas, release)
        cohort_recs = self.records("cohort", atlas, release)
        membership = defaultdict(list)
        for c in cohort_recs:
            for d in _members(c, dn):
                membership[d].append(c["id"])
        view = ds.merge(_prefixed(sp, "specimen"), how="left", left_on="specimen", right_on="specimen.id")
        if not rg.empty:
            view = view.merge(_prefixed(rg, "region"), how="left", left_on="region", right_on="region.id")
        view = view.merge(_prefixed(dn, "donor"), how="left", left_on="specimen.donor", right_on="donor.id")
        if "panel" in view.columns and view["panel"].notna().any():
            pn = self.table("panel", atlas, release)
            if not pn.empty:
                pn = pn[[c for c in ("id", "name", "family", "version", "vendor", "n_genes") if c in pn.columns]]
                view = view.merge(_prefixed(pn, "panel"), how="left", left_on="panel", right_on="panel.id")
        view["donor"] = view["donor.id"]
        view["cohorts"] = [sorted(membership.get(d, [])) for d in view["donor"]]
        if cohorts:
            want = set(cohorts)
            view = view[[bool(want & set(c)) for c in view["cohorts"]]]
        if where and len(view):
            view = view[evaluate(view, where)]
        return view.reset_index(drop=True)

    def counts(self, atlas=None, release=None) -> dict[str, int]:
        kinds = ("cohort", "donor", "specimen", "region", "dataset", "file", "reagent", "channel", "panel")
        return {k: len(self.records(k, atlas, release)) for k in kinds}

    def coverage(self, atlas=None, release=None) -> pd.DataFrame:
        """Donor × modality grid: the number of datasets (any QC state) for each pair."""
        view = self.datasets(atlas=atlas, release=release)
        donors = [d["id"] for d in self.records("donor", atlas, release)]
        if view.empty:
            return pd.DataFrame(index=pd.Index(donors, name="donor"))
        grid = view.pivot_table(index="donor", columns="modality", values="id", aggfunc="count", fill_value=0)
        return grid.reindex(donors, fill_value=0).rename_axis(index="donor", columns="modality")

    def history(self, kind, key, atlas=None) -> list[dict]:
        atlas = self._resolve_atlas(atlas)
        with self._session() as s:
            rows = s.scalars(select(Record).where(Record.atlas == atlas, Record.kind == kind,
                                                  Record.key == key).order_by(Record.version)).all()
            return [{"version": r.version, "is_current": r.is_current, "created_at": r.created_at,
                     "import_id": r.import_id, "data": r.data} for r in rows]

    # ---- releases ---------------------------------------------------------------------

    def freeze(self, atlas, tag, note="") -> Release:
        """Freeze the current catalogue of `atlas` as release `tag` (immutable)."""
        with self._session() as s, s.begin():
            if s.get(Release, tag) is not None:
                raise CatalogError(f"release {tag!r} already exists")
            current = self._current(s, atlas)
            if not current:
                raise CatalogError(f"atlas {atlas!r} has no records")
            members = sorted((k, r.version, r.content_hash) for k, r in current.items())
            rel = Release(tag=tag, atlas=atlas, catalogue_hash=release_hash(members), note=note,
                          ontologies=self.ontologies.snapshot_info())
            s.add(rel)
            s.flush()
            s.add_all(ReleaseMember(release=tag, kind=k[0], key=k[1], version=v, content_hash=h)
                      for k, v, h in members)
        return rel

    def releases(self, atlas=None) -> list[Release]:
        with self._session() as s:
            q = select(Release).order_by(Release.frozen_at, Release.tag)
            if atlas:
                q = q.where(Release.atlas == atlas)
            return list(s.scalars(q))

    def release(self, tag) -> Release:
        with self._session() as s:
            rel = s.get(Release, tag)
            if rel is None:
                raise CatalogError(f"no release {tag!r}")
            return rel

    def verify_release(self, tag) -> bool:
        """Recompute a release's hash from its members and the stored records."""
        with self._session() as s:
            rel = s.get(Release, tag)
            if rel is None:
                raise CatalogError(f"no release {tag!r}")
            mem = s.scalars(select(ReleaseMember).where(ReleaseMember.release == tag)).all()
            rec = {(r.kind, r.key, r.version): r.content_hash
                   for r in s.scalars(select(Record).where(Record.atlas == rel.atlas))}
            members = []
            for m in mem:
                stored = rec.get((m.kind, m.key, m.version))
                if stored != m.content_hash or content_hash_of_record(s, rel.atlas, m) != stored:
                    return False
                members.append(((m.kind, m.key), m.version, m.content_hash))
            return release_hash(sorted(members)) == rel.catalogue_hash

    def diff(self, tag_a, tag_b) -> pd.DataFrame:
        """Entities added, removed or changed between two releases."""
        with self._session() as s:
            def members(tag):
                if s.get(Release, tag) is None:
                    raise CatalogError(f"no release {tag!r}")
                return {(m.kind, m.key): (m.version, m.content_hash)
                        for m in s.scalars(select(ReleaseMember).where(ReleaseMember.release == tag))}
            a, b = members(tag_a), members(tag_b)
        rows = []
        for k in sorted(set(a) | set(b)):
            if k not in a:
                rows.append((*k, "added", None, b[k][0]))
            elif k not in b:
                rows.append((*k, "removed", a[k][0], None))
            elif a[k][1] != b[k][1]:
                rows.append((*k, "changed", a[k][0], b[k][0]))
        return pd.DataFrame(rows, columns=["kind", "key", "change", "version_a", "version_b"])

    def dataset_diff(self, tag_a, tag_b, unchanged=False) -> pd.DataFrame:
        """What a newer release changed, per dataset (E1.11): added, removed, or changed, and
        how. Compared: the dataset record's fields (e.g. `source_release`), its files (by
        checksum), and for Xenium bundles the summary taken at import (software version, cell
        count, annotation). `unchanged=True` lists the unchanged datasets too."""
        a = {"dataset": self._release_records(tag_a, "dataset"), "file": self._release_records(tag_a, "file")}
        b = {"dataset": self._release_records(tag_b, "dataset"), "file": self._release_records(tag_b, "file")}

        def files_of(recs):
            out = defaultdict(dict)
            for f in recs.values():
                out[f["dataset"]][f["path"]] = f
            return out
        fa, fb = files_of(a["file"]), files_of(b["file"])
        rows = []
        for ds in sorted(set(a["dataset"]) | set(b["dataset"])):
            da, db = a["dataset"].get(ds), b["dataset"].get(ds)
            row = {"dataset": ds, "source_release_a": (da or {}).get("source_release"),
                   "source_release_b": (db or {}).get("source_release")}
            if da is None or db is None:
                row["change"] = "added" if da is None else "removed"
                rows.append(row)
                continue
            what = []
            fields = sorted(k for k in set(da) | set(db) if not k.startswith("_") and da.get(k) != db.get(k))
            if fields:
                what.append("fields: " + ", ".join(fields))
            pa, pb = fa.get(ds, {}), fb.get(ds, {})
            changed_files = sorted(p for p in set(pa) | set(pb) if p not in pa or p not in pb
                                   or pa[p].get("sha256") != pb[p].get("sha256"))
            if changed_files:
                what.append("files: " + ", ".join(changed_files))
            xa = next((f.get("xenium") for f in pa.values() if f.get("xenium")), None)
            xb = next((f.get("xenium") for f in pb.values() if f.get("xenium")), None)
            if xa or xb:
                xa, xb = xa or {}, xb or {}
                row.update(software_a=xa.get("software"), software_b=xb.get("software"),
                           cells_a=xa.get("cells"), cells_b=xb.get("cells"))
                if xa.get("software") != xb.get("software"):
                    what.append(f"software {xa.get('software')} → {xb.get('software')}")
                if xa.get("cells") != xb.get("cells"):
                    what.append(f"cells {xa.get('cells')} → {xb.get('cells')}")
                if xa.get("annotation") != xb.get("annotation"):
                    what.append("annotation (clustering) changed")
            row["change"] = "changed" if what else "unchanged"
            row["what"] = "; ".join(what)
            if what or unchanged:
                rows.append(row)
        cols = ["dataset", "change", "what", "source_release_a", "source_release_b", "software_a", "software_b",
                "cells_a", "cells_b"]
        out = pd.DataFrame(rows)
        return out.reindex(columns=cols) if len(out) else pd.DataFrame(columns=cols)

    def _release_records(self, tag, kind) -> dict:
        recs = self.records(kind, release=tag)
        key = "id" if kind != "file" else None
        if key:
            return {r["id"]: r for r in recs}
        return {(r["dataset"], r["path"]): r for r in recs}

    # ---- pipelines (M3) -----------------------------------------------------------------

    def register_pipeline(self, spec, note="") -> tuple[PipelineRecord, bool]:
        """Register a pipeline version. Registering the same content again is a no-op; a
        different content under an existing name and version is refused (bump the version)."""
        from ..pipelines.spec import PipelineSpec
        spec = spec if isinstance(spec, PipelineSpec) else PipelineSpec(**spec)
        with self._session() as s, s.begin():
            old = s.get(PipelineRecord, (spec.name, spec.version))
            if old is not None:
                if old.spec_hash != spec.hash() or old.spec != spec.model_dump(mode="json"):
                    raise CatalogError(f"{spec.ref} is already registered with other content; "
                                       f"register it as version {self._next_version(s, spec.name)}")
                return old, False
            rec = PipelineRecord(name=spec.name, version=spec.version, spec_hash=spec.hash(),
                                 spec=spec.model_dump(mode="json"), note=note)
            s.add(rec)
        return rec, True

    def _next_version(self, session, name):
        versions = session.scalars(select(PipelineRecord.version).where(PipelineRecord.name == name)).all()
        return max(versions, default=0) + 1

    def pipeline(self, ref):
        """A registered pipeline: `name@version`, or `name` for its latest version."""
        from ..pipelines.spec import PipelineSpec
        name, _, ver = str(ref).partition("@")
        with self._session() as s:
            q = select(PipelineRecord).where(PipelineRecord.name == name)
            rec = (s.get(PipelineRecord, (name, int(ver))) if ver else
                   s.scalars(q.order_by(PipelineRecord.version.desc())).first())
        if rec is None:
            raise CatalogError(f"no registered pipeline {ref!r}")
        return PipelineSpec(**rec.spec)

    def pipelines(self) -> pd.DataFrame:
        with self._session() as s:
            rows = s.scalars(select(PipelineRecord).order_by(PipelineRecord.name, PipelineRecord.version)).all()
            return pd.DataFrame([{"name": r.name, "version": r.version, "adapter": r.spec["adapter"],
                                  "steps": len(r.spec["steps"]), "hash": r.spec_hash[:16],
                                  "registered_at": r.registered_at, "note": r.note} for r in rows],
                                columns=["name", "version", "adapter", "steps", "hash", "registered_at", "note"])

    def pipeline_diff(self, ref_a, ref_b) -> pd.DataFrame:
        """Every value that differs between two pipeline versions (path, value in A, value in B)."""
        a, b = self.pipeline(ref_a).computational(), self.pipeline(ref_b).computational()
        rows = []

        def walk(x, y, path):
            if isinstance(x, dict) and isinstance(y, dict):
                for k in sorted(set(x) | set(y)):
                    walk(x.get(k, _MISSING), y.get(k, _MISSING), f"{path}.{k}" if path else k)
            elif isinstance(x, list) and isinstance(y, list) and len(x) == len(y):
                for i, (u, v) in enumerate(zip(x, y, strict=True)):
                    walk(u, v, f"{path}[{i}]")
            elif x != y:
                rows.append((path, None if x is _MISSING else x, None if y is _MISSING else y))
        walk(a, b, "")
        return pd.DataFrame(rows, columns=["path", ref_a, ref_b])

    # ---- files ------------------------------------------------------------------------

    def verify_files(self, atlas=None, release=None, workers=8) -> list[FileCheck]:
        """Re-measure every registered file: missing, changed size or changed checksum."""
        files = self.records("file", atlas, release)

        def check(f):
            path = mf.uri_to_path(f["uri"])
            if not path.exists():
                return FileCheck(f["_key"], f["uri"], "missing", f["sha256"])
            size, digest = mf.measure_path(path)
            if size != f["size"]:
                return FileCheck(f["_key"], f["uri"], "size_changed", f["sha256"], digest)
            status = "ok" if digest == f["sha256"] else "checksum_changed"
            return FileCheck(f["_key"], f["uri"], status, f["sha256"], digest)

        with ThreadPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(check, files))


def release_hash(members) -> str:
    """SHA-256 over the sorted (kind, key, version, content hash) of a release's members."""
    return content_hash([[k[0], k[1], v, h] for k, v, h in members])


def content_hash_of_record(session, atlas, member) -> str:
    rec = session.scalars(select(Record).where(Record.atlas == atlas, Record.kind == member.kind,
                                               Record.key == member.key,
                                               Record.version == member.version)).one()
    return content_hash(rec.data)


def _members(cohort, donors: pd.DataFrame) -> set[str]:
    out = set(cohort.get("donors") or [])
    if donors.empty:
        return out
    out |= {d for d, cs in zip(donors["id"], donors.get("cohorts", [[]] * len(donors)), strict=True)
            if cohort["id"] in (cs or [])}
    if cohort.get("query"):
        out |= set(donors.loc[evaluate(donors, cohort["query"]), "id"])
    return out


def _prefixed(df, prefix):
    return df.drop(columns=[c for c in ("_key", "_version") if c in df.columns]).add_prefix(prefix + ".")


__all__ = ["Catalog", "CatalogError", "ImportReport", "FileCheck", "canonical"]


_REF_FIELDS = {"donor": "donor", "specimen": "specimen", "region": "region", "dataset": "dataset",
               "panel": "panel", "reagent": "reagent", "cohorts": "cohort", "adjacent": "dataset"}


def _references_to(retiring: set, kept: dict, incoming: dict) -> list:
    """(retiring record, a record that stays and refers to it) pairs."""
    out = []
    for (kind, key), data in list(kept.items()) + list(incoming.items()):
        if (kind, key) in retiring:
            continue
        for field_, target in _REF_FIELDS.items():
            v = data.get(field_)
            for x in (v if isinstance(v, list) else [v]):
                if isinstance(x, str) and (target, x) in retiring:
                    out.append(((target, x), f"{kind} {key}"))
    return out
