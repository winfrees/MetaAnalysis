"""V&V checks: one function per requirement, returning criteria with measured values."""
from __future__ import annotations

import shutil
import uuid
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from ...catalog import Catalog


@dataclass
class Criterion:
    name: str
    passed: bool
    measured: str = ""
    limit: str = ""


@dataclass
class Result:
    criteria: list[Criterion] = field(default_factory=list)
    metrics: dict = field(default_factory=dict)
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    def add(self, name, passed, measured="", limit=""):
        self.criteria.append(Criterion(name, bool(passed), str(measured), str(limit)))
        return bool(passed)

    @property
    def passed(self):
        return bool(self.criteria) and all(c.passed for c in self.criteria)


@dataclass
class Context:
    """What every check gets: the generated truth, a scratch folder, limits, the database."""

    truth: Path          # folder written by vv.synth.atlas.generate
    work: Path
    limits: dict
    spec: object         # the AtlasSpec the truth was generated from
    db: str | None = None  # None: SQLite; else a PostgreSQL server URL (a database per check)
    _dbs: list = field(default_factory=list)
    _catalogs: list = field(default_factory=list)
    _variants: list | None = None
    memo: dict = field(default_factory=dict)   # set-ups shared by several checks of one run

    @property
    def manifest(self):
        return self.truth / "manifest"

    def scratch(self, name):
        p = self.work / name
        if p.exists():
            shutil.rmtree(p)
        p.mkdir(parents=True)
        return p

    def copy_manifest(self, name):
        target = self.scratch(name) / "manifest"
        shutil.copytree(self.manifest, target)
        return target

    def new_catalog(self, name) -> Catalog:
        """A fresh, empty catalogue with the truth's resolved-RRID cache. Each call gets its own
        folder, so a catalogue in use is never deleted by a later one (Windows refuses to delete an
        open database, and elsewhere it would vanish under its user)."""
        used = {Path(c.store_dir).name for c in self._catalogs if c.store_dir}
        folder, n = f"store-{name}", 1
        while folder in used:
            n += 1
            folder = f"store-{name}-{n}"
        store = self.scratch(folder)
        shutil.copy(self.truth / "rrid_cache.tsv", store / "rrid_cache.tsv")
        if self.db is None:
            cat = Catalog.open(store)
            self._catalogs.append(cat)
            return cat
        from sqlalchemy import create_engine, text
        from sqlalchemy.engine import make_url
        dbname = f"metaatlas_vv_{name.replace('-', '_')}_{uuid.uuid4().hex[:8]}"
        admin = create_engine(self.db, isolation_level="AUTOCOMMIT")
        with admin.connect() as c:
            c.execute(text(f'CREATE DATABASE "{dbname}"'))
        admin.dispose()
        self._dbs.append(dbname)
        url = make_url(self.db).set(database=dbname).render_as_string(hide_password=False)
        cat = Catalog.open(url, store_dir=store)
        self._catalogs.append(cat)
        return cat

    def variants(self):
        """The planted-error manifests (written once)."""
        if self._variants is None:
            from ..synth.errors import plant
            self._variants = plant(self.manifest, self.scratch("variants"))
        return self._variants

    def close(self):
        for cat in self._catalogs:
            cat.close()
        if self.db is None or not self._dbs:
            return
        from sqlalchemy import create_engine, text
        admin = create_engine(self.db, isolation_level="AUTOCOMMIT")
        with admin.connect() as c:
            for name in self._dbs:
                c.execute(text(f'DROP DATABASE IF EXISTS "{name}" WITH (FORCE)'))
        admin.dispose()
