import os

import pytest

from metaatlas.catalog import Catalog
from metaatlas.vv.synth.atlas import generate, quick_spec

# Qt widgets in tests run offscreen unless there is a display
if not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

PG = os.environ.get("METAATLAS_TEST_PG")  # e.g. postgresql+psycopg://postgres@localhost/postgres

BACKENDS = ["sqlite"] + (["postgresql"] if PG else [])


@pytest.fixture(scope="session")
def atlas(tmp_path_factory):
    """The quick synthetic atlas (manifest, truth, RRID cache)."""
    folder = tmp_path_factory.mktemp("atlas")
    generate(folder, quick_spec())
    return folder


@pytest.fixture(params=BACKENDS)
def new_catalog(request, tmp_path):
    """Factory for empty catalogues on each database back-end."""
    made = []

    def make(rrid_cache=None):
        store = tmp_path / f"store{len(made)}"
        store.mkdir()
        if rrid_cache:
            (store / "rrid_cache.tsv").write_bytes(rrid_cache.read_bytes())
        if request.param == "sqlite":
            cat = Catalog.open(store)
        else:
            import uuid

            from sqlalchemy import create_engine, text
            from sqlalchemy.engine import make_url
            name = f"metaatlas_test_{uuid.uuid4().hex[:10]}"
            admin = create_engine(PG, isolation_level="AUTOCOMMIT")
            with admin.connect() as c:
                c.execute(text(f'CREATE DATABASE "{name}"'))
            admin.dispose()
            cat = Catalog.open(make_url(PG).set(database=name).render_as_string(False), store_dir=store)
            cat._test_db = name
        made.append(cat)
        return cat

    yield make
    for cat in made:
        cat.engine.dispose()
        if getattr(cat, "_test_db", None):
            from sqlalchemy import create_engine, text
            admin = create_engine(PG, isolation_level="AUTOCOMMIT")
            with admin.connect() as c:
                c.execute(text(f'DROP DATABASE IF EXISTS "{cat._test_db}" WITH (FORCE)'))
            admin.dispose()
