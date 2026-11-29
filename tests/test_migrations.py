from sqlalchemy import create_engine, inspect

from metaatlas.catalog import migrate
from metaatlas.catalog.store import Base


def _schema(engine):
    insp = inspect(engine)
    out = {}
    for t in insp.get_table_names():
        if t == "alembic_version":
            continue
        out[t] = {c["name"]: (str(c["type"]).split("(")[0], c["nullable"]) for c in insp.get_columns(t)}
    return out


def test_migration_builds_the_orm_schema(tmp_path):
    """The hand-written migration and the ORM models describe the same tables and columns."""
    a = create_engine(f"sqlite:///{tmp_path / 'a.sqlite'}")
    migrate.upgrade(a)
    b = create_engine(f"sqlite:///{tmp_path / 'b.sqlite'}")
    Base.metadata.create_all(b)
    sa, sb = _schema(a), _schema(b)
    assert sa.keys() == sb.keys()
    for t in sa:
        assert {k: v[0] for k, v in sa[t].items()} == {k: v[0] for k, v in sb[t].items()}, t
    assert migrate.current(a) == migrate.head() == "0002"
    a.dispose()
    b.dispose()


def test_upgrade_is_idempotent(tmp_path):
    e = create_engine(f"sqlite:///{tmp_path / 'a.sqlite'}")
    migrate.upgrade(e)
    migrate.upgrade(e)
    assert migrate.current(e) == "0002"
    e.dispose()
