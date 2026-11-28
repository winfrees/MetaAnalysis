"""Create or upgrade a catalogue database to the current schema with Alembic."""
from __future__ import annotations

from importlib import resources

from alembic import command
from alembic.config import Config
from alembic.runtime.migration import MigrationContext
from alembic.script import ScriptDirectory


def _config():
    cfg = Config()
    cfg.set_main_option("script_location", str(resources.files("metaatlas.catalog") / "migrations"))
    return cfg


def head():
    return ScriptDirectory.from_config(_config()).get_current_head()


def current(engine):
    with engine.connect() as conn:
        return MigrationContext.configure(conn).get_current_revision()


def upgrade(engine):
    """Bring the database to the newest schema (a no-op when it is already there)."""
    cfg = _config()
    with engine.begin() as conn:
        cfg.attributes["connection"] = conn
        command.upgrade(cfg, "head")
