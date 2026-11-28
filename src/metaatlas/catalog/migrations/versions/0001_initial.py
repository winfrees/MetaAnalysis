"""Initial catalogue schema: versioned records, imports, immutable releases.

Revision ID: 0001
Revises:
"""
import sqlalchemy as sa
from alembic import op

revision = "0001"
down_revision = None
branch_labels = None
depends_on = None

_IMMUTABLE = ("releases", "release_members", "imports")
_RECORD_FIELDS = "atlas, kind, key, version, data, content_hash, created_at, import_id"


def upgrade():
    op.create_table(
        "imports",
        sa.Column("id", sa.Integer, primary_key=True, autoincrement=True),
        sa.Column("atlas", sa.String(128), nullable=False),
        sa.Column("at", sa.DateTime(timezone=True), nullable=False),
        sa.Column("source", sa.Text, nullable=False),
        sa.Column("source_sha256", sa.String(64), nullable=False),
        sa.Column("summary", sa.JSON, nullable=False),
    )
    op.create_table(
        "records",
        sa.Column("id", sa.Integer, primary_key=True, autoincrement=True),
        sa.Column("atlas", sa.String(128), nullable=False),
        sa.Column("kind", sa.String(32), nullable=False),
        sa.Column("key", sa.String(512), nullable=False),
        sa.Column("version", sa.Integer, nullable=False),
        sa.Column("data", sa.JSON, nullable=False),
        sa.Column("content_hash", sa.String(64), nullable=False),
        sa.Column("is_current", sa.Boolean, nullable=False),
        sa.Column("created_at", sa.DateTime(timezone=True), nullable=False),
        sa.Column("import_id", sa.Integer, sa.ForeignKey("imports.id"), nullable=True),
        sa.UniqueConstraint("atlas", "kind", "key", "version", name="uq_record_version"),
    )
    op.create_index("ix_records_current", "records", ["atlas", "kind", "is_current"])
    op.create_table(
        "releases",
        sa.Column("tag", sa.String(128), primary_key=True),
        sa.Column("atlas", sa.String(128), nullable=False),
        sa.Column("frozen_at", sa.DateTime(timezone=True), nullable=False),
        sa.Column("catalogue_hash", sa.String(64), nullable=False),
        sa.Column("note", sa.Text, nullable=False),
        sa.Column("ontologies", sa.JSON, nullable=False),
    )
    op.create_table(
        "release_members",
        sa.Column("release", sa.String(128), sa.ForeignKey("releases.tag"), primary_key=True),
        sa.Column("kind", sa.String(32), primary_key=True),
        sa.Column("key", sa.String(512), primary_key=True),
        sa.Column("version", sa.Integer, nullable=False),
        sa.Column("content_hash", sa.String(64), nullable=False),
    )
    dialect = op.get_bind().dialect.name
    if dialect == "sqlite":
        for table in _IMMUTABLE:
            for action in ("UPDATE", "DELETE"):
                op.execute(f"CREATE TRIGGER {table}_no_{action.lower()} BEFORE {action} ON {table} "
                           f"BEGIN SELECT RAISE(ABORT, '{table} are immutable'); END")
        op.execute(f"CREATE TRIGGER records_no_edit BEFORE UPDATE OF {_RECORD_FIELDS} ON records "
                   "BEGIN SELECT RAISE(ABORT, 'record versions are never edited'); END")
        op.execute("CREATE TRIGGER records_no_delete BEFORE DELETE ON records "
                   "BEGIN SELECT RAISE(ABORT, 'record versions are never deleted'); END")
    elif dialect == "postgresql":
        op.execute("CREATE FUNCTION metaatlas_immutable() RETURNS trigger LANGUAGE plpgsql AS $$ "
                   "BEGIN RAISE EXCEPTION '% is immutable', TG_TABLE_NAME; END $$")
        for table in _IMMUTABLE:
            op.execute(f"CREATE TRIGGER {table}_immutable BEFORE UPDATE OR DELETE ON {table} "
                       "FOR EACH ROW EXECUTE FUNCTION metaatlas_immutable()")
        op.execute(f"CREATE TRIGGER records_no_edit BEFORE UPDATE OF {_RECORD_FIELDS} ON records "
                   "FOR EACH ROW EXECUTE FUNCTION metaatlas_immutable()")
        op.execute("CREATE TRIGGER records_no_delete BEFORE DELETE ON records "
                   "FOR EACH ROW EXECUTE FUNCTION metaatlas_immutable()")


def downgrade():
    raise RuntimeError("the initial schema cannot be downgraded")
