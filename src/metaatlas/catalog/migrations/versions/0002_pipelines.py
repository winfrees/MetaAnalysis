"""Pipeline registry (M3): immutable registered pipeline versions.

Revision ID: 0002
Revises: 0001
"""
import sqlalchemy as sa
from alembic import op

revision = "0002"
down_revision = "0001"
branch_labels = None
depends_on = None


def upgrade():
    op.create_table(
        "pipelines",
        sa.Column("name", sa.String(128), primary_key=True),
        sa.Column("version", sa.Integer, primary_key=True),
        sa.Column("spec_hash", sa.String(64), nullable=False),
        sa.Column("spec", sa.JSON, nullable=False),
        sa.Column("registered_at", sa.DateTime(timezone=True), nullable=False),
        sa.Column("note", sa.Text, nullable=False),
    )
    dialect = op.get_bind().dialect.name
    if dialect == "sqlite":
        for action in ("UPDATE", "DELETE"):
            op.execute(f"CREATE TRIGGER pipelines_no_{action.lower()} BEFORE {action} ON pipelines "
                       "BEGIN SELECT RAISE(ABORT, 'pipelines are immutable'); END")
    elif dialect == "postgresql":
        op.execute("CREATE TRIGGER pipelines_immutable BEFORE UPDATE OR DELETE ON pipelines "
                   "FOR EACH ROW EXECUTE FUNCTION metaatlas_immutable()")


def downgrade():
    raise RuntimeError("the pipeline registry cannot be downgraded")
