"""Alembic environment: runs on the connection passed in by `metaatlas.catalog.migrate`."""
from alembic import context

from metaatlas.catalog.store import Base

connection = context.config.attributes["connection"]
context.configure(connection=connection, target_metadata=Base.metadata, render_as_batch=True)
with context.begin_transaction():
    context.run_migrations()
