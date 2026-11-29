"""Database tables of the catalogue (SQLite locally, PostgreSQL on a server: decision D2).

Every entity is stored as a versioned record: (atlas, kind, key, version) with its data as
JSON and a SHA-256 of the canonical JSON. Records are append-only. A change to an entity
adds a new version and moves the `is_current` flag; old versions are never edited or deleted,
so a release (a list of record versions) always means the same thing.

Releases and their members are immutable. This is enforced twice: by an ORM guard here and
by database triggers (see the migration `0001_initial`).
"""
from __future__ import annotations

import datetime
import hashlib
import json

from sqlalchemy import (
    JSON,
    Boolean,
    DateTime,
    ForeignKey,
    Index,
    Integer,
    String,
    Text,
    UniqueConstraint,
    event,
    inspect,
)
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column


class FrozenError(RuntimeError):
    """An attempt to change something immutable (a release, or a stored record version)."""


def utcnow():
    return datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)


def canonical(data) -> str:
    return json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=False, default=str)


def content_hash(data) -> str:
    return hashlib.sha256(canonical(data).encode("utf-8")).hexdigest()


class Base(DeclarativeBase):
    pass


class Import(Base):
    __tablename__ = "imports"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    atlas: Mapped[str] = mapped_column(String(128))
    at: Mapped[datetime.datetime] = mapped_column(DateTime(timezone=True), default=utcnow)
    source: Mapped[str] = mapped_column(Text)
    source_sha256: Mapped[str] = mapped_column(String(64))
    summary: Mapped[dict] = mapped_column(JSON)


class Record(Base):
    __tablename__ = "records"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    atlas: Mapped[str] = mapped_column(String(128))
    kind: Mapped[str] = mapped_column(String(32))
    key: Mapped[str] = mapped_column(String(512))
    version: Mapped[int] = mapped_column(Integer)
    data: Mapped[dict] = mapped_column(JSON)
    content_hash: Mapped[str] = mapped_column(String(64))
    is_current: Mapped[bool] = mapped_column(Boolean, default=True)
    created_at: Mapped[datetime.datetime] = mapped_column(DateTime(timezone=True), default=utcnow)
    import_id: Mapped[int | None] = mapped_column(ForeignKey("imports.id"), nullable=True)

    __table_args__ = (
        UniqueConstraint("atlas", "kind", "key", "version", name="uq_record_version"),
        Index("ix_records_current", "atlas", "kind", "is_current"),
    )


class Release(Base):
    __tablename__ = "releases"
    tag: Mapped[str] = mapped_column(String(128), primary_key=True)
    atlas: Mapped[str] = mapped_column(String(128))
    frozen_at: Mapped[datetime.datetime] = mapped_column(DateTime(timezone=True), default=utcnow)
    catalogue_hash: Mapped[str] = mapped_column(String(64))
    note: Mapped[str] = mapped_column(Text, default="")
    ontologies: Mapped[dict] = mapped_column(JSON, default=dict)


class ReleaseMember(Base):
    __tablename__ = "release_members"
    release: Mapped[str] = mapped_column(ForeignKey("releases.tag"), primary_key=True)
    kind: Mapped[str] = mapped_column(String(32), primary_key=True)
    key: Mapped[str] = mapped_column(String(512), primary_key=True)
    version: Mapped[int] = mapped_column(Integer)
    content_hash: Mapped[str] = mapped_column(String(64))


class PipelineRecord(Base):
    """A registered pipeline version (M3). Immutable: a change is a new version."""

    __tablename__ = "pipelines"
    name: Mapped[str] = mapped_column(String(128), primary_key=True)
    version: Mapped[int] = mapped_column(Integer, primary_key=True)
    spec_hash: Mapped[str] = mapped_column(String(64))
    spec: Mapped[dict] = mapped_column(JSON)
    registered_at: Mapped[datetime.datetime] = mapped_column(DateTime(timezone=True), default=utcnow)
    note: Mapped[str] = mapped_column(Text, default="")


@event.listens_for(Session, "before_flush")
def _guard(session, flush_context, instances):
    for obj in list(session.dirty) + list(session.deleted):
        if isinstance(obj, (Release, ReleaseMember, Import, PipelineRecord)):
            raise FrozenError(f"{type(obj).__name__} is immutable")
        if isinstance(obj, Record):
            if obj in session.deleted:
                raise FrozenError("record versions are never deleted")
            state = inspect(obj)
            changed = {a.key for a in state.attrs if a.history.added or a.history.deleted}
            if changed - {"is_current"}:
                raise FrozenError(f"record versions are never edited (tried: {sorted(changed)})")
