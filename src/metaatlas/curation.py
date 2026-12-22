"""Curated proposals with a review (E4.16, E4.17; plan §2F).

A proposal has an author, a date, a kind, its content and its evidence, and a status:
`proposed`, then `accepted` or `rejected` by a reviewer who is **not** its author. Each decision is
kept with the reviewer's name, the date and a note. A decided proposal is not decided again: a
change of mind is a new proposal.

    reg = ProposalRegistry.of(catalog)
    p = reg.propose("node", {"name": "Myofibroblast", "parent": "Fibroblast"}, evidence, author="ana")
    reg.decide(p.id, "accepted", reviewer="ben", note="markers and stability convincing")

Records: `<store>/proposals/<kind>/<id>.json`; the id is the first 12 hex digits of the content's
SHA-256, so the same proposal (kind, content) is never made twice while it is open.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

STATUSES = ("proposed", "accepted", "rejected")


class ReviewError(ValueError):
    pass


@dataclass
class Proposal:
    kind: str
    content: dict
    evidence: dict
    author: str
    created: str
    id: str = ""
    status: str = "proposed"
    reviews: list[dict] = field(default_factory=list)
    outcome: dict = field(default_factory=dict)       # what acceptance made, e.g. {"hierarchy": "kidney@3"}

    @property
    def decision(self) -> dict | None:
        return self.reviews[-1] if self.reviews else None


def _now() -> str:
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def proposal_id(kind, content) -> str:
    return hashlib.sha256(json.dumps({"kind": kind, "content": content}, sort_keys=True,
                                     default=str).encode()).hexdigest()[:12]


class ProposalRegistry:
    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if not catalog.store_dir:
            raise ValueError("this catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "proposals")

    def _path(self, kind, pid) -> Path:
        return self.root / kind / f"{pid}.json"

    def _write(self, p: Proposal):
        self._path(p.kind, p.id).parent.mkdir(parents=True, exist_ok=True)
        self._path(p.kind, p.id).write_text(json.dumps(asdict(p), indent=1, sort_keys=True, default=float) + "\n",
                                            encoding="utf-8")

    def propose(self, kind, content: dict, evidence: dict, author: str, created: str | None = None) -> Proposal:
        if not str(author).strip():
            raise ReviewError("a proposal needs an author")
        pid = proposal_id(kind, content)
        if self._path(kind, pid).exists():
            old = self.get(pid, kind)
            if old.status == "proposed":
                return old
            pid = proposal_id(kind, {**content, "_after": old.id, "_at": created or _now()})
        p = Proposal(kind=kind, content=content, evidence=evidence, author=str(author), created=created or _now(),
                     id=pid)
        self._write(p)
        return p

    def get(self, pid, kind=None) -> Proposal:
        kinds = [kind] if kind else (sorted(x.name for x in self.root.iterdir() if x.is_dir())
                                     if self.root.exists() else [])
        for k in kinds:
            f = self._path(k, pid)
            if f.exists():
                return Proposal(**json.loads(f.read_text(encoding="utf-8")))
        raise KeyError(f"no proposal {pid!r}")

    def list(self, kind=None, status=None) -> list[Proposal]:
        out = []
        for k in ([kind] if kind else (sorted(x.name for x in self.root.iterdir() if x.is_dir())
                                       if self.root.exists() else [])):
            for f in sorted((self.root / k).glob("*.json")) if (self.root / k).exists() else []:
                p = Proposal(**json.loads(f.read_text(encoding="utf-8")))
                if status is None or p.status == status:
                    out.append(p)
        return sorted(out, key=lambda p: (p.created, p.id))

    def decide(self, pid, decision, reviewer, note="", kind=None, outcome=None, date=None) -> Proposal:
        """Accept or reject. The reviewer must not be the author; a decided proposal stays decided."""
        if decision not in ("accepted", "rejected"):
            raise ReviewError("the decision is 'accepted' or 'rejected'")
        p = self.get(pid, kind)
        if not str(reviewer).strip():
            raise ReviewError("a decision needs a reviewer")
        if str(reviewer).strip().casefold() == p.author.strip().casefold():
            raise ReviewError(f"{reviewer!r} wrote proposal {pid}: a different person must review it")
        if p.status != "proposed":
            raise ReviewError(f"proposal {pid} is already {p.status} (make a new proposal to change it)")
        p.status = decision
        p.reviews.append({"reviewer": str(reviewer), "decision": decision, "note": note, "date": date or _now()})
        if outcome:
            p.outcome.update(outcome)
        self._write(p)
        return p

    def set_outcome(self, p: Proposal, outcome: dict) -> Proposal:
        p.outcome.update(outcome)
        self._write(p)
        return p
