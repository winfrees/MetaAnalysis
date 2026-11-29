"""The content-addressed result cache (task M3.6).

    <store>/cache/<key[:2]>/<key>/   one pipeline step's outputs for one dataset
        labels.npz / table.parquet   what the step wrote
        record.json                  its provenance (written last)

A step's key is the SHA-256 of the step's canonical spec, the keys of the steps it reads, the
dataset's inputs (file checksums, voxel size, channel records and roles), the seed and the
versions of the tools it runs. The same key means the same result, so it is reused; any
change gives a new key, so a stale result is never mixed with a new one.

An entry exists only once `record.json` is in place. Each step is written in a temporary
folder that is moved into place when complete, so a killed run leaves no half-written entry,
and a resumed run simply finds what is already there.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import uuid
from pathlib import Path


class Cache:
    def __init__(self, root):
        self.root = Path(root)

    def path(self, key: str) -> Path:
        return self.root / key[:2] / key

    def has(self, key: str) -> bool:
        return (self.path(key) / "record.json").exists()

    def record(self, key: str) -> dict:
        return json.loads((self.path(key) / "record.json").read_text(encoding="utf-8"))

    def begin(self) -> Path:
        tmp = self.root / ".tmp" / uuid.uuid4().hex
        tmp.mkdir(parents=True)
        return tmp

    def commit(self, tmp: Path, key: str, record: dict) -> Path:
        """Add the record (with output checksums) and move the entry into place."""
        record = dict(record)
        record["outputs"] = outputs_of(tmp)
        (tmp / "record.json").write_text(json.dumps(record, indent=1, default=str) + "\n",
                                         encoding="utf-8", newline="\n")
        final = self.path(key)
        final.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.replace(tmp, final)
        except OSError:
            if not self.has(key):   # someone else wrote the same key: keep theirs
                raise
            shutil.rmtree(tmp, ignore_errors=True)
        step = (record.get("step") or {}).get("digest")
        if step and record.get("seconds") is not None:
            # one line per step run, for cost estimates (a short append is safe across processes)
            with open(self.root / "timings.jsonl", "a", encoding="utf-8", newline="\n") as f:
                f.write(json.dumps({"step": step, "seconds": record["seconds"]}) + "\n")
        return final

    def timings(self) -> dict[str, list[float]]:
        out: dict[str, list[float]] = {}
        p = self.root / "timings.jsonl"
        if p.exists():
            for line in p.read_text(encoding="utf-8").splitlines():
                try:
                    d = json.loads(line)
                except json.JSONDecodeError:
                    continue
                out.setdefault(d["step"], []).append(float(d["seconds"]))
        return out

    def abort(self, tmp: Path):
        shutil.rmtree(tmp, ignore_errors=True)

    def keys(self):
        if not self.root.exists():
            return []
        return sorted(p.name for d in self.root.iterdir() if d.is_dir() and d.name != ".tmp"
                      for p in d.iterdir() if (p / "record.json").exists())

    def gc(self, keep: set[str]) -> int:
        """Remove every entry not in `keep`, and leftover temporary folders. Returns the count."""
        n = 0
        for key in self.keys():
            if key not in keep:
                shutil.rmtree(self.path(key))
                n += 1
        shutil.rmtree(self.root / ".tmp", ignore_errors=True)
        return n

    def verify(self, key: str) -> bool:
        """The entry's files still match the checksums in its record."""
        rec = self.record(key)
        return outputs_of(self.path(key), exclude={"record.json"}) == rec.get("outputs")


def outputs_of(folder: Path, exclude=("record.json",)) -> dict[str, str]:
    out = {}
    for f in sorted(p for p in Path(folder).rglob("*") if p.is_file()):
        rel = f.relative_to(folder).as_posix()
        if rel in exclude:
            continue
        h = hashlib.sha256()
        with open(f, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 20), b""):
                h.update(block)
        out[rel] = h.hexdigest()
    return out
