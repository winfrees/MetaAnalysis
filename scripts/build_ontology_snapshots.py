"""Build the pinned ontology snapshots bundled in `metaatlas/ontology/data`.

Each snapshot is a gzipped TSV of the terms the catalogue validates against, plus an entry
in `snapshots.json` that records where it came from (URL, data version, SHA-256 of the
source file, date). Re-running with the same source files gives identical output.

    python scripts/build_ontology_snapshots.py --cl cl-basic.obo --uberon uberon-basic.obo \\
        --hgnc hgnc_complete_set.txt

Sources:
    CL      https://github.com/obophenotype/cell-ontology/releases/latest/download/cl-basic.obo
    UBERON  https://github.com/obophenotype/uberon/releases/latest/download/uberon-basic.obo
    HGNC    https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
"""
from __future__ import annotations

import argparse
import csv
import datetime
import gzip
import hashlib
import io
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "src" / "metaatlas" / "ontology" / "data"

URLS = {
    "CL": "https://github.com/obophenotype/cell-ontology/releases/latest/download/cl-basic.obo",
    "UBERON": "https://github.com/obophenotype/uberon/releases/latest/download/uberon-basic.obo",
    "HGNC": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_obo(path, prefix):
    """Terms with the ontology's own prefix: (id, label, obsolete, replaced_by, is_a parents,
    part_of parents). Anatomy needs part_of: the glomerulus is part of the renal cortex."""
    version = ""
    terms, term = [], None
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("data-version:") and not version:
                version = line.split(":", 1)[1].strip()
            if line.startswith("["):
                if term:
                    terms.append(term)
                term = {"parents": [], "part_of": []} if line == "[Term]" else None
                continue
            if term is None or ": " not in line:
                continue
            key, value = line.split(": ", 1)
            if key == "id":
                term["id"] = value
            elif key == "name":
                term["label"] = value
            elif key == "is_obsolete":
                term["obsolete"] = value.strip() == "true"
            elif key == "replaced_by":
                term["replaced_by"] = value.strip()
            elif key == "is_a":
                parent = value.split(" ! ")[0].split(" {")[0].strip()
                if parent.startswith(prefix + ":"):
                    term["parents"].append(parent)
            elif key == "relationship" and value.startswith("part_of "):
                parent = value[len("part_of "):].split(" ! ")[0].split(" {")[0].strip()
                if parent.startswith(prefix + ":"):
                    term["part_of"].append(parent)
    if term:
        terms.append(term)
    rows = [
        (t["id"], t.get("label", ""), "1" if t.get("obsolete") else "0", t.get("replaced_by", ""),
         "|".join(sorted(t["parents"])), "|".join(sorted(set(t["part_of"]))))
        for t in terms if t.get("id", "").startswith(prefix + ":")
    ]
    return version, sorted(rows), ("id", "label", "obsolete", "replaced_by", "parents", "part_of")


def parse_hgnc(path):
    rows = []
    with open(path, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append((r["hgnc_id"], r["symbol"], "0" if r["status"] == "Approved" else "1",
                         r.get("prev_symbol", "").strip('"'), r.get("alias_symbol", "").strip('"'),
                         r.get("uniprot_ids", "").strip('"')))
    return "", sorted(rows), ("id", "label", "obsolete", "prev_symbols", "alias_symbols", "uniprot")


def write(name, rows, header):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    target = OUT / f"{name.lower()}.tsv.gz"
    # mtime=0 so the same input gives byte-identical output
    with gzip.GzipFile(target, "wb", mtime=0) as g:
        g.write(buf.getvalue().encode("utf-8"))
    return target


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cl")
    p.add_argument("--uberon")
    p.add_argument("--hgnc")
    p.add_argument("--retrieved", default=datetime.date.today().isoformat())
    a = p.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    index_path = OUT / "snapshots.json"
    index = json.loads(index_path.read_text(encoding="utf-8")) if index_path.exists() else {}
    jobs = [("CL", a.cl, lambda f: parse_obo(f, "CL")),
            ("UBERON", a.uberon, lambda f: parse_obo(f, "UBERON")),
            ("HGNC", a.hgnc, parse_hgnc)]
    for name, source, parse in jobs:
        if not source:
            continue
        version, rows, header = parse(source)
        target = write(name, rows, header)
        index[name] = {"file": target.name, "source": URLS[name], "data_version": version,
                       "source_sha256": sha256(source), "retrieved": a.retrieved,
                       "terms": len(rows)}
        print(f"{name}: {len(rows)} terms -> {target.name} ({version or 'no data-version'})")
    index_path.write_text(json.dumps(index, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
