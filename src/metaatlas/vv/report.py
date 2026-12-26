"""The V&V report: report.md and a self-contained report.html from results.json."""
from __future__ import annotations

import html
import json
from pathlib import Path

import pandas as pd

from .requirements import BY_ID, GOALS, KNOWN_FAILURES
from .run import excused, gate_name, known, strict_ok

_BADGE = {"PASS": "pass", "FAIL": "fail", "NOT RUN": "notrun", "PLANNED": "planned"}


def _summary(doc):
    reqs = doc["requirements"]
    count = {s: sum(r["status"] == s for r in reqs) for s in _BADGE}
    gated = [r for r in reqs if r["gated"]]
    return count, gated, strict_ok(doc)


def _status(r) -> str:
    return "FAIL (known)" if excused(r) else r["status"]


def _known_rows(doc) -> list[tuple]:
    """(requirement, criterion, measured, reason, what would settle it) of the known failures seen."""
    by = {(k.id, k.criterion): k for k in KNOWN_FAILURES}
    return [(rid, name, m, k.reason, k.next) for rid, name, m in known(doc)[0]
            for (i, c), k in by.items() if i == rid and name.startswith(c)]


def markdown(doc) -> str:
    count, gated, gate_ok = _summary(doc)
    env = doc["environment"]
    lines = ["# MetaAnalysis V&V report", "",
             f"Generated {doc['generated']} · metaatlas {env['metaatlas']} · Python {env['python']} · "
             f"{env['database']} · {env['platform']}", "",
             f"**{gate_name(doc).capitalize()}: {'PASSED' if gate_ok else 'NOT PASSED'}** "
             f"({sum(r['status'] == 'PASS' for r in gated)} of {len(gated)} gated requirements pass). "
             f"Overall: {count['PASS']} pass, {count['FAIL']} fail, {count['NOT RUN']} not run, "
             f"{count['PLANNED']} planned for later milestones.", ""]
    rows = _known_rows(doc)
    if rows:
        lines += ["**Known failures** (the gate lets these criteria fail, and nothing else):", ""]
        lines += [f"- {rid}: {name}: {m}. {why} To settle it: {nxt}" for rid, name, m, why, nxt in rows] + [""]
    lines += ["| ID | Requirement | Risk | Milestone | Status | Key result |", "|---|---|---|---|---|---|"]
    for r in doc["requirements"]:
        key = r["criteria"][0]["measured"] if r["criteria"] else ""
        if r["criteria"]:
            failed = [c for c in r["criteria"] if not c["passed"]]
            key = (failed[0] if failed else r["criteria"][-1])
            key = f"{key['name']}: {key['measured']}"
        lines.append(f"| {r['id']} | {r['title']} | {r['risk']} | {r['milestone']} | **{_status(r)}** | "
                     f"{key.replace('|', '/')} |")
    for r in doc["requirements"]:
        if r["status"] == "PLANNED":
            continue
        req = BY_ID[r["id"]]
        lines += ["", f"## {r['id']}: {r['title']} — {_status(r)}", "", f"**Requirement.** {req.statement}",
                  "", f"**Method.** {req.method}", "", "| Criterion | Measured | Limit | Result |",
                  "|---|---|---|---|"]
        for c in r["criteria"]:
            lines.append(f"| {c['name']} | {c['measured']} | {c['limit']} | {'pass' if c['passed'] else 'FAIL'} |")
        if r["tables"]:
            lines += ["", "Evidence: " + ", ".join(f"`{t}`" for t in r["tables"])]
        for n in r["notes"]:
            lines += ["", "```", n.strip(), "```"]
        lines += ["", f"*{r['kind']}; risk class {r['risk']}; {r['seconds']} s*"]
    lines += ["", "## Traceability", "", "| Goal | Requirements (status) |", "|---|---|"]
    status = {r["id"]: r["status"] for r in doc["requirements"]}
    for g, name in GOALS.items():
        ids = [f"{i} ({status[i]})" for i, req in BY_ID.items() if g in req.goals]
        lines.append(f"| {g} {name} | {', '.join(ids)} |")
    lines += ["", "## Limits", "", "```json", json.dumps(doc["limits"], indent=2), "```", "",
              "## Environment", "", "```json", json.dumps(env, indent=2), "```", "",
              "## Known limitations", "",
              "- Requirements marked *planned* belong to later milestones and are not yet checked.",
              "- Ontology terms are checked against the pinned snapshots listed above; ChEBI, FBbi, "
              "OBI, EFO, PR and UniProt identifiers are format-checked only unless a snapshot is loaded.",
              "- RRIDs are checked against the resolved-RRID cache; resolving them online is a curator step.",
              "- The identifier check is a safety net and does not replace de-identification before import."]
    return "\n".join(lines) + "\n"


_CSS = """
:root{--bg:#fff;--fg:#1d1f23;--muted:#5b616e;--line:#d9dce1;--pass:#1a7f37;--fail:#c62828;--nr:#9a6700;--pl:#6b7280;--card:#f6f8fa}
@media (prefers-color-scheme:dark){:root{--bg:#111316;--fg:#e6e8eb;--muted:#9aa1ab;--line:#2d3138;--pass:#4ac26b;--fail:#ff7b72;--nr:#d29922;--pl:#8b949e;--card:#1a1d22}}
body{background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,sans-serif;margin:0;padding:24px 16px;max-width:1100px;margin-inline:auto}
h1{font-size:24px}h2{font-size:18px;margin-top:32px;border-top:1px solid var(--line);padding-top:16px}
table{border-collapse:collapse;width:100%;font-size:14px;margin:8px 0}td,th{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
.wrap{overflow-x:auto}.muted{color:var(--muted)}.b{font-weight:600;padding:1px 8px;border-radius:10px;font-size:12px;white-space:nowrap}
.pass{color:var(--pass)}.fail{color:var(--fail)}.notrun{color:var(--nr)}.planned{color:var(--pl)}
pre{background:var(--card);padding:10px;overflow-x:auto;font-size:12px}details{margin:6px 0}
"""


def _table_html(path, limit=50):
    df = pd.read_csv(path)
    more = f"<p class=muted>first {limit} of {len(df)} rows</p>" if len(df) > limit else ""
    return f"<div class=wrap>{df.head(limit).to_html(index=False, border=0, escape=True)}</div>{more}"


def _known_html(doc) -> str:
    e = html.escape
    rows = "".join(f"<li><b>{e(rid)}</b>: {e(name)}: {e(m)}. {e(why)} To settle it: {e(nxt)}</li>"
                   for rid, name, m, why, nxt in _known_rows(doc))
    return f"<p><b>Known failures</b> (the gate lets these criteria fail, and nothing else):</p><ul>{rows}</ul>" \
        if rows else ""


def to_html(doc, results: Path) -> str:
    count, gated, gate_ok = _summary(doc)
    env = doc["environment"]
    e = html.escape
    parts = [f"<!doctype html><html lang=en><head><meta charset=utf-8><meta name=viewport "
             f"content='width=device-width,initial-scale=1'><title>MetaAnalysis V&amp;V report</title>"
             f"<style>{_CSS}</style></head><body><h1>MetaAnalysis V&amp;V report</h1>",
             f"<p class=muted>{e(doc['generated'])} · metaatlas {e(env['metaatlas'])} · Python "
             f"{e(env['python'])} · {e(env['database'])}</p>",
             f"<p><b>{e(gate_name(doc).capitalize())}: <span class={'pass' if gate_ok else 'fail'}>"
             f"{'PASSED' if gate_ok else 'NOT PASSED'}</span></b> — {count['PASS']} pass, {count['FAIL']} fail, "
             f"{count['NOT RUN']} not run, {count['PLANNED']} planned.</p>",
             _known_html(doc),
             "<div class=wrap><table><tr><th>ID</th><th>Requirement</th><th>Risk</th><th>Milestone</th><th>Status</th></tr>"]
    for r in doc["requirements"]:
        cls = _BADGE[r["status"]]
        link = f"<a href='#{r['id']}'>{e(r['id'])}</a>" if r["status"] != "PLANNED" else e(r["id"])
        parts.append(f"<tr><td>{link}</td><td>{e(r['title'])}</td><td>{r['risk']}</td><td>{r['milestone']}</td>"
                     f"<td><span class='b {cls}'>{_status(r)}</span></td></tr>")
    parts.append("</table></div>")
    for r in doc["requirements"]:
        if r["status"] == "PLANNED":
            continue
        req = BY_ID[r["id"]]
        parts.append(f"<h2 id='{r['id']}'>{e(r['id'])}: {e(r['title'])} — <span class={_BADGE[r['status']]}>"
                     f"{_status(r)}</span></h2><p>{e(req.statement)}</p><p class=muted>{e(req.method)}</p>"
                     "<div class=wrap><table><tr><th>Criterion</th><th>Measured</th><th>Limit</th><th></th></tr>")
        for c in r["criteria"]:
            parts.append(f"<tr><td>{e(c['name'])}</td><td>{e(c['measured'])}</td><td>{e(c['limit'])}</td>"
                         f"<td class={'pass' if c['passed'] else 'fail'}>{'pass' if c['passed'] else 'FAIL'}</td></tr>")
        parts.append("</table></div>")
        for t in r["tables"]:
            parts.append(f"<details><summary>{e(t)}</summary>{_table_html(results / t)}</details>")
        for n in r["notes"]:
            parts.append(f"<pre>{e(n)}</pre>")
    parts.append(f"<h2>Limits and environment</h2><pre>{e(json.dumps(doc['limits'], indent=2))}</pre>"
                 f"<pre>{e(json.dumps(env, indent=2))}</pre></body></html>")
    return "".join(parts)


def write(results):
    results = Path(results)
    doc = json.loads((results / "results.json").read_text(encoding="utf-8"))
    (results / "report.md").write_text(markdown(doc), encoding="utf-8")
    (results / "report.html").write_text(to_html(doc, results), encoding="utf-8")
    return results / "report.html"
