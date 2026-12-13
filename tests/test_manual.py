"""The user manual (docs/manual): its example specs load, and its links and images resolve."""
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MANUAL = ROOT / "docs" / "manual"
GUIDE = ROOT / "src" / "metaatlas" / "gui" / "manual" / "README.md"


def _slug(heading):
    return re.sub(r"[^\w\- ]", "", heading.strip().lower()).replace(" ", "-")


@pytest.mark.parametrize("doc", [MANUAL / "README.md", GUIDE], ids=["manual", "gui-guide"])
def test_links_and_images_resolve(doc):
    bad = []
    for link in re.findall(r"\]\(([^)\s]+)\)", doc.read_text(encoding="utf-8")):
        if link.startswith("http"):
            continue
        path, _, anchor = link.partition("#")
        target = (doc.parent / path).resolve() if path else doc
        if not target.exists():
            bad.append(link)
        elif anchor and target.suffix == ".md":
            heads = {_slug(h) for h in re.findall(r"^#+ (.*)$", target.read_text(encoding="utf-8"), re.M)}
            if anchor not in heads:
                bad.append(link)
    assert not bad


def test_example_specs_load(monkeypatch):
    from metaatlas.experiments.spec import load as experiment
    from metaatlas.integrate.spec import load as integration
    from metaatlas.unsupervised import load as analysis
    ex = MANUAL / "examples"
    monkeypatch.chdir(ex)                      # the integration spec names hierarchy.yaml beside it
    for name in ("aki-vs-ref", "xenium-pt-injury", "pt-progression"):
        assert experiment(ex / f"{name}.yaml").name == name
    assert integration(ex / "imaging-vs-snrna.yaml").name == "imaging-vs-snrna"
    assert analysis(ex / "visium-domains.yaml").name == "visium-domains"
