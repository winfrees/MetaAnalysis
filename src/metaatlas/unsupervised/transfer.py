"""Label transfer in a joint embedding (E4.8, plan §2D-1): cells of one set (the query, e.g.
Xenium, whose panel is too small to cluster alone) get the labels of their nearest cells in
another (the reference, e.g. labelled snRNA-seq), with a confidence, and are flagged when their
type is not in the reference.

**Labels.** Among the query cell's k nearest reference cells in the run's integrated embedding,
each label's probability is its share of the neighbours, each neighbour weighted by 1 /
distance. The most probable label is the cell's label; its probability is the **confidence**.
Below `min_confidence` the cell is `low confidence` and stays unlabelled.

**Novelty.** kNN always finds some neighbours, so a cell of a type missing from the reference
would get a confident wrong label. The run clusters every cell, reference and query together;
a cluster's **reference support** is its share of labelled reference cells, divided by that
share over the whole run. A population the reference lacks forms clusters with almost no
labelled reference cells. Query cells in a cluster with support below `min_support` (default
0.1) are `novel`, and stay unlabelled.

A distance score is reported beside it, not used: `distance_z`, the log of a cell's mean
distance to its k nearest reference cells over that to its k nearest query cells, centred on
the query's median and divided by its robust spread. It depends on how many embedding
dimensions are used (on S5, a held-out type was found at 10 dimensions and missed at 30 and
at 5), so it only ranks cells for inspection.

**The reference's own accuracy.** Each reference donor's cells are labelled from the other
donors' (leave one donor out): accuracy, recall per label, and the calibration of the
confidence. This is what a user can expect where the query resembles the reference.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .methods import WORKERS

ASSIGNED, LOW, NOVEL = "assigned", "low confidence", "novel"


def _vote(tree, labels, classes, Q, k):
    d, idx = tree.query(Q, k, workers=WORKERS)
    d, idx = d.reshape(len(Q), -1), idx.reshape(len(Q), -1)
    w = 1.0 / np.maximum(d, 1e-12)
    li = np.searchsorted(classes, labels[idx])
    P = np.zeros((len(Q), len(classes)))
    for c in range(idx.shape[1]):
        np.add.at(P, (np.arange(len(Q)), li[:, c]), w[:, c])
    P /= P.sum(1, keepdims=True)
    return P, d.mean(1)


def support(clusters, labelled_reference) -> pd.Series:
    """Per cluster: its share of labelled reference cells over that share in the whole run."""
    clusters = np.asarray(clusters)
    ref = np.asarray(labelled_reference, bool)
    overall = ref.mean()
    if overall == 0:
        raise ValueError("no labelled reference cells")
    return pd.Series(ref).groupby(clusters).mean() / overall


def transfer(H_ref, labels, H_query, k=15, min_confidence=0.5, query_support=None,
             min_support=0.1) -> tuple[pd.DataFrame, list[str]]:
    """Per query cell: `label` (or None), `best` (the most probable label), `confidence`,
    `support` (its cluster's reference support, when given), `distance_z`, `status`, and one
    `p:<label>` per reference label."""
    from scipy.spatial import cKDTree
    H_ref, H_query = np.asarray(H_ref, float), np.asarray(H_query, float)
    labels = np.asarray(labels, dtype=object).astype(str)
    if len(H_ref) == 0 or len(H_query) == 0:
        raise ValueError("label transfer needs reference and query cells")
    classes = np.array(sorted(set(labels.tolist())))
    k = int(min(k, len(H_ref)))
    P, d_ref = _vote(cKDTree(H_ref), labels, classes, H_query, k)
    kq = int(min(k, len(H_query) - 1))
    if kq >= 1:
        dq, _ = cKDTree(H_query).query(H_query, kq + 1, workers=WORKERS)
        d_q = dq.reshape(len(H_query), -1)[:, 1:].mean(1)
        lr = np.log(np.maximum(d_ref, 1e-12) / np.maximum(d_q, 1e-12))
        mad = 1.4826 * np.median(np.abs(lr - np.median(lr)))
        z = (lr - np.median(lr)) / mad if mad > 0 else np.zeros(len(lr))
    else:
        z = np.zeros(len(H_query))
    best = classes[P.argmax(1)]
    conf = P.max(1)
    sup = np.full(len(H_query), np.nan) if query_support is None else np.asarray(query_support, float)
    novel = np.nan_to_num(sup, nan=np.inf) < min_support
    status = np.where(novel, NOVEL, np.where(conf < min_confidence, LOW, ASSIGNED))
    out = pd.DataFrame({"label": np.where(status == ASSIGNED, best, None), "best": best, "confidence": conf,
                        "support": sup, "distance_z": z, "status": status})
    for j, c in enumerate(classes):
        out[f"p:{c}"] = P[:, j]
    return out, classes.tolist()


def leave_donor_out(H_ref, labels, donors, k=15) -> dict:
    """The reference labelled from itself, one donor at a time from the others: accuracy, recall
    per label, and the confidence's calibration (expected calibration error, 10 bins)."""
    from scipy.spatial import cKDTree
    H_ref = np.asarray(H_ref, float)
    labels = np.asarray(labels, dtype=object).astype(str)
    donors = np.asarray(donors, dtype=object).astype(str)
    classes = np.array(sorted(set(labels.tolist())))
    pred = np.empty(len(labels), dtype=object)
    conf = np.full(len(labels), np.nan)
    for d in sorted(set(donors.tolist())):
        out = donors == d
        if out.all():
            return {"donors": 1, "accuracy": None, "note": "one donor: nothing to leave out"}
        P, _ = _vote(cKDTree(H_ref[~out]), labels[~out], classes, H_ref[out], int(min(k, (~out).sum())))
        pred[out], conf[out] = classes[P.argmax(1)], P.max(1)
    right = pred == labels
    return {"donors": int(len(set(donors.tolist()))), "accuracy": float(right.mean()),
            "recall": {c: float(right[labels == c].mean()) for c in classes},
            "ece": expected_calibration(conf, right)}


def expected_calibration(confidence, correct, bins=10) -> float:
    confidence, correct = np.asarray(confidence, float), np.asarray(correct, float)
    if not len(confidence):
        return float("nan")
    k = np.clip(np.digitize(confidence, np.linspace(0, 1, bins + 1)[1:-1]), 0, bins - 1)
    return float(sum(abs(confidence[k == b].mean() - correct[k == b].mean()) * (k == b).sum()
                     for b in range(bins) if (k == b).any()) / len(confidence))
