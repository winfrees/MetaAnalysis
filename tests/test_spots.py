"""Extension E3, the Visium parts: spots as neighbourhoods (E3.2) and the deconvolution-bias
correction (E3.5), as units (the end-to-end check is VV-NBH-13)."""
import numpy as np
import pandas as pd
import pytest

from metaatlas.integrate import spots as SP
from metaatlas.integrate.hierarchy import Hierarchy
from metaatlas.vv.synth.omics import HIERARCHY  # Cell > Epithelial > PT, Podocyte; Immune > …


def test_spot_spec_validation():
    assert SP.SpotSpec().record() == {"cells": 8.0, "smooth": 0.0, "smooth_um": 150.0}
    SP.SpotSpec(cells="abundance")
    for bad in ({"cells": 0}, {"cells": "many"}, {"smooth": 1.5}, {"smooth_um": 0}):
        with pytest.raises(ValueError):
            SP.SpotSpec(**bad)


def test_at_depth_sums_and_reports_unresolved():
    h = Hierarchy.build(HIERARCHY)
    nodes = pd.DataFrame({"barcode": ["s1", "s2"], "PT": [0.5, 0.2], "Podocyte": [0.3, 0.2], "Immune": [0.2, 0.6]})
    p2, shallow = SP.at_depth(nodes, h, 2)
    assert list(p2.columns) == ["Immune", "PT", "Podocyte"] and shallow == pytest.approx(0.4)
    p1, shallow1 = SP.at_depth(nodes, h, 1)
    assert np.allclose(p1["Epithelial"], [0.8, 0.4]) and np.allclose(p1["Immune"], [0.2, 0.6]) and shallow1 == 0


def test_smoothing_with_lattice_neighbours():
    xy = np.array([[0, 0], [100, 0], [50, 86.6], [1000, 1000]], float)
    p = np.array([[1, 0], [0, 1], [0, 1], [1, 0]], float)
    out = SP.smooth(p, xy, 0.5, 150.0)
    assert np.allclose(out[0], [0.5, 0.5])          # neighbours 1 and 2: mean (0, 1)
    assert np.allclose(out[3], [1, 0])              # no neighbour: unchanged
    assert np.allclose(out.sum(1), 1)
    assert SP.smooth(p, xy, 0.0, 150.0) is p


def test_correct_is_exact_for_a_multiplicative_bias():
    rng = np.random.default_rng(3)
    true = rng.dirichlet(np.ones(4), 50)
    beta = np.array([0.5, 1.0, 1.3, 1.0])
    biased = true * beta
    biased /= biased.sum(1, keepdims=True)
    cols = list("abcd")
    back = SP.correct(pd.DataFrame(biased, columns=cols), dict(zip(cols, beta, strict=True)))
    assert np.allclose(back.to_numpy(), true)
    with pytest.raises(ValueError):
        SP.correct(pd.DataFrame(biased, columns=cols), {"a": 0.0})


def test_bias_factors_recover_a_multiplicative_bias_where_the_ratio_of_means_does_not():
    rng = np.random.default_rng(7)
    cols = ["A", "B", "C", "D"]
    beta = np.array([0.5, 1.0, 1.3, 1.0])
    spots, rows = {}, []
    for k in range(8):
        # clustered: A is common in a third of the spots, rare elsewhere (as podocytes in glomeruli)
        hot = rng.random(60) < 0.33
        alpha = np.where(hot[:, None], [6, 2, 1, 1], [0.2, 4, 1, 2])
        true = np.vstack([rng.dirichlet(a) for a in alpha])
        b = true * beta
        b /= b.sum(1, keepdims=True)
        spots[f"d{k}"] = pd.DataFrame(b, columns=cols)
        m = true.mean(0)
        rows += [{"donor": f"d{k}", "modality": "cells", "depth": 2, "node": c, "proportion": m[j]}
                 for j, c in enumerate(cols)]
    ft = SP.bias_factors(spots, pd.DataFrame(rows), "cells", 2).set_index("type")
    want = beta / np.exp(np.log(beta).mean())
    assert np.allclose(ft.loc[cols, "factor"], want, rtol=1e-4)
    assert abs(ft.loc["A", "ratio_of_means"] / ft.loc["B", "ratio_of_means"] - 0.5) > 0.05   # the naive estimate is off
    assert np.allclose(ft.loc[cols, "corrected_mean"], ft.loc[cols, "against_mean"], atol=1e-8)
    with pytest.raises(ValueError):
        SP.bias_factors(spots, pd.DataFrame(rows), "other", 2)
