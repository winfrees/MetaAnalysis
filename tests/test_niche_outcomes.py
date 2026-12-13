"""E3.7: niche pseudobulk and niche protein profiles (Expression / Feature with by: niche)."""
import numpy as np
import pandas as pd
import pytest
from pydantic import ValidationError

from metaatlas.experiments.aggregate import niche_labels
from metaatlas.experiments.spec import Expression, Feature


def test_by_niche_needs_a_source():
    with pytest.raises(ValidationError):
        Expression(by="niche")
    with pytest.raises(ValidationError):
        Feature(name="area_um2", niches={"integration": "x"})
    assert Expression(by="niche", niches={"integration": "x"}).niches.run is None


def test_niche_labels_spots_and_cells():
    win = pd.DataFrame({"dataset": ["v", "v", "c", "c", "c", "c"], "modality": ["visium", "visium:corrected"] + ["if"] * 4,
                        "barcode": ["A-1", "A-1", None, None, None, None], "niche": ["n1", "n2", "a", "b", "a", "b"],
                        "x": [0, 0, 0, 100, 0, 100], "y": [0, 0, 0, 0, 100, 100]})
    spots = pd.DataFrame({"spots: barcode": ["A-1", "B-1"], "centroid_x_um": [0.0, 1.0], "centroid_y_um": [0.0, 1.0]})
    assert list(niche_labels(spots, win, "v")) == ["n1", None]
    assert list(niche_labels(spots, win, "v", "visium:corrected")) == ["n2", None]
    cells = pd.DataFrame({"centroid_x_um": [10.0, 90.0, 1000.0], "centroid_y_um": [5.0, 95.0, 1000.0]})
    lab = niche_labels(cells, win, "c")
    assert list(lab[:2]) == ["a", "b"] and lab[2] is None           # beyond 1.5 × the spacing: no niche
    assert all(x is None for x in niche_labels(cells, win, "other"))
    assert isinstance(lab, np.ndarray)
