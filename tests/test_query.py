import math

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from metaatlas.catalog.query import QueryError, columns, evaluate

DF = pd.DataFrame({
    "id": ["a", "b", "c", "d"],
    "site": ["S1", "S2", None, "S1"],
    "cov.egfr": [30.0, 90.0, np.nan, 45.0],
    "n": ["3", "10", "", "7"],
})


def ids(expr):
    return list(DF.loc[evaluate(DF, expr), "id"])


def test_basic_comparisons():
    assert ids("site == 'S1'") == ["a", "d"]
    assert ids("cov.egfr < 45") == ["a"]
    assert ids("cov.egfr <= 45 and site == 'S1'") == ["a", "d"]
    assert ids("site in ['S2', 'S3'] or cov.egfr >= 90") == ["b"]


def test_missing_values_compare_false():
    assert "c" not in ids("site != 'S1'")
    assert "c" not in ids("site not in ['S1']")
    assert "c" in ids("not site == 'S1'")  # two-valued logic: not(False) is True


def test_text_column_holding_numbers_compares_numerically():
    assert ids("n > 5") == ["b", "d"]


def test_dots_inside_strings_are_left_alone():
    df = pd.DataFrame({"name": ["a.b", "c"]})
    assert list(evaluate(df, "name == 'a.b'")) == [True, False]


@pytest.mark.parametrize("expr", [
    "__import__('os').system('true')", "site.upper() == 'S1'", "cov.egfr + 1 > 2",
    "[x for x in site]", "lambda: 1", "site == 'S1'; 1",
])
def test_rejects_anything_but_conditions(expr):
    with pytest.raises(QueryError):
        evaluate(DF, expr)


def test_unknown_column():
    with pytest.raises(QueryError, match="unknown column"):
        evaluate(DF, "colour == 'blue'")


def test_columns():
    assert columns("donor.site == 'x' and cov.egfr < 3 or qc in ['a']") == {"donor.site", "cov.egfr", "qc"}


# Property: agrees with a row-by-row Python evaluation on random data and expressions
VALUES = st.one_of(st.none(), st.floats(-100, 100, allow_nan=False).map(lambda x: round(x, 1)))
OPS = ["<", "<=", ">", ">=", "==", "!="]


@settings(max_examples=200, deadline=None)
@given(st.lists(VALUES, min_size=1, max_size=12), st.lists(VALUES, min_size=1, max_size=12),
       st.sampled_from(OPS), st.floats(-100, 100).map(lambda x: round(x, 1)),
       st.sampled_from(OPS), st.floats(-100, 100).map(lambda x: round(x, 1)),
       st.sampled_from(["and", "or"]), st.booleans())
def test_matches_python_evaluation(xs, ys, op1, v1, op2, v2, join, negate):
    n = min(len(xs), len(ys))
    df = pd.DataFrame({"x": pd.array(xs[:n], dtype="Float64").astype(float),
                       "g.y": pd.array(ys[:n], dtype="Float64").astype(float)})
    expr = f"x {op1} {v1} {join} g.y {op2} {v2}"
    expr = f"not ({expr})" if negate else expr
    got = list(evaluate(df, expr))
    import operator
    f = {"<": operator.lt, "<=": operator.le, ">": operator.gt, ">=": operator.ge,
         "==": operator.eq, "!=": operator.ne}

    def cmp(a, op, b):
        return a is not None and not (isinstance(a, float) and math.isnan(a)) and f[op](a, b)
    want = []
    for a, b in zip(df["x"], df["g.y"], strict=True):
        r = (cmp(a, op1, v1) and cmp(b, op2, v2)) if join == "and" else (cmp(a, op1, v1) or cmp(b, op2, v2))
        want.append(not r if negate else r)
    assert got == want


def test_negative_numbers():
    df = pd.DataFrame({"id": ["a", "b"], "x": [-10.0, 5.0]})
    assert list(df.loc[evaluate(df, "x < -5"), "id"]) == ["a"]
    assert list(df.loc[evaluate(df, "x in [-10, 3]"), "id"]) == ["a"]
    with pytest.raises(QueryError):
        evaluate(df, "-x < 5")
