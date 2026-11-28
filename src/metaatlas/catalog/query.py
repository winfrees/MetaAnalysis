"""A small, safe filter language for catalogue queries and query-defined cohorts.

    diagnosis == 'CKD' and egfr < 45
    modality in ['3d-cytometry', 'codex'] and not qc == 'failed'
    donor.sex == 'female' or donor.age_band in ['60-69', '70-79']

Supported: comparisons (==, !=, <, <=, >, >=, in, not in), and / or / not, parentheses,
strings, numbers, booleans, None, and lists. Column names may contain dots
(`donor.diagnosis`, `cov.egfr`). Nothing else is allowed (no calls, attributes or
arithmetic), so a saved cohort can never run code. Comparisons with a missing value are
False, as in SQL.
"""
from __future__ import annotations

import ast
import re

import numpy as np
import pandas as pd


class QueryError(ValueError):
    pass


_DOTTED = re.compile(r"(?<![\w'\"])([A-Za-z_]\w*(?:\.[A-Za-z_]\w*)+)")
_OPS = {
    ast.Eq: lambda a, b: a == b, ast.NotEq: lambda a, b: a != b,
    ast.Lt: lambda a, b: a < b, ast.LtE: lambda a, b: a <= b,
    ast.Gt: lambda a, b: a > b, ast.GtE: lambda a, b: a >= b,
}


def _protect_dots(expr):
    """Rewrite dotted names to single identifiers outside string literals."""
    out, names = [], {}
    for i, part in enumerate(re.split(r"('(?:[^'\\]|\\.)*'|\"(?:[^\"\\]|\\.)*\")", expr)):
        if i % 2:  # string literal
            out.append(part)
            continue

        def repl(m):
            alias = f"__d{len(names)}"
            names[alias] = m.group(1)
            return alias
        out.append(_DOTTED.sub(repl, part))
    return "".join(out), names


def parse(expr):
    """Parse and check an expression; returns (tree, alias map). Raises QueryError."""
    if not expr or not expr.strip():
        raise QueryError("empty query")
    text, names = _protect_dots(expr)
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError as e:
        raise QueryError(f"cannot parse query: {e.msg}") from None
    for node in ast.walk(tree):
        if not isinstance(node, (ast.Expression, ast.BoolOp, ast.And, ast.Or, ast.UnaryOp, ast.Not,
                                 ast.Compare, ast.Name, ast.Load, ast.Constant, ast.List, ast.Tuple,
                                 ast.In, ast.NotIn, ast.USub, ast.UAdd, *_OPS)):
            raise QueryError(f"not allowed in a query: {type(node).__name__}")
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)) and not (
                isinstance(node.operand, ast.Constant) and isinstance(node.operand.value, (int, float))):
            raise QueryError("a sign (+ or -) is only allowed in front of a number")
    return tree, names


def columns(expr):
    """The column names an expression uses."""
    tree, names = parse(expr)
    return {names.get(n.id, n.id) for n in ast.walk(tree) if isinstance(n, ast.Name)
            and n.id not in ("True", "False", "None")}


def evaluate(df: pd.DataFrame, expr: str) -> pd.Series:
    """Boolean mask of the rows of `df` matching `expr`."""
    tree, names = parse(expr)

    def value(node):
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            v = node.operand.value
            return -v if isinstance(node.op, ast.USub) else v
        if isinstance(node, (ast.List, ast.Tuple)):
            return [value(e) for e in node.elts]
        if isinstance(node, ast.Name):
            col = names.get(node.id, node.id)
            if col not in df.columns:
                raise QueryError(f"unknown column {col!r}")
            return df[col]
        return mask(node)

    def compare(left, op, right):
        if isinstance(op, (ast.In, ast.NotIn)):
            if not isinstance(right, list):
                raise QueryError("'in' needs a list on the right, e.g. x in ['a', 'b']")
            if not isinstance(left, pd.Series):
                left = pd.Series([left] * len(df), index=df.index)
            m = left.isin(right).fillna(False).astype(bool)
            present = left.notna()
            return (~m & present) if isinstance(op, ast.NotIn) else m
        if isinstance(left, pd.Series) and isinstance(right, pd.Series):
            known = left.notna() & right.notna()
        elif isinstance(left, pd.Series):
            known = left.notna()
        elif isinstance(right, pd.Series):
            known = right.notna()
        else:
            return pd.Series(bool(_OPS[type(op)](left, right)), index=df.index)
        a, b = _coerce(left, right)
        with np.errstate(invalid="ignore"):
            try:
                res = _OPS[type(op)](a, b)
            except TypeError:
                raise QueryError("cannot compare text with a number") from None
        return pd.Series(res, index=df.index).fillna(False).astype(bool) & known

    def mask(node):
        if isinstance(node, ast.Expression):
            return mask(node.body)
        if isinstance(node, ast.BoolOp):
            parts = [mask(v) for v in node.values]
            out = parts[0]
            for p in parts[1:]:
                out = (out & p) if isinstance(node.op, ast.And) else (out | p)
            return out
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
            return ~mask(node.operand)
        if isinstance(node, ast.Compare):
            out = pd.Series(True, index=df.index)
            left = value(node.left)
            for op, comp in zip(node.ops, node.comparators, strict=True):
                right = value(comp)
                out &= compare(left, op, right)
                left = right
            return out
        if isinstance(node, ast.Name):
            return value(node).fillna(False).astype(bool)
        raise QueryError(f"not a condition: {ast.unparse(node)}")

    return mask(tree).reindex(df.index).fillna(False).astype(bool)


def _coerce(a, b):
    """Compare numbers numerically when a text column holds numbers."""
    def num(x):
        if isinstance(x, pd.Series) and not pd.api.types.is_numeric_dtype(x):
            present = x.notna() & (x.astype(str) != "")
            n = pd.to_numeric(x.where(present), errors="coerce")
            if n.notna().sum() == present.sum():
                return n
        return x
    if isinstance(b, (int, float)) and not isinstance(b, bool):
        return num(a), b
    if isinstance(a, (int, float)) and not isinstance(a, bool):
        return a, num(b)
    return a, b
