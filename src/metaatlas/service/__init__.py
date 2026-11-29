"""The service interface (task M7.0, decision D1): everything the GUI asks of the atlas.

The GUI's view-models talk only to a `Service`. Two implementations give the same answers:

- `LocalService(catalog)`: in-process, for the desktop app on a store;
- `RestService(url)` (`metaatlas.service.rest`): the same methods over HTTP, against
  `metaatlas serve STORE` (`metaatlas.server`), for the desktop app pointed at a server
  (`metaatlas gui --server URL`) and, later, the web app.

Every method is declared once with `@endpoint`. Its HTTP method and path, the FastAPI
route, the REST client method and the contract test cases all come from that declaration,
so the in-process and REST paths cannot drift apart (requirement VV-GUI-04). Results are
JSON values: dicts, lists, strings, numbers, booleans and None (never NaN).
"""
from __future__ import annotations

import datetime
import inspect
import math
from dataclasses import dataclass
from typing import Any

import pandas as pd

API_VERSION = 1


@dataclass(frozen=True)
class Endpoint:
    name: str
    method: str          # GET or POST
    path: str            # e.g. /datasets/{dataset}
    section: str         # the GUI section that uses it
    summary: str


ENDPOINTS: dict[str, Endpoint] = {}


def endpoint(method: str, path: str, section: str):
    """Declare a service method as an endpoint of the API."""
    def wrap(fn):
        doc = (inspect.getdoc(fn) or "").split("\n")[0]
        ENDPOINTS[fn.__name__] = Endpoint(fn.__name__, method, path, section, doc)
        fn.__endpoint__ = ENDPOINTS[fn.__name__]
        return fn
    return wrap


def jsonable(x: Any) -> Any:
    """Plain JSON values: DataFrames as lists of records, NaN as None, numpy scalars as Python."""
    if isinstance(x, pd.DataFrame):
        return [jsonable(r) for r in x.to_dict(orient="records")]
    if isinstance(x, pd.Series):
        return jsonable(x.to_dict())
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set)):
        return [jsonable(v) for v in x]
    if hasattr(x, "item") and not isinstance(x, (str, bytes)):   # numpy scalar
        try:
            x = x.item()
        except (ValueError, AttributeError):
            pass
    if hasattr(x, "tolist") and not isinstance(x, (str, bytes)):  # numpy array
        return jsonable(x.tolist())
    if isinstance(x, (datetime.datetime, datetime.date)):
        return None if pd.isna(x) else x.isoformat()
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return None
    if x is pd.NaT or x is pd.NA:
        return None
    return x


class ServiceError(Exception):
    """A request the service cannot answer (unknown id, invalid spec …): status 400 or 404."""

    def __init__(self, message, status=400):
        super().__init__(message)
        self.status = status


from .local import LocalService  # noqa: E402

__all__ = ["API_VERSION", "ENDPOINTS", "Endpoint", "LocalService", "ServiceError", "endpoint", "jsonable"]
