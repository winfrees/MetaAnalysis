"""`RestService`: the service interface over HTTP, against `metaatlas serve` (M7.0, D1).

Its methods are made from the same endpoint declarations as the server's routes, so a
view-model works unchanged on `LocalService(catalog)` or `RestService(url)`.

    svc = RestService("http://127.0.0.1:8765")
    svc.datasets(where='modality == "snrnaseq"')

Needs httpx (`pip install "metaatlas[server]"`). A `client` can be given instead of a URL
(e.g. FastAPI's TestClient, for contract tests without a socket).
"""
from __future__ import annotations

import inspect
import re
from typing import Any

from . import API_VERSION, ENDPOINTS, LocalService, ServiceError


class RestService:
    def __init__(self, url: str | None = None, client=None, timeout=120.0):
        if client is None:
            import httpx
            client = httpx.Client(base_url=url.rstrip("/"), timeout=timeout)
        self.client = client
        self.url = url
        info = self.info()
        if info.get("api") != API_VERSION:
            raise ServiceError(f"the server speaks API version {info.get('api')}, this client {API_VERSION}")

    def close(self):
        close = getattr(self.client, "close", None)
        if close:
            close()

    def _call(self, name, kwargs) -> Any:
        ep = ENDPOINTS[name]
        path = ep.path
        for key in re.findall(r"{(\w+)}", path):
            from urllib.parse import quote
            path = path.replace("{" + key + "}", quote(str(kwargs.pop(key)), safe=""))
        if ep.method == "GET":
            params = []
            for k, v in kwargs.items():
                if v is None:
                    continue
                for item in (v if isinstance(v, (list, tuple)) else [v]):
                    params.append((k, item))
            r = self.client.get(path, params=params)
        else:
            r = self.client.post(path, json=kwargs.get("body", {}))
        if r.status_code >= 400:
            try:
                detail = r.json().get("detail", r.text)
            except ValueError:
                detail = r.text
            raise ServiceError(str(detail), r.status_code)
        return r.json()

    def wait(self, job_id, timeout=None, poll=0.5) -> dict:
        import time
        t0 = time.monotonic()
        while True:
            j = self.job(job_id)
            if j["state"] != "running" or (timeout is not None and time.monotonic() - t0 > timeout):
                return j
            time.sleep(poll)


def _method(name):
    sig = inspect.signature(getattr(LocalService, name))

    def call(self, *args, **kwargs):
        bound = sig.bind(self, *args, **kwargs)
        bound.apply_defaults()
        kw = dict(bound.arguments)
        kw.pop("self")
        return self._call(name, kw)
    call.__name__ = name
    call.__signature__ = sig
    call.__doc__ = getattr(LocalService, name).__doc__
    return call


for _name in ENDPOINTS:
    setattr(RestService, _name, _method(_name))
