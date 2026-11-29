"""The REST server (task M7.0/M7.13): the service interface over HTTP, for the desktop app
pointed at a server and, later, the web app (decision D1).

    metaatlas serve STORE [--host 127.0.0.1] [--port 8765]

Every `@endpoint` of `metaatlas.service.LocalService` becomes a route: GET parameters are
query parameters (lists repeat the key: `?cohort=A&cohort=B`), POST endpoints take a JSON
body. Errors are `{"detail": message}` with status 400 or 404. The OpenAPI schema is at
`/openapi.json`. Authentication, roles and the audit log are server mode (M8.2); this
server is meant for a single user on a trusted network.

Needs `pip install "metaatlas[server]"` (FastAPI, uvicorn).
"""
from __future__ import annotations

import inspect
from typing import Any

from .. import __version__
from ..service import ENDPOINTS, LocalService, ServiceError


def create_app(service: LocalService):
    from fastapi import Body, FastAPI, HTTPException, Query

    app = FastAPI(title="metaatlas", version=__version__,
                  description="The metaatlas service: atlas, cohorts, datasets, pipelines, experiments, "
                              "runs, results and integration.")

    def make(ep, method):
        sig = inspect.signature(method)
        params = []
        for name, p in sig.parameters.items():
            ann = p.annotation
            default = p.default
            if ep.method == "POST" and name == "body":
                params.append(p.replace(annotation=dict[str, Any], default=Body(default={})))
                continue
            is_list = "list[" in str(ann)
            if is_list:
                q = Query(default=None if default is inspect.Parameter.empty or default is None else default)
                params.append(p.replace(annotation=list[str] | None, default=q))
            elif "{" + name + "}" in ep.path:
                params.append(p.replace(annotation=str, default=inspect.Parameter.empty))
            else:
                params.append(p)

        def route(**kw):
            try:
                return method(**kw)
            except ServiceError as e:
                raise HTTPException(status_code=e.status, detail=str(e)) from e

        route.__signature__ = sig.replace(parameters=params, return_annotation=Any)
        route.__name__ = ep.name
        route.__doc__ = inspect.getdoc(method)
        return route

    # fixed paths before parameterised ones (e.g. /pipelines/diff before /pipelines/{ref})
    for ep in sorted(ENDPOINTS.values(), key=lambda e: (e.path.count("{"), e.path)):
        method = getattr(service, ep.name)
        app.add_api_route(ep.path, make(ep, method), methods=[ep.method], name=ep.name, summary=ep.summary,
                          tags=[ep.section])
    return app


def serve(store, host="127.0.0.1", port=8765, store_dir=None):
    import uvicorn
    service = LocalService.open(store, store_dir=store_dir)
    try:
        uvicorn.run(create_app(service), host=host, port=port, log_level="info")
    finally:
        service.close()
