"""`metaatlas gui`: the desktop application (task M7.1).

    metaatlas gui STORE [--store-dir DIR] [--release TAG]     on a store (in-process)
    metaatlas gui --server http://host:8765 [--release TAG]   on a metaatlas server (D1)
    metaatlas gui                                             the last store or server

The last store or server and the window's size are remembered (QSettings).
"""
from __future__ import annotations

import sys

SETTINGS = ("metaatlas", "metaatlas")


def make_service(store=None, server=None, store_dir=None):
    if server:
        from ..service.rest import RestService
        return RestService(server)
    from ..service import LocalService
    return LocalService.open(store, store_dir=store_dir)


def main(argv=None, exec_=True):
    import argparse
    p = argparse.ArgumentParser(prog="metaatlas gui", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("store", nargs="?", help="a store folder or database URL")
    p.add_argument("--server", help="a metaatlas server URL instead of a store")
    p.add_argument("--store-dir")
    p.add_argument("--release")
    a = p.parse_args(argv)
    from qtpy.QtCore import QSettings
    from qtpy.QtWidgets import QApplication, QMainWindow

    from .panel import MetaAtlasPanel
    app = QApplication.instance() or QApplication(sys.argv[:1])
    settings = QSettings(*SETTINGS)
    store, server = a.store, a.server
    if not store and not server:
        store = settings.value("store") or None
        server = settings.value("server") or None
        if not store and not server:
            p.error("give a store (or --server URL) the first time")
    service = make_service(store, server, a.store_dir)
    settings.setValue("store", store or "")
    settings.setValue("server", server or "")
    win = QMainWindow()
    win.setWindowTitle(f"metaatlas — {server or store}")
    panel = MetaAtlasPanel(service, a.release)
    win.setCentralWidget(panel)
    geom = settings.value("geometry")
    if geom is not None:
        win.restoreGeometry(geom)
    else:
        win.resize(1280, 860)
    app.aboutToQuit.connect(lambda: settings.setValue("geometry", win.saveGeometry()))
    win.show()
    if not exec_:
        return win
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
