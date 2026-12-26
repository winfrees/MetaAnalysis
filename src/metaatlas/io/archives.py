"""Datasets that arrive as one .zip file, such as every KPMP matrix and Xenium bundle.

A reader opens them in place: only the members it asks for are unpacked, to a temporary folder
that is removed afterwards. A Xenium bundle of several GB, mostly images, then costs a few MB."""
from __future__ import annotations

import tempfile
import zipfile
from collections.abc import Callable
from contextlib import contextmanager
from pathlib import Path, PurePosixPath

from . import AdapterError


def members(path, strict=False) -> list[str]:
    """The files in a .zip, without the folders and macOS's own entries. Empty if it is not a .zip.
    A damaged .zip is empty too, or an error when `strict`."""
    path = Path(path)
    if path.suffix.lower() != ".zip" or not path.is_file():
        return []
    try:
        with zipfile.ZipFile(path) as z:
            return [n for n in z.namelist() if not n.endswith("/") and not n.startswith("__MACOSX/")]
    except zipfile.BadZipFile as e:
        if strict:
            raise AdapterError(f"{path.name}: the .zip is damaged or incomplete ({e})") from e
        return []


@contextmanager
def unpacked(path, wanted: Callable[[str], bool]):
    """The members of a .zip for which `wanted(name)` is true, in a temporary folder named after
    the .zip (so that messages name it). A path that is not a .zip is given back as it is."""
    path = Path(path)
    if path.suffix.lower() != ".zip" or not path.is_file():
        yield path
        return
    with tempfile.TemporaryDirectory(prefix="metaatlas-") as tmp:
        folder = Path(tmp) / path.stem
        folder.mkdir()
        names = members(path, strict=True)
        try:
            with zipfile.ZipFile(path) as z:
                for name in filter(wanted, names):
                    z.extract(name, folder)          # drops "..", drive letters and leading slashes
        except zipfile.BadZipFile as e:              # a member's checksum is wrong
            raise AdapterError(f"{path.name}: the .zip is damaged or incomplete ({e})") from e
        yield folder


def folder_of(names, filename) -> str | None:
    """The folder within a .zip that holds `filename` (the outermost), "" for its top."""
    found = sorted((PurePosixPath(n).parent for n in names if PurePosixPath(n).name == filename),
                   key=lambda p: len(p.parts))
    return None if not found else "" if str(found[0]) == "." else found[0].as_posix()
