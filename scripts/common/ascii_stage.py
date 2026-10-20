"""ASCII staging helper.

pyhmmer / HMMER (easel) use C file APIs that cannot open paths containing
non-ASCII characters on Windows. Our project lives under a Cyrillic directory
name, so every easel file operation is staged through an ASCII temp dir.

Any new code that touches HMMER files must go through these helpers.
"""
from __future__ import annotations

import pathlib
import shutil

STAGE = pathlib.Path(r"C:\Users\ivan0\AppData\Local\Temp\opencode\meor_pilot")
STAGE.mkdir(parents=True, exist_ok=True)


def stage(name: str) -> pathlib.Path:
    """Return an ASCII-safe scratch path with the given file name."""
    return STAGE / name


def to_stage(src: pathlib.Path, name: str | None = None) -> pathlib.Path:
    src = pathlib.Path(src)
    if src.parent == STAGE:
        return src
    dst = STAGE / (name or src.name)
    shutil.copyfile(src, dst)
    return dst


def from_stage(src: pathlib.Path, dst: pathlib.Path) -> pathlib.Path:
    src, dst = pathlib.Path(src), pathlib.Path(dst)
    if src == dst:
        return dst
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)
    return dst
