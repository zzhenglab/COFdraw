"""Bind a packaged drawing library to the exact inputs used to calculate it."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


LIBRARY_SNAPSHOT = "cofdraw-library.json"
CATALOG = Path("framework-drawing/catalog/current.json")
REGISTRY = Path("framework-drawing/registry.json")
CRYSTAL_METADATA = (
    "crystal-models/manifest.json",
    "crystal-models/diamond/models.json",
    "crystal-models/linker-series.json",
    "crystal-models/aryl-substitutions.json",
)
WEB = Path(__file__).with_name("web")
LIBRARY_ASSETS = ("chemical-space.json", "chemical-screen.json", "cofdraw-reviewed-feeds.json")


def library_input_hash(data_root: Path) -> str:
    """Hash the live catalog, registered recipe bytes and ranking inputs."""
    root = data_root.resolve()

    def read(relative, *, required=True):
        path = (root / relative).resolve()
        if not path.is_relative_to(root):
            raise ValueError("Library dependency is outside the catalog directory")
        if not required and not path.is_file():
            return None
        return path.read_bytes()

    registry = read(REGISTRY)
    hashes = [hashlib.sha256(read(CATALOG)).hexdigest(), hashlib.sha256(registry).hexdigest()]
    for row in json.loads(registry)["recipes"]:
        hashes.append(hashlib.sha256(read(REGISTRY.parent / row["path"])).hexdigest())
    for relative in CRYSTAL_METADATA:
        content = read(relative, required=False)
        hashes.append(hashlib.sha256(content).hexdigest() if content is not None else None)
    for name in LIBRARY_ASSETS:
        with (WEB / name).open("rb") as stream:
            hashes.append(hashlib.file_digest(stream, "sha256").hexdigest())
    return hashlib.sha256(json.dumps(hashes).encode("utf-8")).hexdigest()


def load_library_snapshot(path: Path, data_root: Path) -> dict | None:
    """A missing snapshot or edited catalog uses the ordinary live library."""
    try:
        snapshot = json.loads(path.read_bytes())
        library = snapshot["library"]
        if isinstance(library, dict) and snapshot["input_sha256"] == library_input_hash(data_root):
            return library
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None
