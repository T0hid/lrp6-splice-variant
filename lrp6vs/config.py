"""Load config.yaml and give every step the same paths and settings."""

from __future__ import annotations

from pathlib import Path

import yaml


class Config(dict):
    """A dict with helpers for the project folders."""

    def __init__(self, data: dict, root: Path):
        super().__init__(data)
        self.root = Path(root).resolve()

    def path(self, key: str) -> Path:
        """Folder from the `paths` section, created if missing."""
        p = (self.root / self["paths"][key]).resolve()
        p.mkdir(parents=True, exist_ok=True)
        return p

    def raw(self, *parts: str) -> Path:
        return self.path("raw").joinpath(*parts)

    def processed(self, *parts: str) -> Path:
        return self.path("processed").joinpath(*parts)

    def results(self, *parts: str) -> Path:
        return self.path("results").joinpath(*parts)

    def inputs(self, *parts: str) -> Path:
        return self.path("inputs").joinpath(*parts)


def load_config(path: str | Path) -> Config:
    path = Path(path).resolve()
    with open(path, encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    return Config(data, path.parent)
