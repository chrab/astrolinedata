"""Database backends."""

from __future__ import annotations

from ..config import Config
from .base import Backend, DatasetChoiceError, NotFoundError, UpdateInfo
from .exomol import ExomolBackend
from .hitran import HitranBackend

BACKENDS: dict[str, type[Backend]] = {
    "hitran": HitranBackend,
    "exomol": ExomolBackend,
}


def get_backend(database: str, config: Config) -> Backend:
    try:
        cls = BACKENDS[database.lower()]
    except KeyError:
        raise ValueError(f"unknown database {database!r}; available: {', '.join(BACKENDS)}") from None
    return cls(config)


__all__ = ["BACKENDS", "Backend", "DatasetChoiceError", "ExomolBackend", "HitranBackend", "NotFoundError", "UpdateInfo", "get_backend"]
