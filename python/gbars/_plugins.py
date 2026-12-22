from __future__ import annotations

from importlib import metadata
from typing import Any


def _iter_entry_points() -> list[metadata.EntryPoint]:
    eps = metadata.entry_points(group="gbars.plugins")
    return list(eps)


def list_plugins() -> list[dict[str, str]]:
    """Return metadata for all installed `gbars.plugins` entry points."""
    return [
        {
            "name": ep.name,
            "value": ep.value,
        }
        for ep in _iter_entry_points()
    ]


def open_uri(uri: str, **kwargs: Any) -> Any:
    """Dispatch a URI such as `s3://...` to a registered `gbars.plugins` opener."""
    scheme = uri.split("://", 1)[0].lower()
    for ep in _iter_entry_points():
        if ep.name == f"open.{scheme}" or ep.name == scheme:
            handler = ep.load()
            return handler(uri, **kwargs)
    raise ValueError(
        f"No gbars plugin installed for URI scheme '{scheme}://'. "
        "Install the corresponding addon package (e.g. gbars-cloud)."
    )


def export_record(record: Any, fmt: str) -> str:
    """Dispatch a custom export format to a registered `gbars.plugins` exporter."""
    key = fmt.lower()
    for ep in _iter_entry_points():
        if ep.name == f"export.{key}":
            handler = ep.load()
            return str(handler(record))
    raise ValueError(f"Unknown export format '{fmt}' and no gbars plugin registered for it.")
