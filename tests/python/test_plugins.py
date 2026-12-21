from __future__ import annotations

import importlib.metadata
from types import SimpleNamespace

import gbars
import pytest
from gbars import _plugins


def test_plugins_entry_points_dispatch(monkeypatch: pytest.MonkeyPatch) -> None:
    fake_eps = [
        SimpleNamespace(
            name="open.s3",
            value="fake_cloud:open_s3",
            load=lambda: lambda uri, **kw: f"opened:{uri}",
        ),
        SimpleNamespace(
            name="export.st26",
            value="fake_comp:export_st26",
            load=lambda: lambda rec: f"<ST26>{rec}</ST26>",
        ),
    ]
    monkeypatch.setattr(importlib.metadata, "entry_points", lambda group=None: fake_eps)

    listed = gbars.list_plugins()
    assert len(listed) == 2
    assert listed[0]["name"] == "open.s3"

    opened: object = gbars.open("s3://bucket/test.gbp")
    assert opened == "opened:s3://bucket/test.gbp"
    assert _plugins.export_record("REC1", "st26") == "<ST26>REC1</ST26>"

    with pytest.raises(ValueError, match="Unknown export format 'unknownfmt'"):
        _plugins.export_record("REC1", "unknownfmt")
