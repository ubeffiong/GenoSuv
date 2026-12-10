"""A NaN in one dashboard panel must become null, not stop the page (found in a real run: the Mantel r was NaN when no sample had a date)."""
import json

from genosuv import dashboard


def test_nan_and_infinity_become_none_everywhere():
    got = dashboard._finite({"a": float("nan"), "b": [1.5, float("inf"), {"c": float("-inf")}], "d": (float("nan"), "x"), "e": 2})
    assert got == {"a": None, "b": [1.5, None, {"c": None}], "d": [None, "x"], "e": 2}
    json.dumps(got, allow_nan=False)           # what the page writer does: must not raise


def test_page_writer_survives_a_nan_in_a_panel(tmp_path, monkeypatch):
    from genosuv.dashboard import interp
    monkeypatch.setattr(interp, "compact", lambda p: p)
    html = dashboard._page({"packs": [{"id": "x", "panels": {"mantel": {"r": float("nan")}}}]}, [])
    assert '"r":null' in html
