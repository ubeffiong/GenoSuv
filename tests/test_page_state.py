"""The view is in the address, every table leaves in one file, and the page stays small enough to open.

Three promises the dashboard makes outside of any single panel:

1. **A link reproduces a view.** The pack, the tab and whatever options a panel registered all live in the
   address, so a colleague opening the link sees what the sender saw.
2. **Everything pooled on a page can be taken away in one file.** Not panel by panel: one CSV, each block
   headed by the panel it came from. It carries exactly the tables the page shows, nothing more.
3. **The file opens on an ordinary laptop.** The page is offline and self-contained, so its size is measured
   rather than assumed, and the measurement says which pack is heaviest when it grows.

The first two are checked by running the shipped script itself in Node, against a stub of the few browser
objects it touches at load time. If Node is not on the machine those two are skipped; the budget is not.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import dashboard                                            # noqa: E402

CORE = Path(dashboard.DATA) / "core.js"
NODE = shutil.which("node")
needs_node = pytest.mark.skipif(NODE is None, reason="node is not installed")

STUB = """
globalThis.window = globalThis;
globalThis.location = {hash: ''};
globalThis.history = {replaceState(_a, _b, url){ globalThis.location.hash = String(url); }};
globalThis.addEventListener = () => {};
globalThis.document = {documentElement: {}, addEventListener(){}, createElement(){return {style:{}, setAttribute(){}, appendChild(){}};}};
"""


def run_js(body: str, tmp_path: Path):
    """Load the shipped core.js in Node, run a snippet against it, and bring back what it printed as JSON.

    The script goes to a file rather than to `node -e`: core.js on its own is past the command-line limit.
    Everything inside core.js lives in a closure, so a snippet reaches its helpers through `GS`, exactly as a
    pack script would.
    """
    script = tmp_path / "run.mjs"
    script.write_text(STUB + CORE.read_text(encoding="utf-8") + "\n" + textwrap.dedent(body), encoding="utf-8")
    out = subprocess.run([NODE, str(script)], capture_output=True, text=True, timeout=60)
    assert out.returncode == 0, out.stderr[-2000:]
    return json.loads(out.stdout.strip().splitlines()[-1])


@needs_node
def test_a_panel_option_travels_in_the_address_and_comes_back(tmp_path):
    got = run_js("""
      GS.hashSet = GS.hashSet || (() => {});
      GS.option('amr.marker', 'SYN-1');
      GS.option('amr.view', 'rescaled');
      const before = Object.assign({}, GS.options);
      GS.option('amr.view', null);                       // clearing drops it rather than storing an empty value
      console.log(JSON.stringify({before, after: GS.options, read: GS.option('amr.marker')}));
    """, tmp_path)
    assert got["before"] == {"amr.marker": "SYN-1", "amr.view": "rescaled"}
    assert got["after"] == {"amr.marker": "SYN-1"}
    assert got["read"] == "SYN-1"


@needs_node
def test_pinning_a_marker_puts_it_in_the_address_and_clearing_it_takes_it_out(tmp_path):
    """A pinned marker changes what every AMR panel shows, so a link must bring that view back."""
    got = run_js("""
      GS.option('x', null);
      GS.emit('amr_marker', 'SYN-1');
      const pinned = Object.assign({}, GS.options);
      GS.emit('tree-sample-select', 'SAMPLE-1');       // chatter between panels is not a view, and stays out
      const after_chatter = Object.assign({}, GS.options);
      GS.emit('amr_marker', null);                     // unpinning leaves no trace in the link
      console.log(JSON.stringify({pinned, after_chatter, cleared: GS.options}));
    """, tmp_path)
    assert got["pinned"] == {"amr_marker": "SYN-1"}
    assert got["after_chatter"] == {"amr_marker": "SYN-1"}
    assert got["cleared"] == {}


@needs_node
def test_one_csv_carries_every_table_on_the_page_and_nothing_else(tmp_path):
    got = run_js("""
      GS.data = {meta: {generated: '2026-01-01 00:00'}};
      GS.packs = {demo: {id: 'demo', tabs: [
        {id: 't1', title: 'First', panels: [{id: 'p1'}, {id: 'empty'}]},
        {id: 't2', title: 'Second', panels: [{id: 'p2'}]}]}};
      const pack = {id: 'demo', title: 'Demo', panels: {
        p1: {title: 'Counts', question: 'How many?\\nAcross lines.', table: {columns: ['place', 'n'], rows: [['Kano', 12], ['Lagos, north', 9]]}},
        empty: {title: 'Nothing', table: {columns: ['a'], rows: []}},
        p2: {title: 'Shares', table: {columns: ['group', 'share'], rows: [['A', 0.5]]}}}};
      const text = GS.draw.csvBundle(pack);
      console.log(JSON.stringify({text, none: GS.draw.csvBundle({id: 'demo', title: 'Demo', panels: {}})}));
    """, tmp_path)
    text = got["text"]
    assert "Counts" in text and "Shares" in text
    assert "Nothing" not in text                                      # a panel with no rows contributes no block
    assert '"Lagos, north"' in text                                   # a comma inside a cell is quoted, not split
    assert "How many? Across lines." in text                          # the question is one comment line, not two
    assert text.count("place,n") == 1 and text.count("group,share") == 1
    assert "generated 2026-01-01 00:00" in text
    assert got["none"] is None                                        # a page with no pooled table exports nothing


@needs_node
def test_a_long_table_is_drawn_a_page_at_a_time_but_exports_whole(tmp_path):
    """Paging is about layout, not about what the reader may have: the CSV still holds every row."""
    got = run_js("""
      const rows = []; for (let i = 0; i < 250; i++) rows.push(['row' + i, i]);
      const t = {columns: ['label', 'n'], rows};
      console.log(JSON.stringify({lines: GS.draw.csvText(t).trim().split(/\\r\\n/).length}));
    """, tmp_path)
    assert got["lines"] == 251                                        # 250 rows and one heading


def test_the_page_size_is_measured_and_adds_up(tmp_path):
    import dashrun
    fx = dashrun.make_results(tmp_path)
    out = tmp_path / "dashboard.html"
    summary = dashboard.write(fx["results"], out=out, kind="lineage", generated="2026-01-01 00:00")
    size = summary["size"]
    assert size["total"] == out.stat().st_size
    # The three parts are the page: markup and style, the script, and the embedded data. Allow for the
    # template's own scaffolding around them rather than demanding an exact sum.
    parts = size["markup"] + size["script"] + size["data"]
    assert parts <= size["total"] + 4096
    assert size["total"] <= parts + 4096
    assert sum(size["per_pack"].values()) <= size["data"]
    assert size["budget"] == dashboard.BUDGET_BYTES
    assert size["over_budget"] is False
    assert list(size["per_pack"]) == sorted(size["per_pack"], key=lambda k: -size["per_pack"][k])


def test_the_budget_is_reported_rather_than_enforced(tmp_path, capsys, monkeypatch):
    """Over budget is a warning on the way out, not a refusal: a page the user asked for is still written."""
    import dashrun
    fx = dashrun.make_results(tmp_path)
    monkeypatch.setattr(dashboard, "BUDGET_BYTES", 1024)
    out = tmp_path / "big.html"
    summary = dashboard.write(fx["results"], out=out, kind="lineage", generated="2026-01-01 00:00")
    assert out.is_file() and summary["size"]["over_budget"] is True
    printed = capsys.readouterr().out
    assert "over the" in printed and "budget" in printed
    assert summary["size"]["per_pack"]                                # the warning can name the heaviest pack
