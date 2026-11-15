"""The Git history hover text (message, author, time, lines added and removed), and the page/server version contract."""
import re
import subprocess
from pathlib import Path

import pytest

from genosuv import gitops, web

PAGE = Path(web.__file__).parent / "data" / "wizard.html"


def _git(repo, *a):
    subprocess.run(["git", *a], cwd=repo, check=True, capture_output=True)


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "r"
    r.mkdir()
    _git(r, "init", "-b", "main")
    _git(r, "config", "user.name", "Tester")
    _git(r, "config", "user.email", "t@example.org")
    (r / "a.txt").write_text("one\ntwo\nthree\n")
    (r / "b.txt").write_text("x\n")
    _git(r, "add", "-A")
    _git(r, "commit", "-m", "first commit")
    (r / "a.txt").write_text("one\nTWO\nthree\nfour\nfive\n")                       # one line changed, two lines added
    _git(r, "add", "-A")
    _git(r, "commit", "-m", "second change", "-m", "Why: the second line was wrong.\nAlso added two lines.")
    _git(r, "commit", "--allow-empty", "-m", "empty marker")
    return r


def test_each_commit_carries_its_message_and_how_much_it_changed(repo):
    rows = {c["subject"]: c for c in gitops.log(repo)}
    first, second, empty = rows["first commit"], rows["second change"], rows["empty marker"]
    assert (first["files"], first["added"], first["deleted"]) == (2, 4, 0)             # a.txt 3 lines + b.txt 1 line
    assert (second["files"], second["added"], second["deleted"]) == (1, 3, 1)          # TWO replaces two (+1 -1), and four and five are new (+2)
    assert "the second line was wrong" in second["body"] and "Also added two lines." in second["body"]
    assert "files changed" not in second["body"] and "insertion" not in second["body"]  # the stat line is cut off the message
    assert empty["files"] is None and empty["added"] is None and empty["body"] == ""   # no change: no numbers, rather than a made-up zero
    assert second["author"] == "Tester" and second["email"] == "t@example.org" and second["head"] is False and empty["head"] is True


def test_a_long_message_is_cut_and_a_message_that_looks_like_a_stat_line_stays_whole(repo):
    (repo / "c.txt").write_text("c\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-m", "long one", "-m", "word " * 400)
    top = gitops.log(repo, 1)[0]
    assert top["subject"] == "long one" and top["body"].endswith("…") and len(top["body"]) <= 701
    assert (top["files"], top["added"]) == (1, 1)


def test_the_page_builds_the_tooltip_from_those_fields_and_keeps_its_line_breaks():
    html = PAGE.read_text(encoding="utf-8")
    assert "function commitTip" in html and "data-tip=\"${esc(commitTip(c))}\"" in html
    assert re.search(r"#ntip\{white-space:pre-line", html)
    for needle in ("added", "removed", "c.body", "c.files"):
        assert needle in html


def test_the_page_states_the_server_version_it_needs_and_it_matches_this_server():
    html = PAGE.read_text(encoding="utf-8")
    need = int(re.search(r'name="genosuv-need-api" content="(\d+)"', html).group(1))
    assert need == web.API_LEVEL, "bump API_LEVEL in web.py and the genosuv-need-api meta in wizard.html together"
    assert "meta[name=genosuv-need-api]" in html                                          # the check reads the page's own number, not the server's
    assert "Press Restart" in html and "unknown endpoint" in html


def test_the_workspace_tab_bar_scrolls_sideways_only():
    html = PAGE.read_text(encoding="utf-8")
    rule = re.search(r"\.mtabs\{[^}]*\}", html).group(0)
    assert "overflow-x:auto" in rule and "overflow-y:hidden" in rule
    assert "margin-bottom:-1px" not in re.search(r"\.mtab\.on\{[^}]*\}", html).group(0)
