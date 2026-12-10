"""Generated docs must match the code that generates them."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def test_troubleshooting_current():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "gen_troubleshooting.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout


def test_topic_docs_exist_and_are_linked():
    setup = (ROOT / "docs" / "SETUP.md").read_text(encoding="utf-8")
    for f in ("SHARING.md", "REPRODUCIBILITY.md", "DRILL.md", "TROUBLESHOOTING.md", "NANOPORE_USAGE.md", "COMMANDS.md"):
        assert (ROOT / "docs" / f).is_file(), f
        assert f in setup, f"docs/SETUP.md does not link {f}"
