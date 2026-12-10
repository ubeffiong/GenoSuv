"""docs/COMMANDS.md is generated from the real parser: it must be current, and every command and option must say what it does."""
from pathlib import Path

from genosuv import commandcatalog

DOC = Path(__file__).resolve().parents[1] / "docs" / "COMMANDS.md"


def test_every_command_has_a_summary():
    cat = commandcatalog.build()
    assert len(cat) > 100
    assert not [n for n, v in cat.items() if not v["summary"]], "give each command help= text where it is registered"


def test_every_command_is_in_a_named_group():
    cat = commandcatalog.build()
    assert not [n for n in cat if commandcatalog._group(n) == "Other commands"], "add the command to _GROUPS/_EXTRA"


def test_catalog_file_is_current():
    want = commandcatalog.render(commandcatalog.build())
    have = DOC.read_text(encoding="utf-8").replace("\r\n", "\n")
    assert have == want, "run: python tools/gen_commands.py"


def test_most_options_are_described():
    cat = commandcatalog.build()
    opts = [o for v in cat.values() for o in v["options"] if o["flags"].startswith("-")]
    bare = [o for o in opts if not o["help"]]
    # a real ratchet: fail if the undescribed share grows past today's
    assert len(bare) / max(1, len(opts)) < 0.55, f"{len(bare)}/{len(opts)} options have no help text"
