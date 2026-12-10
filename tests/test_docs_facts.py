"""The README's checkable facts are generated from the code and cannot drift (G2)."""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import gen_facts  # noqa: E402


def test_readme_facts_match_the_code():
    assert gen_facts.main(["--check"]) == 0, "README.md disagrees with the code: run python tools/gen_facts.py --write"


def test_validation_block_names_every_profile_once():
    from genosuv import pathogens
    block = gen_facts.validation_block()
    for pid in pathogens.ids():
        assert block.count(pathogens.load(pid).name) >= 1, pid


def test_the_old_hand_typed_claims_are_gone():
    stale = [r"only lassa has been run on real data", r"~\s*290 fast tests", r"2,382 tests", r"only profile run on real data"]
    for f in [ROOT / "README.md", *(ROOT / "docs").glob("*.md"), ROOT / "genosuv" / "pathogens.py", ROOT / "genosuv" / "pipeline_steps.py"]:
        if f.name in ("gap_analysis.md", "research_plan.md"):          # these describe the old state on purpose, or are dated records
            continue
        t = f.read_text(encoding="utf-8", errors="replace").lower()
        for pat in stale:
            assert not re.search(pat, t), f"{f.name} still says {pat!r}"


def test_tests_phrase_rounds_down():
    assert gen_facts.tests_phrase(2483) == "over 2,400" and gen_facts.tests_phrase(99) == "over 0"
