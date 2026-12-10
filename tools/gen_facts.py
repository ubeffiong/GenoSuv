"""Write the README's checkable facts from the code, and fail when they drift.

    python tools/gen_facts.py --write    rewrite the marked blocks in README.md
    python tools/gen_facts.py --check    exit 1 when a block differs (what tests/test_docs_facts.py runs)

Marked blocks:   <!-- facts:ledger --> ... <!-- /facts:ledger -->         per-analysis status from validation_ledger.json
                 <!-- facts:validation --> ... <!-- /facts:validation -->   which pathogens have been run on real reads, by tier
                 <!-- facts:tests -->over 2,400<!-- /facts:tests -->        the collected test count, rounded down to 100
Nothing between the markers is typed by hand. The validation tiers come from genosuv/validation.py (its records file and fixed criteria).
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
README = ROOT / "README.md"


def collected_tests() -> int:
    out = subprocess.run([sys.executable, "-B", "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider"], cwd=str(ROOT),
                         capture_output=True, text=True, encoding="utf-8", errors="replace").stdout
    m = re.search(r"(\d+)(?:/(\d+))? tests? collected", out)
    if not m:
        raise RuntimeError("could not read the test count from pytest --collect-only")
    return int(m.group(2) or m.group(1))        # "2481/2483 collected (2 deselected)": the 2nd number counts the slow ones too


def tests_phrase(n: int) -> str:
    return f"over {n // 100 * 100:,}"


def validation_block() -> str:
    from genosuv import pathogens, validation as V
    by: dict = {t: [] for t in V.TIERS}
    for pid in pathogens.ids():
        by[pathogens.load(pid).validation["tier"]].append(pathogens.load(pid).name)
    lines = ["How far each profile has been checked on real sequencing reads (computed from `genosuv/data/validation_records.json` by the fixed",
             "criteria in `genosuv/validation.py`; regenerate with `python tools/gen_facts.py --write`):", ""]
    for t in V.TIERS:
        if by[t]:
            lines.append(f"* **{V.LABELS[t]}** ({len(by[t])}): " + ", ".join(sorted(by[t], key=str.lower)))
    lines += ["", f"A profile counts as validated only when real reads gave a whole genome, lineage calls agreed with an external tool on at least "
              f"{V.MIN_LABELLED} samples ({V.MIN_AGREEMENT:.0%}), and a negative control stayed clean. **No profile has met all three yet.**"
              if not by["validated"] else
              f"A profile counts as validated only when real reads gave a whole genome, lineage calls agreed with an external tool on at least "
              f"{V.MIN_LABELLED} samples ({V.MIN_AGREEMENT:.0%}), and a negative control stayed clean."]
    return "\n".join(lines)


def ledger_block() -> str:
    from genosuv import validation as V
    return V.ledger_block()


def render(text: str, n_tests: int | None = None) -> str:
    text = re.sub(r"(<!-- facts:ledger -->\n).*?(\n<!-- /facts:ledger -->)", lambda m: m.group(1) + ledger_block() + m.group(2), text, flags=re.S)
    text = re.sub(r"(<!-- facts:validation -->\n).*?(\n<!-- /facts:validation -->)", lambda m: m.group(1) + validation_block() + m.group(2), text, flags=re.S)
    if n_tests is not None:
        text = re.sub(r"(<!-- facts:tests -->).*?(<!-- /facts:tests -->)", lambda m: m.group(1) + tests_phrase(n_tests) + m.group(2), text)
    return text


def main(argv=None) -> int:
    a = (argv if argv is not None else sys.argv[1:]) or ["--check"]
    old = README.read_bytes().decode("utf-8")
    nl = "\r\n" if "\r\n" in old else "\n"
    new = render(old.replace("\r\n", "\n"), collected_tests()).replace("\n", nl)
    if "--write" in a:
        if new != old:
            README.write_bytes(new.encode("utf-8"))
            print("README.md updated")
        return 0
    if new != old:
        print("README.md disagrees with the code; run: python tools/gen_facts.py --write")
        return 1
    print("README.md facts are current")
    return 0


if __name__ == "__main__":
    sys.exit(main())
