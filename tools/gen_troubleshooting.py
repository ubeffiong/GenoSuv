"""Write docs/TROUBLESHOOTING.md from genosuv.diagnose.RULES. `--check` fails if the file is out of date."""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from genosuv import diagnose  # noqa: E402

HEAD = ("# Troubleshooting\n\n`genosuv diagnose <run folder or log>` reads the newest logs and names the cause and next step. This page lists every "
        "cause it knows, in the order it checks them. It is generated from the rules in `genosuv/diagnose.py` by `tools/gen_troubleshooting.py`; "
        "a test fails when it is out of date. Run `genosuv support-bundle` to collect redacted logs when asking for help.\n\n")


def render() -> str:
    rows = []
    for i, _rx, cause, fix, cmd, dest in diagnose.RULES:
        r = f"### `{i}`\n\n**What it means:** {cause}\n\n**What to do:** {fix}\n\n"
        if cmd:
            r += f"**Command:** `{cmd}`" + (" (shown, never run for you)" if dest else "") + "\n"
        rows.append(r)
    return HEAD + "\n".join(rows)


if __name__ == "__main__":
    p = ROOT / "docs" / "TROUBLESHOOTING.md"
    t = render()
    if "--check" in sys.argv:
        ok = p.is_file() and p.read_text(encoding="utf-8").replace("\r\n", "\n") == t
        print("TROUBLESHOOTING.md is current" if ok else "TROUBLESHOOTING.md is out of date")
        sys.exit(0 if ok else 1)
    p.write_text(t, encoding="utf-8", newline="\n")
    print("wrote", p)
