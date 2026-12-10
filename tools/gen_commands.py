"""Build docs/COMMANDS.md from the real argument parser.

    python tools/gen_commands.py            write the file
    python tools/gen_commands.py --check    fail if it is stale (used by tests)
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from genosuv import commandcatalog  # noqa: E402

OUT = ROOT / "docs" / "COMMANDS.md"


def main(argv):
    text = commandcatalog.render(commandcatalog.build())
    if "--check" in argv:
        have = OUT.read_text(encoding="utf-8") if OUT.exists() else ""
        if have.replace("\r\n", "\n") != text:
            print("docs/COMMANDS.md is stale: run python tools/gen_commands.py")
            return 1
        print("docs/COMMANDS.md is current")
        return 0
    OUT.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
