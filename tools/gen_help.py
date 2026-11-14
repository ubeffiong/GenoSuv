"""Build genosuv/data/help.json from help_src.json + the pipeline steps.

    python tools/gen_help.py            write help.json (fails on any problem)
    python tools/gen_help.py --check    fail if help.json is stale or invalid (used by tests)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from genosuv import helpdata  # noqa: E402


def main(argv):
    reg = helpdata.build()
    bad = helpdata.validate(reg)
    if bad:
        print("help registry problems:\n  " + "\n  ".join(bad))
        return 1
    text = helpdata.dumps(reg)
    if "--check" in argv:
        have = helpdata.OUT.read_text(encoding="utf-8") if helpdata.OUT.exists() else ""
        if have != text:
            print("genosuv/data/help.json is stale: run python tools/gen_help.py")
            return 1
        print(f"help.json is current ({len(reg['topics'])} topics)")
        return 0
    helpdata.OUT.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {helpdata.OUT} ({len(reg['topics'])} topics)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
