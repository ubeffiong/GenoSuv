"""Build a dashboard from the synthetic fixture run, for the browser check in CI:

    python tools/ci_dashboard.py OUTDIR      # writes OUTDIR/dashboard.html, prints its path

then:  EDGE=$(which chromium) node tools/check_dashboard.js OUTDIR/dashboard.html OUTDIR/shot
"""
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT), str(ROOT / "tests")]

import dashrun                       # noqa: E402
from genosuv import dashboard        # noqa: E402


def main(out: str) -> int:
    out_dir = Path(out)
    out_dir.mkdir(parents=True, exist_ok=True)
    fx = dashrun.make_results(Path(tempfile.mkdtemp()))
    dashboard.write(fx["results"], str(out_dir / "dashboard.html"), kind="lineage")
    print(out_dir / "dashboard.html")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "ci_out"))
