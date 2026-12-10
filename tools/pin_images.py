#!/usr/bin/env python
"""Write containers/image-digests.json from the images Docker has right now (run it after a real build), or check it.

  python tools/pin_images.py            pin every image the workflow config names that Docker has
  python tools/pin_images.py --check    say whether the local images still match the pin file (exit 3 if not)

CI runs this after building the image and keeps the file as a build artefact. Nothing is pinned for an image Docker lacks.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from genosuv import images  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="compare instead of writing")
    ap.add_argument("--out", help=f"the file to write or check (default {images.DIGESTS})")
    a = ap.parse_args(argv)
    path = Path(a.out) if a.out else None
    if a.check:
        rows = images.check(path)
        if not rows:
            print("nothing is pinned (no digests file); run without --check after a real build")
            return 0
        for r in rows:
            print(f"{r['status']:10s} {r['image']}")
        return 0 if all(r["status"] == "ok" for r in rows) else 3
    res = images.pin(path=path)
    for n in res["written"]:
        print("pinned   ", n)
    for n in res["missing"]:
        print("not built", n, "(Docker does not have it; not pinned)")
    if not res["written"]:
        print("no image was found, so no file was written (is Docker running, and was the image built?)")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
