"""Build the standalone DAVT mock dashboards (docs/davt/mocks/*.html) from docs/davt/mocks/src.

Each page is one self-contained HTML file: CSS, world generator, shared library and page script are inlined,
and the real contract table names are injected so each page can show which tables it maps to.
Run:  python tools/build_davt_mocks.py          (write)   |   --check  (exit 1 if a file is stale)
"""
import json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "docs" / "davt" / "mocks" / "src"
OUT = ROOT / "docs" / "davt" / "mocks"
PAGE_LIST = [["index", "Home"], ["situation", "Situation"], ["where", "Where"], ["quality", "Quality"], ["clusters", "Clusters"],
             ["links", "Link quality"], ["clinical", "Outcomes"], ["countermeasures", "Countermeasures"], ["planning", "Sequencing plan"],
             ["casepairs", "Case pairs"], ["operations", "Operations"], ["methods", "Methods and limits"]]
# page id -> page script files it needs (casepairs shares the pair generator in clusters.js)
FILES = {"index": ["methods"], "methods": ["methods"], "casepairs": ["clusters", "planning"], "planning": ["planning", "clusters"]}
# contract tables a mock panel names before they exist (asks for DAVT's next schema); each is described in the panel's mapping row
PLANNED = ["GenomicTreeTips", "GenomicCladeSummary", "GenomicCoverageTrack"]


def build():
    from genosuv.davt import contract
    tabs = contract.TABLES.values() if isinstance(contract.TABLES, dict) else contract.TABLES
    cont = {t.name: {"tier": t.tier, "version": t.version} for t in tabs}
    css = (SRC / "base.css").read_text(encoding="utf-8")
    libs = "\n".join((SRC / f).read_text(encoding="utf-8") for f in ("world.js", "lib.js", "common.js", "genomic.js"))
    out = {}
    for pid, title in PAGE_LIST:
        names = FILES.get(pid, [pid])
        pages = "\n".join((SRC / "pages" / f"{n}.js").read_text(encoding="utf-8") for n in names)
        data = ("const CONTRACT=%s;const PLANNED=%s;const PAGE_LIST=%s;const SCHEMA_VERSION=%s;"
                % (json.dumps(cont), json.dumps(PLANNED), json.dumps(PAGE_LIST), json.dumps(contract.SCHEMA_VERSION)))
        html = ("<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">"
                "<title>DAVT mock: %s</title><style>\n%s\n</style></head><body>\n<script>\n%s\n%s\n%s\nboot(%s);\n</script></body></html>\n"
                % (title, css, data, libs, pages, json.dumps(pid)))
        out[OUT / f"{pid}.html"] = html
    return out


def main():
    out = build()
    stale = [p.name for p, h in out.items() if not p.exists() or p.read_text(encoding="utf-8") != h]
    if "--check" in sys.argv:
        if stale:
            print("stale:", ", ".join(stale)); sys.exit(1)
        print("up to date"); return
    for p, h in out.items():
        p.write_text(h, encoding="utf-8", newline="\n")
    print("wrote", len(out), "pages to", OUT)


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))
    main()
