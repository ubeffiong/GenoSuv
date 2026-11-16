"""`genosuv amrfinder-summary`: AMRFinderPlus output from a run, pooled into tables a page may show.

AMRFinderPlus itself is run by the pipeline (or by hand) once per assembled sample; this reads what it wrote
and pools it. The denominator is stated, not guessed: `--searched` names every sample the tool was actually
run on, so a sample with no assembly is absent from the search rather than counted as having no genes.

    genosuv amrfinder-summary 25_denovo/amrfinder/*.tsv --searched-file 25_denovo/assembled.txt --outdir 32_amrfinder
"""
from __future__ import annotations

import json
from pathlib import Path

OUTDIR = "32_amrfinder"


def _write_tsv(path: Path, columns: list, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c, "")) for c in columns) + "\n")
    tmp.replace(path)


def _sample_of(path: Path) -> str:
    """The sample id is the file name without its extensions: one file per sample is how the step runs it."""
    name = path.name
    for suffix in (".amrfinder.tsv", ".amrfinder.txt", ".tsv", ".txt"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def cmd_amrfinder_summary(a):
    from . import amrfinder, metadata

    rows, read_files, searched = [], [], []
    for path in a.reports:
        p = Path(path)
        if not p.is_file():
            print(f"WARNING: {p} was not found")
            continue
        sample = _sample_of(p)
        searched.append(sample)
        read_files.append(p.name)
        try:
            raw = metadata.read_tsv(p)
        except Exception as e:                                       # noqa: BLE001 - the file is the user's
            print(f"ERROR: {p.name} could not be read: {e}")
            return 1
        if not raw:
            continue                                                 # a sample with no hit was still searched
        for r in raw:
            r["sample"] = sample
        try:
            rows += amrfinder.read(raw)
        except ValueError as e:
            print(f"ERROR: {p.name}: {e}")
            return 1
    if a.searched_file:
        sf = Path(a.searched_file)
        if not sf.is_file():
            print(f"ERROR: --searched-file {sf} was not found; the denominator must be stated, not guessed")
            return 1
        named = [l.strip() for l in sf.read_text(encoding="utf-8-sig").splitlines() if l.strip()]
        missing = sorted(set(searched) - set(named))
        if missing:
            print(f"WARNING: {len(missing)} sample(s) have a report but are not in the searched list; they are added: "
                  + ", ".join(missing[:5]))
        searched = list(dict.fromkeys(named + searched))
    if not searched:
        print("ERROR: no AMRFinderPlus report could be read; nothing was written")
        return 1

    got = amrfinder.summarise(rows, searched, k=int(a.k), only_amr=not a.all_elements)
    outdir = Path(a.outdir or OUTDIR)
    _write_tsv(outdir / "amrfinder_elements.tsv",
               ["symbol", "class", "subtype", "name", "samples", "searched", "share", "complete", "partial",
                "median_identity", "methods"], got["elements"])
    _write_tsv(outdir / "amrfinder_classes.tsv", ["class", "samples", "searched", "share"], got["classes"])
    _write_tsv(outdir / "amrfinder_by_sample.tsv", ["sample", "elements"], got["by_sample"])
    status = {"version": 1, "k": got["k"], "searched": got["search"]["searched"],
              "files": sorted(read_files), "only_amr": not a.all_elements, **got["search"]}
    (outdir / "amrfinder_status.json").write_text(json.dumps(status, indent=1, sort_keys=True, default=str), encoding="utf-8")
    s = got["search"]
    print(f"{s['searched']} sample(s) searched; {s['elements_seen']} element(s) seen, {s['elements_shown']} shown, "
          f"{s['elements_withheld']} withheld below k={got['k']}")
    print("These are bacterial resistance elements in incidental sequence. A hit is a gene found in an assembly, "
          "not a statement about any organism's susceptibility or any person's infection.")
    return 0


def register(sp):
    s = sp.add_parser("amrfinder-summary",
                      help="pool AMRFinderPlus reports from a run into tables with a stated denominator (bacterial, incidental)")
    s.add_argument("reports", nargs="+", help="one AMRFinderPlus TSV per sample, named <sample>.amrfinder.tsv")
    s.add_argument("--searched-file", dest="searched_file", default=None,
                   help="a file listing every sample the tool was run on, one per line: the denominator")
    s.add_argument("--k", default=5, help="smallest sample count that may be shown (k-anonymity)")
    s.add_argument("--all-elements", dest="all_elements", action="store_true",
                   help="keep STRESS and VIRULENCE elements as well as AMR ones")
    s.add_argument("--outdir", default=OUTDIR)
    s.set_defaults(f=cmd_amrfinder_summary)
