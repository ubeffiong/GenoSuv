"""Tiled-amplicon primer schemes (ARTIC style): read a scheme folder, validate its primer BED, derive amplicon coordinates, optionally download a
named scheme version into a cache with SHA-256 recorded.

What was verified, and where (read 2026-12-10):

LEGACY repository  https://github.com/artic-network/primer-schemes  (README.md and schemes_manifest.json)
  * layout `<Virus>/V<version>/` (ZaireEbola/V1..V3, Nipah/V1, nCoV-2019/V1..V5.3.2; `SARS-CoV-2/` is an alias of `nCoV-2019/`);
  * files per version: `.primer.bed`, `.insert.bed`, `.reference.fasta`, `.tsv`. The BASE NAME is not uniform (ZaireEbola.primer.bed,
    NiV_6_Malaysia.primer.bed, SARS-CoV-2.primer.bed in V4+), so the manifest's URLs are used, never a guessed name;
  * `.primer.bed` is 0-based half-open, columns chrom, chromStart, chromEnd, name, primerPool (an INT), strand (+/-). Real V5.3.2 files have a
    7th column (the primer sequence) that the README does not list; it is accepted and checked as letters when present;
  * `schemes_manifest.json` carries `primer_sha256_checksums` / `reference_sha256_checksums` per version; fetched files are checked against them
    (the manifest's values were also reproduced on 2026-12-10 for ZaireEbola V3, nCoV-2019 V1, V3 and V5.3.2).
  * `.insert.bed` (expected amplicons, excluding primers): `chrom start end <amplicon number> <pool> +`; its start/end equal the end of the LEFT
    primer and the start of the RIGHT primer (checked on nCoV-2019 V3), which is how `amplicons()` derives them when no insert file is present.
CURRENT repository  https://github.com/quick-lab/primerschemes  (README.md; index.json; the ARTIC field-bioinformatics docs
  https://artic.readthedocs.io/en/latest/minion/ say `artic minion` fetches schemes from it)
  * layout `primerschemes/<schemename>/<ampliconsize>/<version>/` with `primer.bed`, `reference.fasta`, `info.json`;
  * index.json lists `primer_bed_url`, `reference_fasta_url` and MD5 values only (no SHA-256): fetched files are checked against the MD5 and a
    SHA-256 is computed and recorded by GenoSuv;
  * observed in the files (not from a spec page): first line `# artic-bed-version v3.0`, 7 columns, names like `<prefix>_<n>_LEFT_<k>`, integer pool.

NOT verified: the BED specification page named by that README (https://primerschemes.github.io/primerscheme-specs/ returned HTTP 404 on
2026-12-10), so pool names other than positive integers and the full v3.0 column rules are not encoded; the accepted-values rules below are what
the legacy README states plus what the files show. Nothing here runs a basecaller or a nanopore consensus tool.
"""
from __future__ import annotations

import hashlib
import json
import re
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

RETRIEVED = "2026-12-10"
LEGACY_MANIFEST_URL = "https://raw.githubusercontent.com/artic-network/primer-schemes/master/schemes_manifest.json"
QUICKLAB_INDEX_URL = "https://raw.githubusercontent.com/quick-lab/primerschemes/main/index.json"
ALLOWED_HOSTS = ("raw.githubusercontent.com", "github.com")
_NAME_RX = re.compile(r"^(?P<prefix>.+)_(?P<n>\d+)_(?P<side>LEFT|RIGHT)(?:_(?P<alt>alt\d*|\d+))?$")
_SEQ_RX = re.compile(r"^[ACGTUNRYSWKMBDHVacgtunryswkmbdhv]+$")


class SchemeError(ValueError):
    """The folder or BED is not a usable scheme; the message names the file, line and rule."""


@dataclass
class Primer:
    chrom: str
    start: int
    end: int
    name: str
    pool: int
    strand: str
    seq: str = ""
    number: int | None = None
    side: str = ""


@dataclass
class Scheme:
    name: str
    primers: list
    reference: Path | None = None
    bed: Path | None = None
    insert_bed: Path | None = None
    bed_version: str = ""
    problems: list = field(default_factory=list)       # non-fatal observations, e.g. names that do not follow <prefix>_<n>_LEFT/RIGHT

    def pools(self) -> list:
        return sorted({p.pool for p in self.primers})

    def primer_sites(self) -> list:
        """[(chrom, start0, end0)]: the shape `isnv.load_primer_bed` returns, for the existing primer filter."""
        return [(p.chrom, p.start, p.end) for p in self.primers]

    def contigs(self) -> list:
        return sorted({p.chrom for p in self.primers})


# ---------------------------------------------------------------- BED
def parse_bed(text: str, source: str = "primer.bed") -> tuple:
    """(primers, bed_version, problems). Raises SchemeError on the first malformed line."""
    primers, probs, version = [], [], ""
    for ln, raw in enumerate(text.splitlines(), 1):
        if not raw.strip():
            continue
        if raw.startswith("#"):
            m = re.match(r"#\s*artic-bed-version\s+(\S+)", raw)
            if m:
                version = m.group(1)
            continue
        if raw.startswith(("track", "browser")):
            continue
        f = raw.rstrip("\r\n").split("\t")
        where = f"{source} line {ln}"
        if len(f) not in (6, 7):
            raise SchemeError(f"{where}: expected 6 tab-separated columns (chrom, chromStart, chromEnd, name, primerPool, strand) or 7 with the primer "
                              f"sequence; found {len(f)}")
        try:
            start, end, pool = int(f[1]), int(f[2]), int(f[4])
        except ValueError:
            raise SchemeError(f"{where}: chromStart, chromEnd and primerPool must be integers (the scheme README: primerPool is an int)") from None
        if start < 0 or end <= start:
            raise SchemeError(f"{where}: need 0 <= chromStart < chromEnd (0-based, half-open); found {start}, {end}")
        if pool < 1:
            raise SchemeError(f"{where}: primerPool must be a positive integer; found {pool}")
        if f[5] not in ("+", "-"):
            raise SchemeError(f"{where}: strand must be '+' or '-'; found {f[5]!r}")
        if not f[0].strip() or not f[3].strip():
            raise SchemeError(f"{where}: chrom and name must not be empty")
        seq = f[6].strip() if len(f) == 7 else ""
        if seq and not _SEQ_RX.match(seq):
            raise SchemeError(f"{where}: the 7th column should be the primer sequence (letters only); found {seq[:20]!r}")
        m = _NAME_RX.match(f[3])
        pr = Primer(f[0], start, end, f[3], pool, f[5], seq, int(m["n"]) if m else None, m["side"] if m else "")
        if m:
            if (pr.side == "LEFT") != (pr.strand == "+"):
                raise SchemeError(f"{where}: {f[3]} is a {pr.side} primer but its strand is {pr.strand} (LEFT is +, RIGHT is -)")
        else:
            probs.append(f"{where}: name {f[3]!r} does not follow <prefix>_<n>_LEFT|RIGHT[_alt]; it is kept as a primer but not paired into an amplicon")
        primers.append(pr)
    if not primers:
        raise SchemeError(f"{source}: no primers")
    return primers, version, probs


def amplicons(scheme: Scheme) -> list:
    """Amplicon coordinates, one dict per amplicon number: `insert_start/insert_end` exclude the primers, `start/end` include them.

    Read from the folder's `.insert.bed` when there is one (the scheme's own list); otherwise derived: the insert runs from the largest LEFT
    primer end to the smallest RIGHT primer start (this reproduced nCoV-2019 V3's insert.bed for plain amplicons), the amplicon with primers from
    the smallest LEFT start to the largest RIGHT end. Amplicons lacking a LEFT or a RIGHT primer are reported in `scheme.problems`, not invented."""
    by: dict = {}
    for p in scheme.primers:
        if p.number is not None:
            by.setdefault((p.chrom, p.number), {"LEFT": [], "RIGHT": []})[p.side].append(p)
    out = []
    for (chrom, n), d in sorted(by.items()):
        if not d["LEFT"] or not d["RIGHT"]:
            scheme.problems.append(f"amplicon {n} on {chrom} has no {'LEFT' if not d['LEFT'] else 'RIGHT'} primer")
            continue
        ins_s, ins_e = max(p.end for p in d["LEFT"]), min(p.start for p in d["RIGHT"])
        if ins_e <= ins_s:
            scheme.problems.append(f"amplicon {n} on {chrom}: the primers overlap or touch (insert {ins_s}-{ins_e})")
        out.append({"chrom": chrom, "amplicon": n, "pool": d["LEFT"][0].pool, "start": min(p.start for p in d["LEFT"]), "end": max(p.end for p in d["RIGHT"]),
                    "insert_start": ins_s, "insert_end": ins_e})
    return out


def amplicon_stats(scheme: Scheme, depth: dict, min_depth: int = 20) -> list:
    """Mean depth over each amplicon's insert, and whether it falls under `min_depth` (a dropout). `depth` = {chrom: sequence of per-position
    depths, 0-based}. Positions outside the sequence count as 0."""
    rows = []
    for a in amplicons(scheme):
        d = depth.get(a["chrom"], ())
        vals = [d[i] if 0 <= i < len(d) else 0 for i in range(a["insert_start"], max(a["insert_start"], a["insert_end"]))]
        mean = sum(vals) / len(vals) if vals else 0.0
        rows.append(dict(a, mean_depth=round(mean, 2), dropout=mean < min_depth))
    return rows


# ---------------------------------------------------------------- folder
def load_scheme(folder) -> Scheme:
    """Read a scheme folder: legacy (`<name>.primer.bed` + `<name>.reference.fasta` [+ `<name>.insert.bed`]) or current
    (`primer.bed` + `reference.fasta` [+ `info.json`]). Raises SchemeError when the BED is missing, ambiguous or malformed."""
    d = Path(folder)
    if not d.is_dir():
        raise SchemeError(f"{d} is not a folder")
    beds = sorted(d.glob("*.primer.bed")) or sorted(d.glob("primer.bed"))
    if not beds:
        raise SchemeError(f"{d}: no primer.bed or <name>.primer.bed (the scheme layouts documented at github.com/artic-network/primer-schemes and github.com/quick-lab/primerschemes)")
    if len(beds) > 1:
        raise SchemeError(f"{d}: more than one primer BED ({', '.join(b.name for b in beds)}); pass the folder of one scheme")
    bed = beds[0]
    primers, version, probs = parse_bed(bed.read_text(encoding="utf-8"), bed.name)
    base = bed.name[: -len(".primer.bed")] if bed.name.endswith(".primer.bed") else ""
    ref = next((p for p in (d / f"{base}.reference.fasta", d / "reference.fasta") if p.is_file()), None)
    ins = next((p for p in (d / f"{base}.insert.bed", d / "insert.bed") if p.is_file()), None)
    sc = Scheme(name=base or d.name, primers=primers, reference=ref, bed=bed, insert_bed=ins, bed_version=version, problems=probs)
    if ref is None:
        sc.problems.append("no reference.fasta in the folder: the primer contig names cannot be checked against a reference")
    else:
        heads = {ln[1:].split()[0] for ln in ref.read_text(encoding="utf-8", errors="replace").splitlines() if ln.startswith(">") and ln[1:].strip()}
        missing = sorted(set(sc.contigs()) - heads)
        if missing:
            raise SchemeError(f"{bed.name}: contig(s) {', '.join(missing[:3])} are not in {ref.name} (its records: {', '.join(sorted(heads)[:3])})")
    return sc


# ---------------------------------------------------------------- download
def _sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _get(url: str, opener=None, timeout: int = 60) -> bytes:
    host = urllib.parse.urlparse(url).hostname or ""
    if not url.startswith("https://") or host not in ALLOWED_HOSTS:
        raise SchemeError(f"refusing to fetch {url}: only https://{' or https://'.join(ALLOWED_HOSTS)} (the official scheme repositories)")
    if opener:
        return opener(url)
    with urllib.request.urlopen(url, timeout=timeout) as r:      # noqa: S310 (host checked above)
        return r.read()


def fetch_scheme(name: str, version: str, cache_dir, *, source: str = "legacy", length: str | None = None, opener=None) -> Path:
    """Download one named scheme version into `<cache>/<source>/<name>/<version>[/<length>]/` and return that folder.

    source 'legacy' reads artic-network/primer-schemes' manifest (name = a manifest key or alias such as 'sars-cov-2', version such as '3') and
    verifies the manifest's SHA-256. source 'quick-lab' reads quick-lab/primerschemes' index.json (name, length such as '400', version such as 'v1.0.0')
    and verifies its MD5. Either way `scheme_provenance.json` records URL, SHA-256 and retrieval date for every file. `opener(url) -> bytes` is for tests."""
    if source not in ("legacy", "quick-lab"):
        raise SchemeError("source must be 'legacy' or 'quick-lab'")
    if source == "legacy":
        man = json.loads(_get(LEGACY_MANIFEST_URL, opener))
        key = next((k for k, v in man["schemes"].items() if name.lower() == k or name.lower() in v.get("aliases", [])), None)
        if key is None:
            raise SchemeError(f"scheme {name!r} is not in the manifest ({', '.join(man['schemes'])})")
        s = man["schemes"][key]
        if version not in s["primer_urls"]:
            raise SchemeError(f"{key} has versions {', '.join(s['primer_urls'])}; not {version!r}")
        files = {"primer.bed": (s["primer_urls"][version], s["primer_sha256_checksums"][version], "sha256"),
                 "reference.fasta": (s["reference_urls"][version], s["reference_sha256_checksums"][version], "sha256")}
        dest = Path(cache_dir) / "legacy" / key / version
    else:
        idx = json.loads(_get(QUICKLAB_INDEX_URL, opener))["primerschemes"]
        try:
            e = idx[name][str(length)][version]
        except KeyError:
            raise SchemeError(f"quick-lab has no scheme {name}/{length}/{version}; check index.json") from None
        files = {"primer.bed": (e["primer_bed_url"], e["primer_bed_md5"], "md5"), "reference.fasta": (e["reference_fasta_url"], e["reference_fasta_md5"], "md5")}
        dest = Path(cache_dir) / "quick-lab" / name / str(length) / version
    dest.mkdir(parents=True, exist_ok=True)
    prov = {"retrieved": RETRIEVED, "source": source, "files": {}}
    got = {}
    for fn, (url, want, kind) in files.items():
        data = _get(url, opener)
        have = _sha256(data) if kind == "sha256" else hashlib.md5(data).hexdigest()       # noqa: S324 (the index publishes MD5; a check, not security)
        if have != want:
            raise SchemeError(f"{fn} from {url}: {kind} {have} does not match the published {want}; nothing was kept")
        got[fn] = data
        prov["files"][fn] = {"url": url, "sha256": _sha256(data), f"published_{kind}": want}
    for fn, data in got.items():
        (dest / fn).write_bytes(data)
    (dest / "scheme_provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    return dest
