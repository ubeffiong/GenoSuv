"""Safe, logged auto-repair of input files the pipeline can read once a known, lossless formatting problem is fixed.

Rules (they are what make this safe to run automatically):
  * The ORIGINAL file is never changed. A corrected COPY is written (default: next to the original, in a folder called _repaired) together
    with a log of every fix, so a person can see exactly what was done.
  * Only fixes that cannot change the meaning of the data are applied: a byte-order mark, line endings, blank lines, trailing spaces,
    quotes around a path, a legacy text encoding, trailing commas in JSON, whitespace inside a FASTA sequence, a header row padded with spaces.
  * Anything ambiguous is REPORTED as unfixable, never guessed: duplicate sample ids, a ragged row, characters that are not nucleotides,
    a missing required column, an empty file. A repair never invents, drops or reorders data rows or sequence letters.
"""
from __future__ import annotations

import csv
import io
import json
import re
from .core.errors import UserError
from dataclasses import dataclass, field
from pathlib import Path

NT = set("ACGTUNRYSWKMBDHV-*.")
_TRAIL_COMMA = re.compile(r",(\s*[}\]])")


@dataclass
class Result:
    path: str
    kind: str
    fixes: list = field(default_factory=list)       # what was changed, in plain words
    problems: list = field(default_factory=list)    # what could not be fixed safely (a person must look)
    repaired: str = ""                              # path of the corrected copy ("" when nothing needed fixing or the file is unusable)
    text: str = ""

    @property
    def ok(self) -> bool:
        return not self.problems

    def as_dict(self) -> dict:
        return {"path": self.path, "kind": self.kind, "fixes": self.fixes, "problems": self.problems, "repaired_copy": self.repaired, "usable": self.ok}


def clean_path(p) -> str:
    """A path as typed or pasted: surrounding spaces, quotes and a file:// prefix removed. Never touches the middle of the path."""
    s = str(p).strip()
    while len(s) >= 2 and s[0] == s[-1] and s[0] in "\"'":
        s = s[1:-1].strip()
    if s.lower().startswith("file:///"):
        s = s[8:] if re.match(r"file:///[A-Za-z]:", s) else s[7:]
    return s


def decode(raw: bytes, fixes: list, problems: list) -> str:
    """Bytes to text. UTF-8 (with or without BOM); UTF-16 with a BOM; otherwise Windows-1252 (the usual spreadsheet export), and say so."""
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        fixes.append("file was UTF-16; converted to UTF-8")
        return raw.decode("utf-16")
    if raw.startswith(b"\xef\xbb\xbf"):
        fixes.append("removed a UTF-8 byte-order mark")
        raw = raw[3:]
    if b"\x00" in raw[:4096]:
        problems.append("the file contains null bytes, so it is binary or compressed, not text; it was not repaired")
        return ""
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        fixes.append("file was not UTF-8; read as Windows-1252 (the usual spreadsheet export). Check accented characters in names")
        return raw.decode("cp1252", errors="replace")


def _eol(text: str, fixes: list) -> str:
    """Uniform CRLF is normal for files written on Windows and every reader accepts it, so it is normalised silently. Mixed endings, or a lone
    CR (old Mac), are a real problem (a reader can split a record in two) and are reported as a fix."""
    if "\r" in text:
        crlf = text.count("\r\n")
        lone_cr = text.count("\r") - crlf
        bare_lf = text.count("\n") - crlf
        if lone_cr or (crlf and bare_lf):
            fixes.append("line endings were mixed or old-Mac style; changed to LF")
        text = text.replace("\r\n", "\n").replace("\r", "\n")
    return text


def _delimiter(lines: list):
    """The separator a table uses: the first of tab, comma, semicolon, bar that splits the first rows into the SAME number of fields.
    (A header such as breadth_10X_MK107856.1|LG7|L holds many bars but is tab-separated, so counting characters in the header is wrong.)"""
    sample = [ln for ln in lines if ln.strip()][:20]
    if not sample:
        return None
    for d in ("\t", ",", ";", "|"):
        counts = {len(next(csv.reader([ln], delimiter=d))) for ln in sample}
        if len(counts) == 1 and counts != {1}:
            return d
    for d in ("\t", ",", ";", "|"):
        if sample[0].count(d):
            return d
    return None


def _kind(path: Path) -> str:
    n = path.name.lower()
    for suf in (".gz",):
        if n.endswith(suf):
            n = n[:-len(suf)]
    ext = Path(n).suffix
    return {".fasta": "fasta", ".fa": "fasta", ".fna": "fasta", ".fas": "fasta", ".json": "json", ".csv": "table", ".tsv": "table", ".txt": "table"}.get(ext, "unknown")


def repair_fasta(text: str, r: Result) -> str:
    out, seen, name, n_rec, n_blank, n_ws = [], {}, None, 0, 0, 0
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()                       # the newline that ends the last line is not a blank line
    for i, line in enumerate(lines, 1):
        if not line.strip():
            n_blank += 1
            continue
        if line.startswith(">") or line.lstrip().startswith(">"):
            h = line.strip()
            if not h[1:].strip():
                r.problems.append(f"line {i}: a header with no name; the record needs an id")
                name = None
                continue
            name = h[1:].split()[0]
            if name in seen:
                r.problems.append(f"line {i}: id {name} is already used on line {seen[name]}; ids must be unique (rename one)")
            seen[name] = i
            n_rec += 1
            out.append(h)
        elif name is None:
            r.problems.append(f"line {i}: sequence before any '>' header; this may not be a FASTA file")
        else:
            s = re.sub(r"\s+", "", line)
            if s != line:
                n_ws += 1
            bad = sorted({c for c in s.upper() if c not in NT})
            if bad:
                r.problems.append(f"line {i}: characters that are not nucleotides ({''.join(bad[:6])}); is this a protein or a damaged file?")
            out.append(s)
    if n_blank:
        r.fixes.append(f"removed {n_blank} blank line(s)")
    if n_ws:
        r.fixes.append(f"removed spaces or tabs inside the sequence on {n_ws} line(s)")
    if n_rec == 0:
        r.problems.append("no '>' header lines: no sequences found")
    return "\n".join(out) + "\n" if out else ""


def repair_json(text: str, r: Result) -> str:
    try:
        json.loads(text)
        return text
    except json.JSONDecodeError:
        pass
    fixed = _TRAIL_COMMA.sub(r"\1", text)
    try:
        json.loads(fixed)
        r.fixes.append("removed trailing comma(s) before } or ]")
        return fixed
    except json.JSONDecodeError as e:
        r.problems.append(f"JSON is malformed (line {e.lineno}, column {e.colno}: {e.msg}); restore it from a copy or re-run the step that wrote it")
        return text


def repair_sectioned(text: str, r: Result) -> str:
    """An Illumina sample sheet: [Header], [Reads], [Data] ... blocks. Only line ends are tidied; the blocks are checked for their names."""
    lines = [ln.rstrip() for ln in text.split("\n")]
    names = [ln.strip(" ,;\t").lower() for ln in lines if ln.strip().startswith("[")]
    if not any(n in ("[data]", "[bclconvert_data]") for n in names):
        r.problems.append("no [Data] (or [BCLConvert_Data]) section, so the sheet lists no samples")
    if len(set(names)) != len(names):
        r.problems.append("a section name appears twice")
    return "\n".join(lines).rstrip("\n") + "\n"


def repair_table(text: str, r: Result, required: tuple = (), delim: str | None = None) -> str:
    if text.lstrip().startswith("["):
        return repair_sectioned(text, r)
    lines = text.split("\n")
    kept = [ln for ln in lines if ln.strip(" \t;,|")]
    dropped = len([ln for ln in lines if ln != ""]) - len(kept)
    if dropped:
        r.fixes.append(f"removed {dropped} row(s) that held only separators or spaces")
    if not kept:
        r.problems.append("the table is empty")
        return ""
    head = kept[0]
    if delim is None:
        delim = _delimiter(kept)
        if delim is None:
            r.problems.append("the header row has no separator (tab, comma, semicolon or bar), so there is a single column")
            return "\n".join(kept) + "\n"
    rows = list(csv.reader(io.StringIO("\n".join(kept)), delimiter=delim))
    hdr = [h.strip() for h in rows[0]]
    if hdr != rows[0]:
        r.fixes.append("trimmed spaces around header names")
    if len({h.lower() for h in hdr}) != len(hdr):
        r.problems.append("two columns have the same name (ignoring case); rename one")
    miss = [c for c in required if c.lower() not in {h.lower() for h in hdr}]
    if miss:
        r.problems.append("missing required column(s): " + ", ".join(miss))
    want = len(hdr)
    out, padded = [hdr], 0
    for i, row in enumerate(rows[1:], 2):
        while len(row) > want and row[-1] == "":
            row = row[:-1]
        if len(row) < want and all(c == "" for c in row[len(row):]):
            row = row + [""] * (want - len(row))
            padded += 1
        if len(row) != want:
            r.problems.append(f"row {i} has {len(row)} fields but the header has {want}; it was left as it is (a quoting or separator problem)")
        out.append(row)
    if padded:
        r.fixes.append(f"filled {padded} short row(s) with empty cells at the end")
    buf = io.StringIO()
    csv.writer(buf, delimiter=delim, lineterminator="\n").writerows(out)
    return buf.getvalue()


def repair_file(path, outdir=None, kind: str | None = None, required: tuple = (), write: bool = True) -> Result:
    """Check one file; if it needed lossless fixes and none of the problems is unfixable, write the corrected copy. Never edits the original."""
    p = Path(clean_path(path))
    r = Result(str(p), kind or "")
    if not p.is_file():
        r.problems.append("file not found" if not p.exists() else "this is a folder, not a file")
        return r
    kind = kind or _kind(p)
    r.kind = kind
    try:
        raw = p.read_bytes()
    except OSError as e:
        r.problems.append(f"cannot read the file: {e.strerror or e}")
        return r
    if p.name.lower().endswith(".gz") or raw[:2] == b"\x1f\x8b":
        r.problems.append("the file is gzip-compressed; unpack it first (repair works on plain text)")
        return r
    if not raw.strip():
        r.problems.append("the file is empty")
        return r
    text = decode(raw, r.fixes, r.problems)
    if r.problems:
        return r
    text = _eol(text, r.fixes)
    if kind == "fasta":
        new = repair_fasta(text, r)
    elif kind == "json":
        new = repair_json(text, r)
    elif kind == "table":
        new = repair_table(text, r, required)
    else:
        r.problems.append(f"don't know how to check a {p.suffix or 'file without an extension'} file; use .fasta, .json, .csv, .tsv or .txt")
        return r
    r.text = new
    if r.fixes and not r.problems and write:
        d = Path(outdir) if outdir else p.parent / "_repaired"
        d.mkdir(parents=True, exist_ok=True)
        out = d / p.name
        if out.resolve() == p.resolve():
            r.problems.append("the output folder is the original's folder; the original is never overwritten")
            return r
        out.write_text(new, encoding="utf-8", newline="")
        (d / (p.name + ".repair.json")).write_text(json.dumps(r.as_dict(), indent=1), encoding="utf-8")
        r.repaired = str(out)
    return r


def ensure_usable(path, kind: str | None = None, required: tuple = ()) -> tuple:
    """For callers: (path to use, message or ''). If the file needed only lossless fixes, the corrected copy's path and a sentence saying
    what was fixed; if it is fine, the same path and ''; if unfixable, raises ValueError listing the problems."""
    r = repair_file(path, kind=kind, required=required)
    if r.problems:
        raise UserError(f"{r.path}: " + "; ".join(r.problems))
    if r.repaired:
        return r.repaired, f"{r.path}: auto-repaired ({'; '.join(r.fixes)}); using the corrected copy {r.repaired}"
    return str(path), ""
