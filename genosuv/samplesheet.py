"""Illumina v2 SampleSheet parsing, validation and repair."""
from __future__ import annotations

import copy
import csv
import io
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from itertools import combinations


@dataclass
class SampleSheet:
    sections: dict = field(default_factory=dict)
    order: list = field(default_factory=list)

    @classmethod
    def parse(cls, text: str) -> "SampleSheet":
        ss = cls()
        cur = None
        for row in csv.reader(io.StringIO(text.lstrip("﻿"))):
            if not row or not any(c.strip() for c in row):
                continue
            m = re.match(r"^\[(.+)\]$", row[0].strip())
            if m:
                cur = m.group(1)
                ss.sections[cur] = []
                ss.order.append(cur)
            elif cur is not None:
                ss.sections[cur].append([c.strip() for c in row])
        return ss

    @classmethod
    def read(cls, path) -> "SampleSheet":
        with open(path, encoding="utf-8-sig", newline="") as fh:
            return cls.parse(fh.read())

    def settings(self, section: str) -> dict:
        out = {}
        for r in self.sections.get(section, []):
            if len(r) >= 2 and r[0]:
                out[r[0]] = r[1]
        return out

    def table(self, section: str) -> list:
        rows = self.sections.get(section, [])
        if not rows:
            return []
        hdr = rows[0]
        out = []
        for r in rows[1:]:
            r = r + [""] * (len(hdr) - len(r))
            out.append({h: r[i] for i, h in enumerate(hdr) if h})
        return out

    def data_section(self) -> str:
        """Name of the sample table: v2 sheets use [BCLConvert_Data], v1 sheets (what a NextSeq 500
        writes natively, and what bcl2fastq reads) use [Data]."""
        for name in ("BCLConvert_Data", "Data"):
            if self.sections.get(name):
                return name
        return "BCLConvert_Data"

    def data_rows(self) -> list:
        """Sample rows with the column names normalised to the v2 spelling (Index, Index2), whichever
        format the sheet is in. v1 headers are 'index' / 'index2' (case varies)."""
        rows = self.table(self.data_section())
        alias = {"index": "Index", "index2": "Index2", "lane": "Lane", "sample_id": "Sample_ID"}
        out = []
        for r in rows:
            n = {}
            for k, v in r.items():
                n[alias.get(k.lower(), k)] = v
            out.append(n)
        return out

    def format(self) -> str:
        return "v2" if self.sections.get("BCLConvert_Data") else ("v1" if self.sections.get("Data") else "unknown")

    def to_text(self) -> str:
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        width = max([len(r) for rows in self.sections.values() for r in rows] + [5])
        for name in self.order:
            w.writerow([f"[{name}]"] + [""] * (width - 1))
            for r in self.sections[name]:
                w.writerow(r + [""] * (width - len(r)))
            w.writerow([""] * width)
        return buf.getvalue()


def read_run_info(path) -> dict:
    """Parse RunInfo.xml -> run id, instrument, flowcell, reads."""
    root = ET.parse(path).getroot()
    run = root.find("Run")
    reads = []
    for r in run.find("Reads").findall("Read"):
        reads.append({"number": int(r.get("Number")), "cycles": int(r.get("NumCycles")),
                      "indexed": r.get("IsIndexedRead") == "Y"})
    return {
        "run_id": run.get("Id"),
        "run_number": run.get("Number") or "",
        "flowcell": (run.findtext("Flowcell") or "").strip(),
        "instrument": (run.findtext("Instrument") or "").strip(),
        "reads": reads,
    }


_OC_TOKEN = re.compile(r"([YINU])(\d+)")


def parse_override_cycles(oc: str) -> list:
    """'Y145;I8N2;I8N2;Y145' -> [[('Y',145)], [('I',8),('N',2)], [('I',8),('N',2)], [('Y',145)]].

    One entry per read, in run order. Raises ValueError on anything that is not a well-formed
    OverrideCycles string, so a typo is an error and not a silently different layout."""
    reads = []
    for part in [p.strip().upper() for p in (oc or "").split(";")]:
        toks = _OC_TOKEN.findall(part)
        if not part or "".join(k + n for k, n in toks) != part.replace(" ", ""):
            raise ValueError(f"OverrideCycles segment {part!r} is not made of Y/I/N/U<number> tokens")
        reads.append([(k, int(n)) for k, n in toks])
    return reads


def override_totals(oc: str) -> list:
    """Total cycles per read implied by an OverrideCycles string."""
    return [sum(n for _, n in read) for read in parse_override_cycles(oc)]


def suggested_override_cycles(run_info: dict, index_lengths: list | None = None) -> str:
    """OverrideCycles for the real run geometry. `index_lengths` = [len(Index), len(Index2)] from
    the sheet: an index shorter than its read is masked (I6N2), which BCL Convert requires - the
    plain I<cycles> form fails for a 6-base index in an 8-cycle index read."""
    out, idx_no = [], 0
    for r in run_info["reads"]:
        if not r["indexed"]:
            out.append(f"Y{r['cycles']}")
            continue
        n = None
        if index_lengths and idx_no < len(index_lengths):
            n = index_lengths[idx_no]
        idx_no += 1
        if n and n < r["cycles"]:
            out.append(f"I{n}N{r['cycles'] - n}")
        else:
            out.append(f"I{r['cycles']}")
    return ";".join(out)


def run_id_of(run_dir) -> str | None:
    """The instrument run id from <run_dir>/RunInfo.xml, or None when there is no readable RunInfo.
    Replaces three inline regexes that each re-parsed the same file."""
    from pathlib import Path
    f = Path(run_dir) / "RunInfo.xml" if run_dir else None
    if not f or not f.exists():
        return None
    try:
        return read_run_info(f)["run_id"] or None
    except Exception:  # noqa: BLE001  (malformed XML: the caller falls back to no id)
        return None


def expected_override_cycles(run_info: dict) -> str:
    """OverrideCycles (Y<n>;I<n>;I<n>;Y<n>) from the real run geometry."""
    return ";".join(("I" if r["indexed"] else "Y") + str(r["cycles"]) for r in run_info["reads"])


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


# findings that `repair` fixes in its copy of the sheet; once it has, they are reported with level REPAIRED instead of ERROR
REPAIRABLE = {"CYCLE_MISMATCH", "READS_MISMATCH", "NO_OVERRIDE_CYCLES", "INDEX_SHORTER_THAN_READ"}


@dataclass
class Issue:
    level: str   # ERROR | WARN | INFO | REPAIRED
    code: str
    message: str

    def __str__(self):
        return f"[{self.level}] {self.code}: {self.message}"


def validate(ss: SampleSheet, run_info: dict | None = None) -> list:
    issues: list = []
    data = ss.data_rows()
    if not data:
        return [Issue("ERROR", "NO_DATA", "No sample rows found: neither [BCLConvert_Data] (v2) nor [Data] (v1)")]
    ids = [d["Sample_ID"] for d in data]
    counts: dict = {}
    for i in ids:
        counts[i] = counts.get(i, 0) + 1
    for i, n in counts.items():
        if n > 1:
            issues.append(Issue("ERROR", "DUP_SAMPLE_ID", f"Sample_ID {i!r} appears {n} times"))
    for i in ids:
        if not re.fullmatch(r"[A-Za-z0-9_\-]+", i):
            issues.append(Issue("ERROR", "BAD_SAMPLE_ID", f"Sample_ID {i!r} has characters BCL Convert rejects"))
    pairs: dict = {}
    for d in data:
        i1, i2 = d.get("Index", ""), d.get("Index2", "")
        if not re.fullmatch(r"[ACGT]+", i1) or (i2 and not re.fullmatch(r"[ACGT]+", i2)):
            issues.append(Issue("ERROR", "BAD_INDEX", f"{d['Sample_ID']}: invalid index sequence"))
        pairs.setdefault((i1, i2), []).append(d["Sample_ID"])
    for k, v in pairs.items():
        if len(v) > 1:
            issues.append(Issue("ERROR", "DUP_INDEX", f"index pair {k} shared by {v}"))
    lens = {(len(a), len(b)) for a, b in pairs}
    if len(lens) > 1:
        issues.append(Issue("ERROR", "INDEX_LEN", f"mixed index lengths {sorted(lens)}"))
    keys = list(pairs)
    close = [(a, b) for a, b in combinations(keys, 2) if _hamming(a[0], b[0]) + _hamming(a[1], b[1]) < 3]
    for a, b in close[:20]:
        issues.append(Issue("WARN", "CLOSE_INDEX", f"index pairs differ by <3 mismatches: {pairs[a]} vs {pairs[b]}"))
    if run_info:
        oc = ss.settings("BCLConvert_Settings").get("OverrideCycles", "")
        want_cycles = [r["cycles"] for r in run_info["reads"]]
        if oc:
            # A masked override ('Y145;I8N2;I8N2;Y145') is VALID for a 10-cycle index read: compare the
            # cycles each read adds up to, not the string. The old exact-string test flagged every
            # masked override as an error and repair() then overwrote it.
            try:
                totals = override_totals(oc)
            except ValueError as e:
                issues.append(Issue("ERROR", "CYCLE_MISMATCH", str(e)))
            else:
                if totals != want_cycles:
                    issues.append(Issue("ERROR", "CYCLE_MISMATCH",
                                        f"OverrideCycles={oc!r} adds up to {totals} cycles per read but RunInfo.xml "
                                        f"has {want_cycles}"))
        elif ss.format() == "v2":
            issues.append(Issue("WARN", "NO_OVERRIDE_CYCLES",
                                "no OverrideCycles in [BCLConvert_Settings]; BCL Convert will use the run's read "
                                f"geometry ({expected_override_cycles(run_info)})"))
        idx_reads = [r["cycles"] for r in run_info["reads"] if r["indexed"]]
        lens = {(len(d.get("Index", "")), len(d.get("Index2", ""))) for d in data}
        for (a, b) in sorted(lens):
            for n, c, nm in ((a, idx_reads[0] if idx_reads else 0, "Index"),
                             (b, idx_reads[1] if len(idx_reads) > 1 else 0, "Index2")):
                if n and c and n > c:
                    issues.append(Issue("ERROR", "INDEX_LONGER_THAN_READ",
                                        f"{nm} has {n} bases but the index read has only {c} cycles"))
                elif n and c and n < c and not oc:
                    issues.append(Issue("WARN", "INDEX_SHORTER_THAN_READ",
                                        f"{nm} has {n} bases in a {c}-cycle index read: set OverrideCycles to "
                                        f"{suggested_override_cycles(run_info, [a, b])} (the repaired sheet does)"))
        rd = ss.settings("Reads")
        want = {r["number"]: r["cycles"] for r in run_info["reads"]}
        for key, num in (("Read1Cycles", 1), ("Index1Cycles", 2), ("Index2Cycles", 3), ("Read2Cycles", 4)):
            if key in rd and int(rd[key]) != want.get(num):
                issues.append(Issue("ERROR", "READS_MISMATCH", f"[Reads] {key}={rd[key]} but run has {want.get(num)}"))
    cloud = ss.table("Cloud_Data")
    if cloud:
        diff = set(ids) ^ {c["Sample_ID"] for c in cloud}
        if diff:
            issues.append(Issue("WARN", "CLOUD_DATA_DIFF", f"Sample_IDs differ between data blocks: {sorted(diff)[:10]}"))
    issues.append(Issue("INFO", "N_SAMPLES", f"{len(ids)} samples, {len(pairs)} unique index pairs"))
    return issues


def upgrade_to_v2(ss: SampleSheet, run_info: dict | None = None) -> SampleSheet:
    """A v2 copy of a v1 sheet ([Data] -> [BCLConvert_Data]); a v2 sheet is returned unchanged.

    A NextSeq 500 writes v1 sheets natively, but BCL Convert (local or BaseSpace) only reads v2.
    The sample rows keep their order and Lane column; OverrideCycles is derived from the real
    run geometry and the index lengths in the sheet, so a short index becomes I6N2 rather than a
    cycle-count failure."""
    if ss.format() != "v1":
        return copy.deepcopy(ss)
    rows = ss.data_rows()
    out = SampleSheet()

    def add(name, body):
        out.sections[name] = body
        out.order.append(name)

    hdr = ss.settings("Header")
    add("Header", [["FileFormatVersion", "2"],
                   ["RunName", hdr.get("Experiment Name") or hdr.get("ExperimentName") or hdr.get("Run Name") or ""]])
    if run_info:
        reads = run_info["reads"]
        names = ("Read1Cycles", "Index1Cycles", "Index2Cycles", "Read2Cycles")
        add("Reads", [[n, str(r["cycles"])] for n, r in zip(names, reads)])
    i1 = max((len(d.get("Index", "")) for d in rows), default=0)
    i2 = max((len(d.get("Index2", "")) for d in rows), default=0)
    settings = [["SoftwareVersion", "4.0.3"]]
    if run_info:
        settings.append(["OverrideCycles", suggested_override_cycles(run_info, [i1, i2])])
    add("BCLConvert_Settings", settings)
    cols = (["Lane"] if any(d.get("Lane") for d in rows) else []) + ["Sample_ID", "Index"] + (["Index2"] if i2 else [])
    add("BCLConvert_Data", [cols] + [[d.get(c, "") for c in cols] for d in rows])
    return out


def repair(ss: SampleSheet, run_info: dict) -> SampleSheet:
    """Copy with OverrideCycles/[Reads] aligned to the real run geometry."""
    ss = upgrade_to_v2(ss, run_info)          # a v1 sheet becomes v2 first; v2 passes through
    out = copy.deepcopy(ss)
    data = ss.data_rows()
    lens = [(len(d.get("Index", "")), len(d.get("Index2", ""))) for d in data]
    i1 = max((a for a, _ in lens), default=0)
    i2 = max((b for _, b in lens), default=0)
    exp = suggested_override_cycles(run_info, [i1, i2])
    want_cycles = [r["cycles"] for r in run_info["reads"]]
    for r in out.sections.get("BCLConvert_Settings", []):
        if r and r[0] == "OverrideCycles":
            try:
                if override_totals(r[1]) == want_cycles:
                    continue                      # already valid for this run (it may carry I8N2 masks): leave it
            except ValueError:
                pass
            r[1] = exp
    want = {r["number"]: r["cycles"] for r in run_info["reads"]}
    keymap = {"Read1Cycles": 1, "Index1Cycles": 2, "Index2Cycles": 3, "Read2Cycles": 4}
    for r in out.sections.get("Reads", []):
        if r and r[0] in keymap:
            r[1] = str(want[keymap[r[0]]])
    return out
