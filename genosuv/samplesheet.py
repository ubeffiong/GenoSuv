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
        "flowcell": (run.findtext("Flowcell") or "").strip(),
        "instrument": (run.findtext("Instrument") or "").strip(),
        "reads": reads,
    }


def expected_override_cycles(run_info: dict) -> str:
    """OverrideCycles (Y<n>;I<n>;I<n>;Y<n>) from the real run geometry."""
    return ";".join(("I" if r["indexed"] else "Y") + str(r["cycles"]) for r in run_info["reads"])


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


@dataclass
class Issue:
    level: str   # ERROR | WARN | INFO
    code: str
    message: str

    def __str__(self):
        return f"[{self.level}] {self.code}: {self.message}"


def validate(ss: SampleSheet, run_info: dict | None = None) -> list:
    issues: list = []
    data = ss.table("BCLConvert_Data")
    if not data:
        return [Issue("ERROR", "NO_DATA", "No [BCLConvert_Data] rows found")]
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
        exp = expected_override_cycles(run_info)
        if oc != exp:
            issues.append(Issue("ERROR", "CYCLE_MISMATCH",
                                f"OverrideCycles={oc!r} but RunInfo.xml geometry implies {exp!r}"))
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


def repair(ss: SampleSheet, run_info: dict) -> SampleSheet:
    """Copy with OverrideCycles/[Reads] aligned to the real run geometry."""
    out = copy.deepcopy(ss)
    exp = expected_override_cycles(run_info)
    for r in out.sections.get("BCLConvert_Settings", []):
        if r and r[0] == "OverrideCycles":
            r[1] = exp
    want = {r["number"]: r["cycles"] for r in run_info["reads"]}
    keymap = {"Read1Cycles": 1, "Index1Cycles": 2, "Index2Cycles": 3, "Read2Cycles": 4}
    for r in out.sections.get("Reads", []):
        if r and r[0] in keymap:
            r[1] = str(want[keymap[r[0]]])
    return out
