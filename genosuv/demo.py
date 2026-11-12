"""Synthetic dataset generator for tests and dry runs. Nothing here is real patient or viral data."""
from __future__ import annotations

import datetime as dt
import gzip
import random
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

from .seqio import revcomp, write_fasta, CODON

AA2CODON = {}
for c, aa in CODON.items():
    AA2CODON.setdefault(aa, c)
AAS = "ACDEFGHIKLMNPQRSTVWY"


def _rand_nt(rnd, n):
    return "".join(rnd.choice("ACGT") for _ in range(n))


def _mutate(rnd, s, rate):
    s = list(s)
    for i in range(len(s)):
        if rnd.random() < rate:
            s[i] = rnd.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _col(i):
    return chr(65 + i)


def write_xlsx(path, rows: list):
    cells = []
    for r_i, row in enumerate(rows, 1):
        cs = "".join(f'<c r="{_col(c_i)}{r_i}" t="inlineStr"><is><t>{escape(str(v))}</t></is></c>'
                     for c_i, v in enumerate(row) if v != "")
        cells.append(f'<row r="{r_i}">{cs}</row>')
    sheet = ('<?xml version="1.0" encoding="UTF-8"?><worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
             f'<sheetData>{"".join(cells)}</sheetData></worksheet>')
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", '<?xml version="1.0"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="xml" ContentType="application/xml"/>'
                   '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                   '<Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/></Types>')
        z.writestr("_rels/.rels", '<?xml version="1.0"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        z.writestr("xl/workbook.xml", '<?xml version="1.0"?><workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
                   'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets><sheet name="sequencing list" sheetId="1" r:id="rId1"/></sheets></workbook>')
        z.writestr("xl/_rels/workbook.xml.rels", '<?xml version="1.0"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/></Relationships>')
        z.writestr("xl/worksheets/sheet1.xml", sheet)


def _write_reads(rnd, sid, genomes, path_prefix, depth=40, rl=100, frag=(200, 350)):
    """Paired reads with a few sequencing errors, sampled from the given genomes."""
    r1 = gzip.open(f"{path_prefix}_R1.fastq.gz", "wt")
    r2 = gzip.open(f"{path_prefix}_R2.fastq.gz", "wt")
    k = 0
    for g in genomes:
        n_pairs = int(len(g) * depth / (2 * rl))
        for _ in range(n_pairs):
            f = rnd.randint(*frag)
            start = rnd.randint(0, max(0, len(g) - f))
            fragment = g[start:start + f]
            if len(fragment) < rl or "N" in fragment:
                continue
            a = _mutate(rnd, fragment[:rl], 0.002)
            b = _mutate(rnd, revcomp(fragment)[:rl], 0.002)
            k += 1
            q = "I" * rl
            r1.write("@%s_%d/1\n%s\n+\n%s\n" % (sid, k, a, q))
            r2.write("@%s_%d/2\n%s\n+\n%s\n" % (sid, k, b, q))
    r1.close()
    r2.close()


def make_demo(out: Path, n: int = 24, seed: int = 7, fastq: bool = False):
    rnd = random.Random(seed)
    out.mkdir(parents=True, exist_ok=True)
    # --- synthetic lineage backbones (S has an embedded GPC-like ORF)
    prot = "M" + "".join(rnd.choice(AAS) for _ in range(490))
    orf = "".join(AA2CODON[a] for a in prot) + "TAA"
    S0 = _rand_nt(rnd, 90) + orf + _rand_nt(rnd, 3400 - 90 - len(orf))
    L0 = _rand_nt(rnd, 7200)
    lineages = {"II": (S0, L0), "III": (_mutate(rnd, S0, .12), _mutate(rnd, L0, .12)),
                "IV": (_mutate(rnd, S0, .20), _mutate(rnd, L0, .20))}
    refs = {}
    for lin, (s, l) in lineages.items():
        refs[f"REF_{lin}|{lin}|S"] = s
        refs[f"REF_{lin}|{lin}|L"] = l
    write_fasta(refs, out / "refs.fasta")
    (out / "ref_gpc.faa").write_text(prot + "\n", encoding="utf-8")

    # --- assays (synthetic oligos cut from the lineage-II backbone; real assays must be added by the user)
    f_pos, r_pos, p_pos = 1500, 1700, 1600
    assays_tsv = ["assay\toligo\trole\tsegment\tsequence",
                  f"SYN_GPC\tF1\tF\tS\t{S0[f_pos:f_pos + 22]}",
                  f"SYN_GPC\tR1\tR\tS\t{revcomp(S0[r_pos:r_pos + 22])}",
                  f"SYN_GPC\tP1\tP\tS\t{S0[p_pos:p_pos + 24]}"]
    (out / "assays.tsv").write_text("\n".join(assays_tsv) + "\n", encoding="utf-8")

    # --- samples
    names = list(lineages)
    genomes_all, meta_rows, sheet_ids = {}, [], []
    states = [("Bauchi", ["Toro", "Bauchi", "Ganjuwa"]), ("Taraba", ["Jalingo", "Bali"]), ("Gombe", ["Akko"])]
    for i in range(n):
        d0 = dt.date(2024, 1, 1) + dt.timedelta(days=rnd.randint(0, 300))
        lab = f"SYN/DEMO/LF/{d0:%y}/{100 + i}"
        pos = rnd.random() < 0.7
        lin = rnd.choice(names[:2])
        sid = str(100 + i)
        sheet_ids.append(sid)
        st, lgas = rnd.choice(states)
        ct = round(rnd.uniform(18, 33), 2) if pos else ""
        meta_rows.append([i + 1, lab, rnd.randint(1, 70), rnd.choice(["Male", "Female"]), st, rnd.choice(lgas),
                          (d0 - dt.date(1899, 12, 30)).days, (d0 + dt.timedelta(days=3) - dt.date(1899, 12, 30)).days,
                          (d0 + dt.timedelta(days=4) - dt.date(1899, 12, 30)).days, ct, ct if ct == "" else round(ct + rnd.uniform(-2, 2), 2),
                          round(rnd.uniform(10, 90), 2), "POSITIVE" if pos else "NEGATIVE",
                          rnd.choice(["Dead", "Alive", "Unknown"])])
        if pos:
            s, l = lineages[lin]
            s2, l2 = _mutate(rnd, s, .01), _mutate(rnd, l, .01)
            if ct > 30:   # poor coverage at high Ct
                a = rnd.randint(200, 2500)
                s2 = s2[:a] + "N" * 600 + s2[a + 600:]
            genomes_all[f"{sid}|S"], genomes_all[f"{sid}|L"] = s2, l2
            if fastq:
                (out / "fastq").mkdir(exist_ok=True)
                _write_reads(rnd, sid, [s2, l2], str(out / "fastq" / sid))
        elif fastq:      # negatives: background reads only (random sequence, no LASV)
            (out / "fastq").mkdir(exist_ok=True)
            _write_reads(rnd, sid, [_rand_nt(rnd, 6000)], str(out / "fastq" / sid), depth=1)
    # an unmatched sheet ID and an unsequenced metadata row, to exercise reconciliation
    sheet_ids.append("9999")
    write_fasta(genomes_all, out / "consensus.fasta")
    hdr = ["S/N", "Laboratory Assigned Specimen ID", "Age Years", "Gender", "STATE", "LGA", "Date of Symptom Onset",
           "Date of Hospitalization", "Date of Specimen Collection", "CT Value qRT-PCR GPC Target",
           "CT Value qRT-PCR L Target", "CONC.", "Result Intepretation (Positive, Negative, or Rejected)", "Fatal Outcome"]
    write_xlsx(out / "metadata.xlsx", [hdr] + meta_rows)

    # --- sample sheet (v2) + RunInfo with a deliberate 151-vs-145 cycle mismatch
    idx = set()
    lines = ["[Header],,,,", "FileFormatVersion,2,,,", "RunName,Demo,,,", "", "[Reads],,,,", "Read1Cycles,151,,,",
             "Read2Cycles,151,,,", "Index1Cycles,10,,,", "Index2Cycles,10,,,", "", "[BCLConvert_Settings],,,,",
             "SoftwareVersion,4.0.3,,,", "OverrideCycles,Y151;I10;I10;Y151,,,", "", "[BCLConvert_Data],,,,",
             "Sample_ID,Index,Index2,,"]
    for sid in sheet_ids:
        while True:
            a, b = _rand_nt(rnd, 10), _rand_nt(rnd, 10)
            if (a, b) not in idx:
                idx.add((a, b))
                break
        lines.append(f"{sid},{a},{b},,")
    (out / "SampleSheet.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "RunInfo.xml").write_text(
        '<?xml version="1.0"?><RunInfo Version="6"><Run Id="DEMO_RUN" Number="1"><Flowcell>DEMO</Flowcell>'
        '<Instrument>NSDEMO</Instrument><Reads><Read Number="1" NumCycles="145" IsIndexedRead="N"/>'
        '<Read Number="2" NumCycles="10" IsIndexedRead="Y"/><Read Number="3" NumCycles="10" IsIndexedRead="Y"/>'
        '<Read Number="4" NumCycles="145" IsIndexedRead="N"/></Reads></Run></RunInfo>', encoding="utf-8")
    (out / "pathogen_targets.txt").write_text("Yellow fever virus\nDengue virus\nPlasmodium falciparum\n", encoding="utf-8")
