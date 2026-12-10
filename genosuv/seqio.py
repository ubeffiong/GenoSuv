"""FASTA I/O and small sequence utilities (standard library only)."""
from __future__ import annotations

import gzip
import itertools
import re

from .core.errors import UserError

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
_COMP = str.maketrans("ACGTUWSMKRYBDHVNacgtuwsmkrybdhvn", "TGCAAWSKMYRVHDBNtgcaawskmyrvhdbn")

CODON = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for (a, b, c), aa in zip(itertools.product(_bases, repeat=3), _aas):
    CODON[a + b + c] = aa


def _open(path):
    path = str(path)
    # utf-8-sig drops a byte-order mark (a BOM glued to the first ">" would hide the first record); bad bytes become U+FFFD, caught below
    return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") if path.endswith(".gz") else open(path, "rt", encoding="utf-8-sig", errors="replace")


def read_fasta(path) -> dict:
    """Records of a FASTA file as {id: SEQUENCE}. Raises ValueError, in a sentence that says what to do, for a file that is not FASTA
    (`genosuv repair FILE` fixes line endings, stray blanks and encodings and writes a corrected copy)."""
    seqs: dict = {}
    name = None
    with _open(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                parts = line[1:].split()
                if not parts:
                    raise UserError(f"{path}: line {n} is a FASTA header with no name; give the record a name or run `genosuv repair`")
                name = parts[0]
                if name in seqs:
                    raise UserError(f"duplicate FASTA id {name} in {path} (line {n}); ids must be unique, rename one of them")
                seqs[name] = []
            elif name is None:
                raise UserError(f"{path}: line {n} has sequence before any '>' header, so this is not a FASTA file (is it a different format?)")
            else:
                if "�" in line:
                    raise UserError(f"{path}: line {n} has bytes that are not text; the file is binary, compressed or in another encoding")
                seqs[name].append(line)
    return {k: "".join(v).upper().replace("U", "T") for k, v in seqs.items()}


def write_fasta(seqs: dict, path, width: int = 70):
    with open(path, "w", encoding="utf-8") as fh:
        for k, s in seqs.items():
            fh.write(f">{k}\n")
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + "\n")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def translate(nt: str) -> str:
    return "".join(CODON.get(nt[i:i + 3], "X") if "N" not in nt[i:i + 3] else "X"
                   for i in range(0, len(nt) - 2, 3))


def base_match(oligo_base: str, target_base: str) -> bool:
    """True if IUPAC sets overlap fully-compatibly (target base must be inside oligo set)."""
    o = IUPAC.get(oligo_base, "")
    t = IUPAC.get(target_base, "")
    if not o or not t:
        return False
    return set(t) <= set(o)


def kmers(s: str, k: int) -> set:
    return {s[i:i + k] for i in range(len(s) - k + 1) if re.fullmatch(r"[ACGT]+", s[i:i + k])}


def find_orfs_both(nt: str, min_aa: int = 100):
    """ORFs on both strands: yields (start0, end0, protein, strand) with coordinates on the GIVEN strand (start0 < end0).

    A reverse-strand ORF is found on the reverse complement and mapped back, so a gene that RefSeq annotates as `complement(...)`
    (for example Lassa virus GPC on the S segment, in genome sense) is found. The nucleotides of such a gene are
    revcomp(nt[start0:end0])."""
    for s, e, p in find_orfs(nt, min_aa):
        yield s, e, p, "+"
    n = len(nt)
    for s, e, p in find_orfs(revcomp(nt), min_aa):
        yield n - e, n - s, p, "-"


def find_orfs(nt: str, min_aa: int = 100):
    """Forward-strand ORFs starting with ATG: yields (start0, end0, protein)."""
    for frame in range(3):
        prot = translate(nt[frame:])
        pos = 0
        for chunk in prot.split("*"):
            m = chunk.find("M")
            if m != -1 and len(chunk) - m >= min_aa:
                start = frame + (pos + m) * 3
                yield start, start + (len(chunk) - m) * 3, chunk[m:]
            pos += len(chunk) + 1
