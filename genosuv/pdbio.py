"""Reading a protein structure far enough to draw it: one point per residue, and nothing more.

The dashboard is one offline HTML file with no network, so a structure view can only show coordinates that
were put into the file when it was built. What it needs is small: the alpha carbon of each residue of one
chain. That is a few thousand numbers, not a structure file, and it is enough to draw a backbone trace and
colour residues by how often they varied.

This reads PDB and mmCIF, because a user who has a structure has whichever one the database gave them. It
reads only ATOM records (not HETATM: a ligand or a water is not a residue of the chain), takes the first
model, and keeps the first altloc of a residue. An insertion code makes a residue the structure's own
numbering cannot express as a plain integer, so such residues are reported separately rather than renumbered:
silently renumbering is how a correct structure becomes a wrong picture.
"""
from __future__ import annotations

from pathlib import Path


class StructureError(ValueError):
    """The file is not a structure we can read, or the chain asked for is not in it."""


def read(path, chain: str = "A", atom: str = "CA") -> dict:
    """{'chain', 'residues': [{'resnum', 'icode', 'resname', 'x', 'y', 'z'}], 'chains', 'skipped_insertions'}."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if "_atom_site." in text:
        got = _mmcif(text, atom)
    elif any(l.startswith(("ATOM  ", "HETATM", "MODEL ")) for l in text.splitlines()):
        got = _pdb(text, atom)
    else:
        raise StructureError(f"{Path(path).name} is neither a PDB file (ATOM records) nor an mmCIF file (_atom_site. fields)")
    chains = sorted({r["chain"] for r in got})
    if not chains:
        raise StructureError(f"{Path(path).name} holds no {atom} atom in any chain")
    want = chain if chain in chains else ""
    if not want:
        raise StructureError(f"chain '{chain}' is not in this structure; it has: {', '.join(chains)}")
    rows = [r for r in got if r["chain"] == want]
    plain = [r for r in rows if not r["icode"]]
    return {"chain": want, "chains": chains, "residues": plain,
            "skipped_insertions": [f"{r['resnum']}{r['icode']}" for r in rows if r["icode"]]}


def _pdb(text: str, atom: str) -> list:
    out, seen, in_model = [], set(), True
    for line in text.splitlines():
        if line.startswith("MODEL "):
            in_model = line.split()[-1] in ("1", "")                  # the first model only
            continue
        if line.startswith("ENDMDL"):
            in_model = False
            continue
        if not in_model or not line.startswith("ATOM  "):
            continue                                                  # HETATM is a ligand or a water, not a residue
        name = line[12:16].strip()
        if name != atom:
            continue
        altloc = line[16].strip()
        if altloc and altloc not in ("A", "1"):
            continue                                                  # one position per residue
        ch = line[21].strip() or " "
        try:
            resnum = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        icode = line[26].strip()
        key = (ch, resnum, icode)
        if key in seen:
            continue
        seen.add(key)
        out.append({"chain": ch, "resnum": resnum, "icode": icode, "resname": line[17:20].strip(),
                    "x": x, "y": y, "z": z})
    return out


def _mmcif(text: str, atom: str) -> list:
    """The atom_site loop only. mmCIF is a large format; this reads the handful of fields a trace needs."""
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            fields, j = [], i + 1
            while j < len(lines) and lines[j].lstrip().startswith("_"):
                fields.append(lines[j].strip())
                j += 1
            if fields and fields[0].startswith("_atom_site."):
                return _mmcif_rows(fields, lines[j:], atom)
            i = j
            continue
        i += 1
    raise StructureError("this mmCIF file has no _atom_site loop")


def _mmcif_rows(fields: list, rest: list, atom: str) -> list:
    idx = {f: n for n, f in enumerate(fields)}

    def col(*names):
        for n in names:
            if "_atom_site." + n in idx:
                return idx["_atom_site." + n]
        return None

    c = {k: col(*v) for k, v in {
        "group": ("group_PDB",), "name": ("label_atom_id", "auth_atom_id"),
        "alt": ("label_alt_id",), "chain": ("auth_asym_id", "label_asym_id"),
        "resnum": ("auth_seq_id", "label_seq_id"), "icode": ("pdbx_PDB_ins_code",),
        "resname": ("auth_comp_id", "label_comp_id"),
        "x": ("Cartn_x",), "y": ("Cartn_y",), "z": ("Cartn_z",), "model": ("pdbx_PDB_model_num",)}.items()}
    for need in ("name", "chain", "resnum", "x", "y", "z"):
        if c[need] is None:
            raise StructureError("this mmCIF _atom_site loop has no " + need + " column")
    out, seen, first_model = [], set(), None
    for line in rest:
        s = line.strip()
        if not s or s.startswith("#"):
            break
        if s.startswith("_") or s == "loop_":
            break
        parts = _split(s)
        if len(parts) < len(fields):
            continue
        if c["group"] is not None and parts[c["group"]] != "ATOM":
            continue
        if parts[c["name"]].strip('"') != atom:
            continue
        if c["model"] is not None:
            model = parts[c["model"]]
            first_model = first_model or model
            if model != first_model:
                continue
        alt = parts[c["alt"]] if c["alt"] is not None else "."
        if alt not in (".", "?", "A", "1"):
            continue
        try:
            resnum = int(parts[c["resnum"]])
            x, y, z = float(parts[c["x"]]), float(parts[c["y"]]), float(parts[c["z"]])
        except ValueError:
            continue
        icode = "" if c["icode"] is None or parts[c["icode"]] in (".", "?") else parts[c["icode"]]
        ch = parts[c["chain"]]
        key = (ch, resnum, icode)
        if key in seen:
            continue
        seen.add(key)
        out.append({"chain": ch, "resnum": resnum, "icode": icode,
                    "resname": parts[c["resname"]] if c["resname"] is not None else "",
                    "x": x, "y": y, "z": z})
    return out


def _split(line: str) -> list:
    """mmCIF values are whitespace-separated, except for quoted ones that may hold spaces."""
    out, cur, quote = [], "", ""
    for ch in line:
        if quote:
            if ch == quote:
                quote = ""
            else:
                cur += ch
        elif ch in "'\"":
            quote = ch
        elif ch.isspace():
            if cur:
                out.append(cur)
                cur = ""
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


def trace(residues: list, sites: dict, offset: int = 0, k: int = 5, total: int | None = None) -> dict:
    """Join per-residue coordinates to per-site variation, ready for the page.

    `sites` maps a position in the protein's own numbering to {'n_samples', 'frequency', 'ref'}; `offset` is
    what the structure's residue numbers are ahead of that numbering, the same offset the ChimeraX and PyMOL
    scripts use. A count below k is withheld: the share is kept, because a share without its numerator is not
    a count of anybody, and the page states the denominator once.

    Coordinates are centred on the chain's own centroid so the page can rotate it about the middle without
    knowing anything about the structure.
    """
    if not residues:
        return {"points": [], "n": 0, "matched": 0, "unmatched": []}
    cx = sum(r["x"] for r in residues) / len(residues)
    cy = sum(r["y"] for r in residues) / len(residues)
    cz = sum(r["z"] for r in residues) / len(residues)
    points, matched, unmatched = [], 0, []
    for r in residues:
        pos = r["resnum"] - offset                                    # back to the protein's own numbering
        site = sites.get(pos)
        n = None
        freq = None
        if site:
            matched += 1
            count = int(site.get("n_samples") or 0)
            freq = round(float(site.get("frequency") or 0), 4)
            n = count if count >= k else None
        points.append({"pos": pos, "res": r["resnum"], "name": r["resname"],
                       "x": round(r["x"] - cx, 2), "y": round(r["y"] - cy, 2), "z": round(r["z"] - cz, 2),
                       "n": n, "f": freq})
    for pos in sorted(sites):
        if not any(p["pos"] == pos for p in points):
            unmatched.append(pos)
    return {"points": points, "n": len(points), "matched": matched, "unmatched": unmatched,
            "total": total, "k": k, "offset": offset}
