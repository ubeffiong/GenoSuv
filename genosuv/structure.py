"""Structure-mapping helpers: colour GPC residues by observed variation in ChimeraX / PyMOL.

You must supply the PDB/model identifier and the offset between GPC numbering and the structure's
residue numbering (cryo-EM models often omit the signal peptide or number chains separately)."""
from __future__ import annotations


def _bin(freq: float) -> str:
    if freq >= 0.5:
        return "red"
    if freq >= 0.2:
        return "orange"
    if freq >= 0.05:
        return "yellow"
    return "lightgreen"


def chimerax(sites: list, model: str = "#1", chain: str = "A", offset: int = 0, epitope_positions=None) -> str:
    lines = ["# GenoSuv: GPC variation map (colour by fraction of samples with a substitution)",
             f"color {model} lightgray", f"cartoon {model}"]
    for s in sorted(sites, key=lambda r: int(r["pos"])):
        res = int(s["pos"]) + offset
        lines.append(f"color {model}/{chain}:{res} {_bin(float(s['frequency']))}")
        lines.append(f"show {model}/{chain}:{res} atoms")
    if epitope_positions:
        sel = ",".join(str(p + offset) for p in sorted(epitope_positions))
        lines.append(f"select {model}/{chain}:{sel}")
        lines.append("name frozen epitopes sel")
    return "\n".join(lines) + "\n"


def pymol(sites: list, obj: str = "gpc", chain: str = "A", offset: int = 0) -> str:
    lines = ["# GenoSuv: GPC variation map", f"color gray80, {obj}", f"show cartoon, {obj}"]
    for s in sorted(sites, key=lambda r: int(r["pos"])):
        res = int(s["pos"]) + offset
        lines.append(f"color {_bin(float(s['frequency'])).replace('lightgreen', 'palegreen')}, {obj} and chain {chain} and resi {res}")
        lines.append(f"show sticks, {obj} and chain {chain} and resi {res}")
    return "\n".join(lines) + "\n"
