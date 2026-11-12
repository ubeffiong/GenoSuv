"""Vaccine- and antibody-match surveillance for GPC ("LASV-Match").

The question this answers: every GPC immunogen in the clinic is based on a single lineage,
while the virus has at least seven. For each new sequence, how far is its GPC from the
immunogen, and does it differ at a residue a monoclonal actually contacts?

What this module will NOT do: it ships no immunogen sequences and no antibody contact
residues. Those are specific, citable facts about particular products and particular mAbs;
writing them from memory would put a wrong residue number into a clinical-sounding alert.
Both are supplied by the user as files, with their source recorded, and the output carries
that provenance. An empty contact table gives an empty escape table - which is "not
assessed", not "no escape".

What it does do, which is the part that needs code: align each sample's GPC to each
immunogen, report divergence overall and at the supplied contact residues, aggregate a
mismatch index by place and season, and raise an alert when a residue under watch changes in
more than a set share of a stratum.
"""
from __future__ import annotations

import csv
import datetime as dt
from pathlib import Path

from .gpc import mutations


def read_immunogens(path) -> dict:
    """FASTA or TSV (name, protein_sequence, source) -> {name: {"seq", "source"}}.

    `source` travels with every row of output: a vaccine-match figure without a stated
    immunogen version is not interpretable."""
    p = Path(path)
    text = p.read_text(encoding="utf-8", errors="replace")
    out: dict = {}
    if text.lstrip().startswith(">"):
        name, buf = None, []
        for line in text.splitlines():
            if line.startswith(">"):
                if name:
                    out[name] = {"seq": "".join(buf).upper(), "source": "FASTA header"}
                header = line[1:].strip()
                name = header.split()[0] if header else f"immunogen{len(out) + 1}"
                buf = []
            else:
                buf.append(line.strip())
        if name:
            out[name] = {"seq": "".join(buf).upper(), "source": "FASTA header"}
        return out
    for r in csv.DictReader(text.splitlines(), delimiter="\t"):
        r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if k}
        nm = r.get("name") or r.get("immunogen")
        seq = (r.get("protein_sequence") or r.get("sequence") or "").upper()
        if nm and seq:
            out[nm] = {"seq": seq, "source": r.get("source", "")}
    return out


def read_contacts(path) -> list:
    """TSV: antibody, position, wildtype, note, source.

    Positions are in the numbering of the immunogen/reference the user states; nothing is
    renumbered here, because a silent renumbering is how a correct table becomes a wrong
    alert."""
    rows = []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if k}
            if not r.get("position"):
                continue
            try:
                pos = int(r["position"])
            except ValueError:
                continue
            rows.append({"antibody": r.get("antibody", "?"), "position": pos,
                         "wildtype": (r.get("wildtype") or "").upper(),
                         "note": r.get("note", ""), "source": r.get("source", "")})
    return rows


def match_report(sample_gpc: dict, immunogens: dict, contacts: list | None = None,
                 numbering: str = "immunogen") -> list:
    """Per sample x immunogen: divergence and the status of each contact residue."""
    contacts = contacts or []
    out = []
    for sid, prot in sample_gpc.items():
        if not prot:
            continue
        for name, imm in immunogens.items():
            ref = imm["seq"]
            muts = mutations(ref, prot)
            subs = [m for m in muts if m["type"] == "sub"]
            compared = min(len(ref), len(prot))
            # Contact residues: a position that is not covered is UNKNOWN, never "wildtype".
            changed, unknown, wt_mismatch = [], [], []
            for c in contacts:
                i = c["position"] - 1
                if i < 0 or i >= len(prot) or i >= len(ref):
                    unknown.append(c)
                    continue
                here, there = prot[i], ref[i]
                if here in ("X", "-", ""):
                    unknown.append(c)
                    continue
                if c["wildtype"] and there != c["wildtype"]:
                    # the table's wildtype disagrees with this immunogen at this position
                    wt_mismatch.append(c)
                if here != there:
                    changed.append({**c, "immunogen_residue": there, "sample_residue": here})
            out.append({
                "sample_id": sid.split("|")[0], "immunogen": name, "immunogen_source": imm.get("source", ""),
                "numbering": numbering,
                "aa_compared": compared, "aa_substitutions": len(subs),
                "identity": round(1 - len(subs) / compared, 4) if compared else "",
                "contact_sites_examined": len(contacts) - len(unknown),
                "contact_sites_changed": len(changed),
                "changed_sites": ";".join(f"{c['antibody']}:{c['immunogen_residue']}{c['position']}{c['sample_residue']}"
                                          for c in changed),
                "antibodies_affected": ",".join(sorted({c["antibody"] for c in changed})),
                "contact_sites_not_covered": len(unknown),
                "wildtype_disagreements": len(wt_mismatch),
                "interpretation": _interpret(len(contacts), len(changed), len(unknown), len(wt_mismatch)),
                "caveat": "sequence-level mismatch only: it predicts neither neutralisation nor "
                          "vaccine efficacy, and must be confirmed in a binding or neutralisation assay",
            })
    return out


def _interpret(n_contacts: int, changed: int, unknown: int, wt_bad: int) -> str:
    if not n_contacts:
        return ("no antibody contact residues were supplied: escape was NOT assessed "
                "(an empty result here is not evidence of no escape)")
    if wt_bad:
        return (f"{wt_bad} contact position(s) do not carry the expected wild-type residue in this "
                "immunogen: check that the contact table and the immunogen use the same numbering "
                "before trusting any call below")
    if unknown == n_contacts:
        return "no contact residue was covered by this genome: escape not assessable"
    if changed:
        return (f"{changed} contact residue(s) differ from the immunogen: flag for binding "
                "confirmation" + (f"; {unknown} not covered" if unknown else ""))
    return "all covered contact residues match the immunogen" + (f"; {unknown} not covered" if unknown else "")


def mismatch_index(rows: list, table: list, by: str = "state", season_month: int = 10) -> list:
    """Mismatch summarised by place and season, which is the unit a programme acts on.

    The season runs from `season_month` (Lassa seasons straddle the calendar year), so a
    season is labelled by the year it starts in."""
    meta = {r["sample_id"]: r for r in table if r.get("sample_id")}
    groups: dict = {}
    for r in rows:
        m = meta.get(r["sample_id"], {})
        place = m.get(by) or "Unknown"
        season = _season(m.get("collection_date", ""), season_month)
        key = (r["immunogen"], place, season)
        g = groups.setdefault(key, {"immunogen": r["immunogen"], by: place, "season": season,
                                    "n": 0, "identity_sum": 0.0, "with_changed_contact": 0,
                                    "contacts_examined": 0, "not_assessed": 0})
        g["n"] += 1
        if isinstance(r.get("identity"), (int, float)):
            g["identity_sum"] += r["identity"]
        g["with_changed_contact"] += 1 if r.get("contact_sites_changed") else 0
        g["contacts_examined"] += r.get("contact_sites_examined") or 0
        if not r.get("contact_sites_examined"):
            g["not_assessed"] += 1
    out = []
    for g in groups.values():
        n = g["n"]
        out.append({"immunogen": g["immunogen"], by: g[by], "season": g["season"], "genomes": n,
                    "mean_identity_to_immunogen": round(g["identity_sum"] / n, 4) if n else "",
                    "share_with_a_changed_contact_residue": round(g["with_changed_contact"] / n, 3) if n else "",
                    "genomes_with_no_contact_coverage": g["not_assessed"],
                    "caveat": "small strata: a share computed over a handful of genomes is not a trend"})
    return sorted(out, key=lambda r: (r["immunogen"], str(r[by]), str(r["season"])))


def _season(date_str: str, start_month: int) -> str:
    try:
        d = dt.date.fromisoformat((date_str or "")[:10])
    except ValueError:
        return "unknown"
    year = d.year if d.month >= start_month else d.year - 1
    return f"{year}/{str(year + 1)[-2:]}"


def alerts(rows: list, index_rows: list, min_share: float = 0.25, min_genomes: int = 5) -> list:
    """Raise an alert only where there is enough data for the share to mean anything."""
    out = []
    for g in index_rows:
        n = g["genomes"]
        share = g["share_with_a_changed_contact_residue"]
        if n < min_genomes or not isinstance(share, (int, float)):
            continue
        if share >= min_share:
            place = next((v for k, v in g.items() if k in ("state", "lga")), "")
            out.append({"level": "review", "immunogen": g["immunogen"], "place": place,
                        "season": g["season"], "genomes": n, "share": share,
                        "message": (f"{share:.0%} of {n} genomes from {place} in {g['season']} differ from "
                                    f"{g['immunogen']} at an antibody contact residue"),
                        "next_step": "confirm by binding/neutralisation assay before acting; check that "
                                     "the contact table's numbering matches the immunogen",
                        "threshold": f"share >= {min_share} over >= {min_genomes} genomes"})
    per_site: dict = {}
    for r in rows:
        for site in (r.get("changed_sites") or "").split(";"):
            if site:
                per_site.setdefault(site, set()).add(r["sample_id"])
    for site, samples in sorted(per_site.items(), key=lambda kv: -len(kv[1])):
        if len(samples) >= min_genomes:
            out.append({"level": "watch", "immunogen": "", "place": "", "season": "",
                        "genomes": len(samples), "share": "",
                        "message": f"{site} seen in {len(samples)} genomes",
                        "next_step": "recurring change at a contact residue: worth a dedicated assay",
                        "threshold": f">= {min_genomes} genomes"})
    return out
