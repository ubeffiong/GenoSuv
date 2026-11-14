"""Public genomes of the same pathogen, fetched as *context* for a tree: place your isolate(s) among what has already been published.

Adapted from REACH's contextual-phylogenetics module (NCBI retrieval, scoring by closeness in time and place, subsampling, de-duplication,
quality filter, reproducibility manifest), cut to what GenoSuv needs. Context genomes are written with three-part ids `ACCESSION|context|SEG`,
which the pipeline already treats as references: they appear in the tree and its alignment so you can see where your samples sit, but they
are never counted as samples, never get a row in the sample table, and are not clustered with your samples.

    genosuv context --focal-metadata metadata.tsv --n 60 --outdir ctx        (dates and places of your samples steer the choice)
    genosuv context --country Nigeria --since 2020 --n 60 --outdir ctx

Writes ctx/context.fasta, ctx/context_metadata.tsv and ctx/context.json (the query, the date, every accession and a SHA-256 of the FASTA).
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import random
import re
import time
import urllib.parse
from collections import defaultdict
from datetime import date
from pathlib import Path

from . import fetchacc, ncbi

STRATEGIES = ("closest", "temporal_uniform", "geographic_weighted", "max_diversity")
EUTILS = fetchacc.EUTILS


def _date(s: str):
    m = re.match(r"^(\d{4})(?:-(\d{2}))?(?:-(\d{2}))?", str(s or ""))
    if not m:
        return None
    try:
        return date(int(m.group(1)), int(m.group(2) or 7), int(m.group(3) or 1))
    except ValueError:
        return None


REGIONS = {
    "west_africa": ["Nigeria", "Ghana", "Benin", "Togo", "Cote d'Ivoire", "Burkina Faso", "Mali", "Niger", "Senegal", "Gambia", "Guinea", "Guinea-Bissau",
                    "Sierra Leone", "Liberia", "Mauritania", "Cabo Verde"],
    "central_africa": ["Cameroon", "Chad", "Central African Republic", "Gabon", "Equatorial Guinea", "Republic of the Congo", "Democratic Republic of the Congo"],
    "east_africa": ["Kenya", "Uganda", "Tanzania", "Rwanda", "Burundi", "Ethiopia", "Somalia", "South Sudan", "Sudan", "Eritrea", "Djibouti"],
    "southern_africa": ["South Africa", "Mozambique", "Zimbabwe", "Zambia", "Malawi", "Botswana", "Namibia", "Angola", "Lesotho", "Eswatini", "Madagascar"],
    "north_africa": ["Egypt", "Libya", "Tunisia", "Algeria", "Morocco"],
    "europe": ["United Kingdom", "France", "Germany", "Italy", "Spain", "Netherlands", "Belgium", "Switzerland", "Sweden", "Denmark", "Portugal", "Ireland", "Austria", "Norway"],
    "asia": ["China", "India", "Japan", "South Korea", "Thailand", "Viet Nam", "Singapore", "Pakistan", "Bangladesh", "Indonesia", "Malaysia", "Philippines"],
    "americas": ["USA", "Canada", "Brazil", "Mexico", "Argentina", "Colombia", "Peru", "Chile"],
    "oceania": ["Australia", "New Zealand"],
}
REGIONS["africa"] = [c for k in ("west_africa", "central_africa", "east_africa", "southern_africa", "north_africa") for c in REGIONS[k]]
REGION_LABELS = {"west_africa": "West Africa", "central_africa": "Central Africa", "east_africa": "East Africa", "southern_africa": "Southern Africa",
                 "north_africa": "North Africa", "africa": "All of Africa", "europe": "Europe", "asia": "Asia", "americas": "The Americas", "oceania": "Oceania"}
WINDOWS = ("auto", "wide", "any")


def expand_countries(tokens, focal_countries=()) -> list | None:
    """Country names from a list of choices: names as they are, @samples = the countries in your metadata, @<region> = that region's countries,
    @any = no filter. Returns None for 'no filter' (also when nothing is chosen and your metadata names no country)."""
    out = []
    for t in tokens or []:
        t = str(t).strip()
        if not t:
            continue
        if t == "@any":
            return None
        if t == "@samples":
            out += list(focal_countries)
        elif t.startswith("@"):
            if t[1:] not in REGIONS:
                raise fetchacc.FetchError(f"unknown place group '{t}' (choose from: @samples, @any, " + ", ".join("@" + k for k in REGIONS) + ")")
            out += REGIONS[t[1:]]
        else:
            out.append(t)
    return list(dict.fromkeys(out)) or None


def focal_profile(rows: list) -> dict:
    """What your samples say about when and where: {'midpoint': date|None, 'countries': [...], 'span_days': int}."""
    ds = sorted(d for d in (_date(r.get("collection_date")) for r in rows) if d)
    mid = ds[len(ds) // 2] if ds else None
    cs = sorted({str(r.get("country") or "").strip() for r in rows if str(r.get("country") or "").strip()})
    return {"midpoint": mid, "countries": cs, "span_days": (ds[-1] - ds[0]).days if len(ds) > 1 else 0}


def build_term(prof, segment: str, countries=None, since=None, until=None, complete: bool = True) -> str:
    """The Entrez query for one segment of the pathogen: its taxon (with sub-taxa), a length window from the profile, optional place and dates."""
    tax = prof.taxonomy.get("taxid")
    if not tax:
        raise fetchacc.FetchError(f"{prof.name}: the profile has no NCBI taxon, so no context can be searched; give --term")
    lo, hi = prof.length_bounds().get(segment, (0, 0))
    parts = [f"txid{tax}[Organism:exp]"]
    if lo and hi:
        parts.append(f"{lo}:{hi}[SLEN]")
    if countries:
        parts.append("(" + " OR ".join(f'"{c}"[Geographic Location]' for c in countries) + ")")
    y0, y1 = (str(since or "")[:4], str(until or "")[:4])
    if y0 or y1:
        parts.append(f"{y0 or '1900'}:{y1 or '3000'}[PDAT]")
    if complete:
        parts.append("NOT partial[Title] NOT UNVERIFIED[Title]")
    return " AND ".join(parts)


def candidates(prof, countries=None, since=None, until=None, per_segment: int = 1500, term=None, get=fetchacc._get, pause=ncbi.pause) -> list:
    """Records for every segment of the profile: [{acc, segment, date, country, strain, len, taxid}]. A record without a collection date is kept (marked)."""
    rows = []
    for seg in prof.segment_ids:
        t = term or build_term(prof, seg, countries, since, until)
        j = json.loads(get(EUTILS + "esearch.fcgi?db=nuccore&retmode=json&retmax=%d&term=%s" % (per_segment, urllib.parse.quote(t))))
        ids = j["esearchresult"]["idlist"]
        lo, hi = prof.length_bounds().get(seg, (0, 10 ** 9))
        for i in range(0, len(ids), 80):                                  # batches keep the request URL short
            res = json.loads(get(EUTILS + "esummary.fcgi?db=nuccore&retmode=json&id=" + ",".join(ids[i:i + 80])))["result"]
            for uid in res.get("uids", []):
                r = res[uid]
                sub = fetchacc._subname(r)
                n = int(r.get("slen", 0))
                if not (lo <= n <= hi):
                    continue
                country, _, place = (sub.get("country") or sub.get("geo_loc_name") or "").partition(":")
                rows.append({"acc": r["accessionversion"], "segment": seg, "date": sub.get("collection_date", ""), "country": country.strip(),
                             "state": place.split(",")[0].strip(), "strain": sub.get("strain") or sub.get("isolate") or "", "len": n, "taxid": str(r.get("taxid", ""))})
            pause()
    return rows


def score(rows: list, focal: dict, target_len: dict | None = None) -> list:
    """Rank by relevance (after REACH): closeness in time (up to 30, halving about every 8 months), same country (30), a full date (10),
    length near the reference (up to 10). Returns the rows sorted best first, each with 'score'."""
    mid, ctry = focal.get("midpoint"), {c.upper() for c in focal.get("countries") or []}
    out = []
    for r in rows:
        s = 0.0
        d = _date(r["date"])
        s += 30 * math.exp(-abs((d - mid).days) / 365) if (d and mid) else 5
        s += 30 if (ctry and r["country"].upper() in ctry) else 0
        s += 10 if re.fullmatch(r"\d{4}-\d{2}-\d{2}", r["date"] or "") else (4 if r["date"] else 0)
        tl = (target_len or {}).get(r["segment"])
        if tl:
            s += 10 * max(0.0, 1 - abs(r["len"] - tl) / tl * 10)
        out.append(dict(r, score=round(s, 2)))
    return sorted(out, key=lambda r: (-r["score"], r["acc"]))


def choose(rows: list, n: int, strategy: str = "closest", seed: int = 42) -> list:
    """Pick up to n rows (n per segment is the caller's business). Strategies: closest = the top scores; temporal_uniform = even over time;
    geographic_weighted = in proportion to country counts; max_diversity is done on sequences (see `diverse`)."""
    if strategy not in STRATEGIES:
        raise fetchacc.FetchError(f"unknown strategy '{strategy}' (choose one of: {', '.join(STRATEGIES)})")
    if len(rows) <= n:
        return list(rows)
    rnd = random.Random(seed)
    if strategy in ("closest", "max_diversity"):
        return rows[:n]
    if strategy == "temporal_uniform":
        dated = sorted((r for r in rows if _date(r["date"])), key=lambda r: _date(r["date"]))
        if not dated:
            return rows[:n]
        idx = sorted({round(i * (len(dated) - 1) / max(1, n - 1)) for i in range(n)})
        got = [dated[i] for i in idx]
        have = {r["acc"] for r in got}
        return (got + [r for r in rows if r["acc"] not in have])[:n]
    by = defaultdict(list)
    for r in rows:
        by[r["country"] or "unknown"].append(r)
    total = len(rows)
    got = []
    for c, items in sorted(by.items(), key=lambda kv: -len(kv[1])):
        k = max(1, round(n * len(items) / total))
        items = sorted(items, key=lambda r: -r["score"])
        got += items[:k]
    rnd.shuffle(got)
    return sorted(got[:n], key=lambda r: -r["score"])


def kmers(seq: str, k: int = 12, step: int = 7) -> set:
    return {seq[i:i + k] for i in range(0, max(0, len(seq) - k + 1), step)}


def diverse(records: list, seqs: dict, n: int) -> list:
    """Greedy max-min selection on k-mer Jaccard distance, starting from the best-scored record: spreads the choice over the diversity that exists."""
    if len(records) <= n:
        return records
    ks = {r["acc"]: kmers(seqs[r["acc"]]) for r in records}
    chosen = [records[0]]
    dist = {r["acc"]: 1 - len(ks[r["acc"]] & ks[records[0]["acc"]]) / max(1, len(ks[r["acc"]] | ks[records[0]["acc"]])) for r in records}
    while len(chosen) < n:
        nxt = max((r for r in records if r not in chosen), key=lambda r: dist[r["acc"]])
        chosen.append(nxt)
        for r in records:
            d = 1 - len(ks[r["acc"]] & ks[nxt["acc"]]) / max(1, len(ks[r["acc"]] | ks[nxt["acc"]]))
            dist[r["acc"]] = min(dist[r["acc"]], d)
    return chosen


def clean(seq: str, max_n: float = 0.05) -> bool:
    """A usable context genome: at most 5 percent ambiguous bases."""
    return bool(seq) and sum(1 for c in seq if c not in "ACGT") / len(seq) <= max_n


def fetch_sequences(rows: list, get=fetchacc._get, pause=ncbi.pause) -> dict:
    seqs = {}
    for i in range(0, len(rows), 20):
        batch = rows[i:i + 20]
        txt = get(EUTILS + "efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=" + ",".join(r["acc"] for r in batch))
        name, buf = None, []
        for line in txt.splitlines() + [">END"]:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = (line[1:].split()[0] if line[1:].strip() else None), []
            else:
                buf.append(line.strip())
        pause()
    return seqs


def build(prof, outdir, n: int = 50, strategy: str = "closest", focal_rows=None, exclude=(), countries=None, since=None, until=None,
          focal_seqs=None, get=fetchacc._get, pause=ncbi.pause, window: str = "auto") -> dict:
    """Search, rank, choose, download, filter and write the context set; returns the manifest dict. Raises FetchError when nothing usable is found."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    focal = focal_profile(focal_rows or [])
    if window not in WINDOWS:
        raise fetchacc.FetchError(f"unknown time window '{window}' (choose from: {', '.join(WINDOWS)})")
    if countries is None:
        use_countries = focal["countries"] or None                                           # default: where your samples are from
    else:
        use_countries = expand_countries(countries, focal["countries"])
    if since is None and until is None and focal_rows and window != "any":                    # default: the years of your samples, a year (or two) either side
        ys = sorted(d.year for d in (_date(r.get("collection_date")) for r in focal_rows) if d)
        if ys:
            pad = 2 if window == "wide" else 1
            since, until = str(ys[0] - pad), str(ys[-1] + pad)
    cands = candidates(prof, use_countries, since, until, get=get, pause=pause)
    skip = {str(x).split(".")[0] for x in exclude}
    cands = [r for r in cands if r["acc"].split(".")[0] not in skip]
    if not cands:
        raise fetchacc.FetchError("no public genomes matched; widen the place or dates, or check the pathogen")
    ranked = score(cands, focal, prof.expected_lengths())
    picked_all, per_seg = [], {}
    for seg in prof.segment_ids:
        segrows = [r for r in ranked if r["segment"] == seg]
        # take a much larger pool first (many public genomes are mostly N): some records are too incomplete or identical to be used, and the final choice is made among those that pass
        pool = choose(segrows, n * 8, "closest" if strategy in ("closest", "max_diversity") else strategy)
        seqs = fetch_sequences(pool, get, pause)
        ok, seen, dropped = [], set(), 0
        for r in pool:
            sq = seqs.get(r["acc"], "")
            h = hashlib.sha256(sq.encode()).hexdigest()
            if not clean(sq) or h in seen:
                dropped += 1                                              # too many N, or an identical copy of one already chosen
                continue
            seen.add(h)
            r["_seq"] = sq
            ok.append(r)
        ok = choose(ok, n, "closest" if strategy == "max_diversity" else strategy)
        if strategy == "max_diversity":
            ok = diverse(ok, {r["acc"]: r["_seq"] for r in ok}, n)
        per_seg[seg] = {"searched": len(segrows), "kept": len(ok), "dropped": dropped}
        picked_all += ok
    if not picked_all:
        raise fetchacc.FetchError("the genomes found were all too incomplete or identical to be used as context")
    fasta = out / "context.fasta"
    with open(fasta, "w", encoding="utf-8", newline="\n") as f:
        for r in picked_all:
            f.write(f">{fetchacc._slug(r['acc'])}|context|{r['segment']}\n")
            s = r["_seq"]
            for i in range(0, len(s), 70):
                f.write(s[i:i + 70] + "\n")
    cols = ["sample_id", "segment", "collection_date", "country", "state", "strain", "accession", "score"]
    with open(out / "context_metadata.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for r in picked_all:
            w.writerow([fetchacc._slug(r["acc"]), r["segment"], r["date"], r["country"], r["state"], r["strain"], r["acc"], r["score"]])
    man = {"fetched": time.strftime("%Y-%m-%d"), "pathogen": prof.id, "strategy": strategy, "n_requested": n, "segments": per_seg,
           "focal": {"midpoint": str(focal["midpoint"] or ""), "countries": focal["countries"]}, "countries_filter": use_countries or [],
           "since": since or "", "until": until or "", "window": window, "accessions": [r["acc"] for r in picked_all],
           "fasta_sha256": hashlib.sha256(fasta.read_bytes()).hexdigest(),
           "source": "NCBI Nucleotide (public GenBank records); chosen by closeness in time and place to the focal samples, not by phylogeny"}
    (out / "context.json").write_text(json.dumps(man, indent=1), encoding="utf-8")
    return man
