"""Which of DAVT's (SORMAS) disease names belongs to which GenoSuv isolate profile.

DAVT's disease list is read from SecureNigeria by tools/extract_davt_reference.py (data/davt/davt_diseases.tsv). A profile is matched, in order, by
  1. the SORMAS disease name written in the profile itself (reporting.sormas_disease),
  2. a short list of agreed aliases (a profile that DAVT reports under a wider name, for example poliovirus under AFP),
  3. an 80 percent fuzzy match of the profile id, short name or name to a DAVT disease name.
Every DAVT name that shares the matched reporting indicator is listed too (COVID19, COVID-19 and CORONAVIRUS are one indicator). A profile with no DAVT
disease is listed with NOT LISTED so DAVT can see the gap instead of guessing.
"""
from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path

from .. import geoval, pathogens

DATA = Path(__file__).resolve().parent.parent / "data" / "davt" / "davt_diseases.tsv"
NOT_LISTED = "NOT LISTED"
ALIASES = {"poliovirus": ("AFP", "Polio is reported under acute flaccid paralysis (AFP) surveillance."),
           "influenza-a": ("INFLUENZA", "Influenza A is reported under the influenza indicator."),
           "influenza-b": ("INFLUENZA", "Influenza B is reported under the influenza indicator."),
           "sars-cov-2": ("COVID19", "SARS-CoV-2 is reported as COVID-19."),
           "sudan-ebolavirus": ("EVD", "Sudan virus disease is reported under Ebola virus disease."),
           "bundibugyo-ebolavirus": ("EVD", "Bundibugyo virus disease is reported under Ebola virus disease.")}


@lru_cache(maxsize=1)
def davt_list() -> list:
    try:
        with open(DATA, encoding="utf-8", newline="") as fh:
            return [r for r in csv.DictReader(fh, delimiter="\t")]
    except OSError:
        return []


def _clean(s) -> str:
    t = geoval.norm(str(s or "").replace("_", " "))
    return " ".join(w for w in t.split() if w not in ("virus", "disease", "fever", "the")) or t


def match_profile(prof: dict) -> dict:
    """{status: exact|alias|fuzzy|none, names: [DAVT names], indicator, score, rule}"""
    lst = davt_list()
    names = [r["sormas_disease"] for r in lst]
    pid = prof["id"]
    want = (prof.get("reporting") or {}).get("sormas_disease")
    status, hit, score, rule = "none", None, None, "No DAVT disease name fits this profile."
    if want and want in names:
        status, hit, score, rule = "exact", want, 100, "The profile names this SORMAS disease."
    elif pid in ALIASES and ALIASES[pid][0] in names:
        status, hit, score, rule = "alias", ALIASES[pid][0], 100, ALIASES[pid][1]
    else:
        best, bs = None, 0.0
        for cand in {prof.get("id"), prof.get("short"), prof.get("name")}:
            if not cand:
                continue
            for n in names:
                a, b = _clean(cand), _clean(n)
                s = geoval.score(a, b) if a[:4] == b[:4] else 0.0            # the first four letters must agree: 'mers cov' is not 'coronavirus'
                if s > bs:
                    best, bs = n, s
        if best and bs >= geoval.THRESHOLD:
            status, hit, score = ("exact" if bs >= 1.0 else "fuzzy"), best, round(bs * 100)
            rule = "The profile's name equals this SORMAS disease." if bs >= 1.0 else f"{round(bs * 100)} percent similar to the profile's name."
    if not hit:
        return {"status": "none", "names": [], "indicator": None, "score": None, "rule": rule}
    ind = next(r["indicator_code"] for r in lst if r["sormas_disease"] == hit)
    return {"status": status, "names": sorted({r["sormas_disease"] for r in lst if r["indicator_code"] == ind}), "indicator": ind, "score": score, "rule": rule}


def rows(run_profile: str | None) -> list:
    """GenomicDiseaseMap rows for every profile."""
    lst = davt_list()
    disp = {r["indicator_code"]: r["display_name"] for r in lst if r.get("display_name")}
    out = []
    for pid in pathogens.ids():
        d = dict(pathogens.load(pid).data, id=pid)
        m = match_profile(d)
        base = {"PathogenProfile": pid, "ProfileName": d.get("name") or pid, "IsRunProfile": pid == run_profile}
        if m["status"] == "none":
            out.append({**base, "SormasDisease": NOT_LISTED, "IndicatorCode": None, "DisplayName": None, "MatchStatus": "none", "MatchScore": None, "MatchRule": m["rule"],
                        "Suppressed": False, "Pooled": False, "Caveat": "DAVT has no disease name for this profile: do not guess one."})
            continue
        for n in m["names"]:
            out.append({**base, "SormasDisease": n, "IndicatorCode": m["indicator"], "DisplayName": disp.get(m["indicator"]) or None, "MatchStatus": m["status"],
                        "MatchScore": m["score"], "MatchRule": m["rule"], "Suppressed": False, "Pooled": False,
                        "Caveat": "An alias or wider reporting name: the profile is one cause within it." if m["status"] == "alias" else None})
    return out
