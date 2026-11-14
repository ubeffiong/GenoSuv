"""TEST FIXTURE for the 'phylodynamics' dashboard pack: dashrun's rich synthetic results folder plus the outputs of the dating, BEAST and transmission steps.

NOT the pipeline's own outputs: the dated tree is the stand-in neighbour-joining tree rescaled by a fixed rate with the sample table's collection dates at the tips,
the BEAST files are canned numbers in the exact file formats of genosuv/beast.py and genosuv/beast_dta.py, and the transmission tables are made up. They exist so the
panels that need these files can be drawn and tested. Nothing here is real data and no result may be read from it.
"""
import csv
import json
import shutil
from collections import Counter
from pathlib import Path

import dashrun
from genosuv import metadata, phylo

CAV = "- Discrete-trait analysis describes where lineages were, CONDITIONAL on the places that were sampled. (test fixture text)\n"


def _w(path, cols, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def _dates(table):
    out = {}
    for r in metadata.read_tsv(table):
        d = phylo.decimal_year(r.get("collection_date", ""))
        if d:
            out[r["sample_id"]] = d[0]
    return out


def _timetree(res, seg, table, rate=0.02):
    """FIXTURE: a dated tree from the NJ stand-in (branch lengths are time, nodes dated bottom-up)."""
    root, nodes = phylo.parse_newick((res / "07_phylo" / f"{seg}.treefile").read_text())
    dts = _dates(table)
    date = {}
    for n in reversed(nodes):
        if not n.children:
            date[n.idx] = dts.get(n.name.split("|")[0], 2024.0)
        else:
            cd = [date[c.idx] for c in n.children]
            date[n.idx] = min(cd) - max(min(c.length or 0.0 for c in n.children) / rate, 0.08)
    kids = {n.idx: n for n in nodes}

    def nwk(n):
        L = max(0.0, date[n.idx] - date[n.parent.idx]) if n.parent is not None else 0.0
        lab = n.name if not n.children else f"NODE_{n.idx:07d}"
        body = (("(" + ",".join(nwk(c) for c in n.children) + ")") if n.children else "") + f"'{lab}'[&date={date[n.idx]:.4f}]:{L:.5f}"
        return body
    d = res / "20_treetime" / f"treetime_{seg}"
    d.mkdir(parents=True, exist_ok=True)
    (d / "timetree.nexus").write_text("#NEXUS\nBegin Trees;\n Tree tree1=" + nwk(root) + ";\nEnd;\n")
    rows = []
    for n in nodes:
        lab = n.name if not n.children else f"NODE_{n.idx:07d}"
        dd = date[n.idx]
        rows.append([lab, f"{int(dd)}-06-15", f"{dd:.4f}", f"{dd - 0.4:.4f}" if n.children else "", f"{dd + 0.2:.4f}" if n.children else ""])
    with open(d / "dates.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("#node\tdate\tnumeric date\tlower bound\tupper bound\n")
        fh.writelines("\t".join(r) + "\n" for r in rows)
    (d / "molecular_clock.txt").write_text(f"Root-Tip-Regression:\n --rate:\t{rate}\n --r^2:  \t0.31\n")
    return date[root.idx]


def _clusters(res, seg):
    out = {}
    for r in metadata.read_tsv(res / "08_clusters" / "clusters_all.tsv"):
        if r["genome"].endswith("|" + seg):
            out.setdefault(r["cluster"], []).append(r["genome"].split("|")[0])
    return {c: v for c, v in out.items() if len(v) >= 2}


def add_dating(res, table, seg="S"):
    root = _timetree(res, seg, table)
    _w(res / "20_treetime" / "treetime_summary.tsv", ["segment", "analysis", "status", "rate_subs_per_site_per_year", "r2", "time_tree_root_year", "time_tree_root_ci_low", "time_tree_root_ci_high"],
       [[seg, "TreeTime", "PARSED", 0.02, 0.31, f"{root:.3f}", f"{root - 0.6:.3f}", f"{root + 0.4:.3f}"], [seg, "agreement", "CHECKED", "", "", "", "", ""]])
    return root


def add_beast(res, table, seg="S", converged=True, with_dta=True):
    """Canned BEAST outputs in the exact formats; `converged` flips the skygrid and DTA flags."""
    bd = res / "23_beast"
    bd.mkdir(exist_ok=True)
    (bd / "beast_status.tsv").write_text("segment\tstatus\tn_dated\tn_dropped\tn_partial_dates\tmodel\tclock\tchain\tconverged\treason\n"
                                         f"{seg}\tdone\t74\t0\t0\tHKY\tstrict\t10000000\t{'yes' if converged else 'no'}\t\n")
    (bd / f"beast_{seg}_summary.json").write_text(json.dumps({"ok": True, "converged": converged, "verdict": ("ESS >= 200 for the key parameters" if converged else
                                                  "NOT CONVERGED: ESS below 200 for posterior. Do not interpret these numbers; run a longer chain.")}))
    sky = []
    for j in range(20):
        a = 2024.9 - j * 0.12
        sky.append([j + 1, round(j * 0.12, 4), round((j + 1) * 0.12, 4) if j < 19 else "older than the cutoff", 1.0, 10 ** (1.2 + 0.05 * j), 10 ** (1.0 + 0.05 * j), 10 ** (1.8 + 0.05 * j),
                    300, round(a, 3), round(a - 0.12, 3) if j < 19 else ""])
    _w(bd / f"beast_{seg}_skygrid.tsv", ["epoch", "years_before_latest_tip_from", "years_before_latest_tip_to", "log_popsize_mean", "popsize_median", "popsize_hpd_lower", "popsize_hpd_upper",
                                          "ess", "calendar_from", "calendar_to"], [r[:3] + [r[3], r[4], r[5], r[6], r[7], r[8], r[9]] for r in sky])
    _w(bd / f"beast_{seg}_summary.tsv", ["parameter", "mean", "median", "hpd95_lower", "hpd95_upper", "ess", "note"],
       [["posterior", "-1000", "-1000", "-1010", "-990", 500 if converged else 80, ""], ["tmrca_calendar_year", "2008.3", "2008.4", "2005.9", "2010.6", 400 if converged else 90, ""]])
    (bd / "DTA_CAVEATS.txt").write_text(CAV)
    if not with_dta:
        return
    cl = _clusters(res, seg)
    rows = {r["sample_id"]: r for r in metadata.read_tsv(table)}
    places = [p for p, n in Counter(r["state"] for r in rows.values() if r["state"]).most_common()]
    _w(bd / f"{seg}_dta_summary.tsv", ["status", "n_states", "n_tips", "bssvs", "chain_length", "ess_min", "ess_min_parameter", "converged", "notes"],
       [["done" if converged else "done_not_converged", len(places), 74, "yes", 10000000, 450 if converged else 60, "location.rates" if not converged else "posterior", "yes" if converged else "no", ""]])
    routes = []
    for i, a in enumerate(places):
        for b in places[i + 1:]:
            routes.append([a, b, 1.3 if i == 0 else 0.2, 0.4, 2.4, 0.9 if i == 0 else 0.3, 120.0 if i == 0 else 1.1, "yes" if i == 0 else "no"])
            routes.append([b, a, 0.1, 0.0, 0.5, 0.2, 0.8, "no"])
    _w(bd / f"{seg}_dta_routes.tsv", ["from", "to", "jumps_mean", "jumps_lo", "jumps_hi", "inclusion_posterior", "bayes_factor", "supported"], routes)
    nodes = [["root", "root", 2008.3, 2005.9, 2010.6, places[0], 0.82, ";".join(f"{p}:{0.82 if p == places[0] else round(0.18 / max(len(places) - 1, 1), 3)}" for p in places)]]
    crows = []
    for c, sids in sorted(cl.items()):
        top = Counter(rows[s]["state"] for s in sids if s in rows).most_common(1)[0][0]
        age = 2019.0 + (len(c) % 3)
        nodes.append([f"n_{c}", f"cluster:{c}", age, age - 1.2, age + 0.9, top, 0.9, f"{top}:0.9"])
        crows.append([c, len(sids), age, age - 1.2, age + 0.9, 0.97 if len(sids) > 8 else 0.4, 900])
    _w(bd / f"{seg}_dta_nodes.tsv", ["node", "kind", "age_mean", "age_lo", "age_hi", "location_top", "location_posterior", "location_probs"], nodes)
    _w(bd / f"{seg}_dta_clusters.tsv", ["cluster", "n_tips", "tmrca_mean", "tmrca_lo", "tmrca_hi", "monophyly_posterior", "n_trees"], crows)


def add_transmission(res, table):
    td = res / "24_transmission"
    td.mkdir(exist_ok=True)
    ids = [r["sample_id"] for r in metadata.read_tsv(table)][:12]
    _w(td / "transmission_links.tsv", ["segment", "method", "infectee", "infector", "probability", "best_for_infectee"],
       [["S", "transphylo", ids[i], ids[i + 1], 0.8, "yes"] for i in range(0, 8, 2)])
    _w(td / "transmission_summary.tsv", ["segment", "method", "parameter", "mean", "lower95", "upper95", "note"], [["S", "transphylo", "R", 1.1, 0.8, 1.4, "placeholder parameters"]])
    (td / "TRANSMISSION_CAVEATS.txt").write_text("HYPOTHESIS ONLY: Lassa is mostly rodent spillover. (test fixture text)\n")


def make_phylo_results(tmp: Path, variant: str = "converged", **kw) -> dict:
    """variant: converged | not_converged | no_dta | none (no dating, BEAST or transmission files at all)."""
    r = dashrun.make_results(tmp, **kw)
    res, table = r["results"], r["table"]
    # onset dates for most genomes (the base fixture has them for all): blank a share so availability is below 100%
    rows = metadata.read_tsv(table)
    for i, row in enumerate(sorted(rows, key=lambda x: x["sample_id"])):
        if i % 4 == 0:
            row["onset_date"] = ""
    metadata.write_tsv(rows, table)
    if variant != "none":
        add_dating(res, table)
        add_beast(res, table, converged=variant != "not_converged", with_dta=variant != "no_dta")
        add_transmission(res, table)
        params = json.loads((r["run"] / "params_used.json").read_text())
        params.update({"run_treetime": True, "cluster_snps": 8})
        (r["run"] / "params_used.json").write_text(json.dumps(params))
    return r


def clone(src: Path, dst: Path) -> Path:
    shutil.copytree(src, dst)
    return dst
