"""Decision-first landing summary derived only from already-built panel statuses and run QC."""
from __future__ import annotations

from collections import Counter

from . import common as C
from .common import ok, table_of


GATE_SWEEP = ((0.70, 10), (0.80, 10), (0.90, 10), (0.90, 20), (0.90, 50))


def _sweep(R):
    """How many genomes are usable at each of several QC gates, and how far the headline moves.

    The usable count is the denominator of nearly every other page. It is also a choice: completeness 0.9 and
    depth 20x are settings, not facts. Showing the same count at several gates is the cheapest honest way to
    say how much of the headline is the data and how much is the gate.
    """
    rows = []
    for completeness, depth in GATE_SWEEP:
        got = R.genome_ready(completeness=completeness, min_depth=depth)
        rows.append({"completeness": completeness, "depth": depth, "ready": got["ready"],
                     "assessed": got["assessed"], "total": got["total"], "rule": got.get("rule", "")})
    return rows


def p_gate_sensitivity(R):
    """Q29: how sensitive is the headline count to the gate it is counted at?"""
    pid, title = "gate_sensitivity", "How much of the headline is the data, and how much is the gate?"
    cap = ("The number of usable genomes recomputed at several completeness and depth gates. The gate this run "
           "uses is marked; the spread is what a different gate would do to every count built on it.")
    try:
        rows = _sweep(R)
    except TypeError:
        # genome_ready without overridable gates: say so rather than reporting one point as a sweep.
        return C.not_assessed(pid, title, "this build's readiness rule cannot be recomputed at another gate, so a sweep cannot be shown",
                              "setting: completeness and depth gates", cap)
    current = R.genome_ready()
    cur_c, cur_d = current.get("completeness"), current.get("min_depth")
    counts = [r["ready"] for r in rows]
    if not any(counts):
        return C.insufficient(pid, title, 0, 1, "no genome is usable at any of the gates tried, so there is nothing to compare", cap)
    bars, tab = [], []
    for r in rows:
        mark = " (this run)" if (abs(r["completeness"] - (cur_c or 0)) < 1e-9 and r["depth"] == cur_d) else ""
        label = f"{r['completeness']:.0%} complete, {r['depth']}x{mark}"
        bars.append({"label": label, "mean": r["ready"], "se": None, "n": r["assessed"]})
        tab.append([label, r["assessed"], r["ready"],
                    (round(100 * r["ready"] / r["assessed"], 1) if r["assessed"] else ""),
                    r["total"] - r["ready"]])
    spread = max(counts) - min(counts)
    base = next((r["ready"] for r in rows if abs(r["completeness"] - (cur_c or 0)) < 1e-9 and r["depth"] == cur_d), None)
    rule = str(current.get("rule", "") or "")
    depth_applied = bool(current.get("depth_applied"))
    note = f"Usable genomes range from {min(counts)} to {max(counts)} across these gates, a spread of {spread}. "
    if base is not None and max(counts):
        note += f"This run's gate gives {base}. "
    if not spread:
        note += ("The count did not move at all, which is itself the finding: either every genome sits well clear of these gates, or the gate being "
                 "varied is not the one doing the work. ")
        if not depth_applied:
            note += ("This run's sample table records no per-segment depth, so only the completeness gate was applied and the depth column of the sweep "
                     "changes nothing. ")
    elif not depth_applied:
        note += "Only the completeness gate was applied: this run's sample table records no per-segment depth. "
    if rule:
        note += f"The rule actually applied was: {rule}. "
    note += ("The gate is a setting, not a property of the samples: relaxing it admits genomes with more unread positions, which weakens every comparison "
             "downstream rather than adding information. The point of the sweep is to show whether a headline rests on the data or on where the line was drawn. "
             "A count that collapses between two neighbouring gates is a count to quote with its gate attached.")
    return ok(pid, title, cap, type="bars", rows=bars, unit="usable genomes",
              table=table_of(["Gate", "Assessed", "Usable", "Share %", "Not usable"], tab),
              sweep=rows, note=note)


def build(R, packs):
    statuses = (C.OK, C.INSUFFICIENT, C.NOT_ASSESSED)
    rows=[]; cats=["Available", "Insufficient", "Not assessed"]
    missing=Counter(); instructions={}
    for pack in packs:
        count=Counter()
        for panel in pack.get("panels",{}).values():
            st=panel.get("status")
            if st==C.OK: count["Available"]+=1
            elif st==C.INSUFFICIENT: count["Insufficient"]+=1
            else:
                count["Not assessed"]+=1
                setting=panel.get("setting") or panel.get("need") or "Required input not recorded"
                missing[setting]+=1
                instructions[setting]=panel.get("need") or panel.get("caption") or "Provide the input or enable the relevant analysis stage."
        rows.append({"group":pack.get("title",pack["id"]),"total":sum(count.values()),"parts":dict(count)})
    overall=Counter()
    for r in rows: overall.update(r["parts"])
    readiness=R.genome_ready()
    status_panel=ok("pack_status","Analysis availability by dashboard pack","How much of each pack can be computed from inputs currently present in this run.",type="stackpct",rows=rows,cats=cats,table=table_of(["Pack","Available","Insufficient","Not assessed","Panels"],[[r["group"],r["parts"].get(cats[0],0),r["parts"].get(cats[1],0),r["parts"].get(cats[2],0),r["total"]] for r in rows]),note="Available means computable, not independently validated. Insufficient means inputs exist but the data do not meet the panel's minimum. Not assessed means a required input or setting is absent.")
    ranked=sorted(missing,key=lambda k:(-missing[k],str(k)))[:20]
    how=ok("next_steps","What is missing and how to unlock it","A ranked list drawn from not-assessed panels; no speculative panel is added for unavailable data.",type="table",table=table_of(["Missing input / setting","Panels affected","What to do"],[[x,missing[x],instructions.get(x,"")] for x in ranked]),note="Ranked by the number of panels currently affected. An input listed here is required only for those analyses; it does not mean every run needs it.")
    usable=readiness["ready"]
    total=readiness["total"]
    assessed=readiness["assessed"]
    sequenced=sum(1 for r in R.table if any(C.num(r.get(f"completeness_{seg}")) is not None or C.num(r.get(f"mean_depth_{seg}")) is not None for seg in R.segments))
    called=sum(1 for r in R.table if not C.blank(r.get(R.lineage_field()[0])))
    steps=[{"label":"Cases in the sample table","n":total,"note":"one primary library each"},
           {"label":"Sequenced (any segment measured)","n":sequenced,"note":"has a completeness or depth value"},
           {"label":"Assessed against the gates","n":assessed,"note":"both measurements present"},
           {"label":f"Genome ready (≥{readiness['completeness']:.0%} complete, ≥{readiness['min_depth']}× depth)","n":usable},
           {"label":"With a lineage or group call","n":called}]
    genome_panel=ok("genome_readiness","How many samples are usable for genomic analysis",
        f"{usable} of {total} cases meet the current completeness and depth gate on at least one segment. Each bar is a share of the cases in the sample table.",
        type="funnel",steps=steps,
        table=table_of(["Step","Samples","Lost at this step"],[[st["label"],st["n"],("" if i==0 else steps[i-1]["n"]-st["n"])] for i,st in enumerate(steps)]),
        note="Operational readiness only: it is computed from this run's QC columns and is not a clinical or validated cut-off. A sample counted as sequenced may still have no usable genome.")
    tabs=[{"id":"overview","title":"Overview","question":"Which research analyses can this run currently support, and what is the most useful next input or workflow step?","informs":"Directs attention to evidence available now, limitations that block interpretation, and readiness for a full run.","limit":"Availability is not validation. A panel may be available but underpowered, exploratory or descriptive.","kpis":[C.kpi("Primary samples",total),C.kpi("Genome ready",usable,"meets current per-segment gates")],"panels":["genome_readiness","gate_sensitivity","pack_status","next_steps"]}]
    pack=C.pack_payload("overview","Research questions & readiness",tabs,{"genome_readiness":genome_panel,"gate_sensitivity":p_gate_sensitivity(R),"pack_status":status_panel,"next_steps":how},[])
    pack["tier"]="public"
    return pack
