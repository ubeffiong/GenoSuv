"""Decision-first landing summary derived only from already-built panel statuses and run QC."""
from __future__ import annotations

from collections import Counter

from . import common as C
from .common import ok, table_of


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
    tabs=[{"id":"overview","title":"Overview","question":"Which research analyses can this run currently support, and what is the most useful next input or workflow step?","informs":"Directs attention to evidence available now, limitations that block interpretation, and readiness for a full run.","limit":"Availability is not validation. A panel may be available but underpowered, exploratory or descriptive.","kpis":[C.kpi("Primary samples",total),C.kpi("Genome ready",usable,"meets current per-segment gates")],"panels":["genome_readiness","pack_status","next_steps"]}]
    pack=C.pack_payload("overview","Research questions & readiness",tabs,{"genome_readiness":genome_panel,"pack_status":status_panel,"next_steps":how},[])
    pack["tier"]="public"
    return pack
