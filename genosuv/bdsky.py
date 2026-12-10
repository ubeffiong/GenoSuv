"""Birth-death skyline (BEAST2 BDSKY) support, model D2: prepare dated tips, and summarise a BDSKY log.  Exploratory.

Question: what effective reproduction number (Re) and sampling proportion do the dated sequences alone support, to set beside the
case-based Rt?

Scope, stated plainly.  BEAST2 and its BDSKY package are an OPTIONAL tool that is not installed with GenoSuv.  build_xml() writes the
model in the BEAST 2.7 / BDSKY 1.5 format used by the example files shipped inside the BDSKY package (BDSKY_sequential.xml), with
tip dates as a "date-forward" trait, so an analysis can be built without BEAUti.  THIS TEMPLATE HAS NOT BEEN RUN AGAINST BEAST2 IN THIS
BUILD: run it for a few thousand steps first, and treat a BEAST2 error as a template problem to report.  run_beast2() and analyse()
never raise for a missing tool or a failed run: the outcome is returned and written as a status.

  build_xml()  the BDSKY model: Re, becoming-uninfectious rate and sampling proportion piecewise constant over `intervals` equal slices
               of the origin; GTR+gamma sites; strict clock; priors stated below; optional sample-from-prior run.
  prepare()    chooses dated tips with the same rules as the skygrid step (REFUSES when too few tips are dated or the dates do not
               spread), and writes the tip dates in the form BEAUti's "date-forward" trait takes, plus a table of what was dropped.
  summarise()  reads a BDSKY log (Re, becoming-uninfectious rate, sampling proportion, origin, per interval), reports median and 95% HPD
               with the effective sample size, and says "not converged: do not interpret" when ESS < 200.

Re from sequences rests on the sampling model (how sampling relates to infection) and on the prior on the origin; neither can be checked
from the data, so a Re is only ever shown with those caveats, and never as a replacement for the case-based Rt.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path
from xml.sax.saxutils import quoteattr

import numpy as np

from . import beast
from .beast import ESS_MIN, hpd, read_log
from .beast import ess as _ess

COLUMN_KINDS = (("re", re.compile(r"(reproductiveNumber|Re)(_|\.|$)", re.I)),
                ("sampling_proportion", re.compile(r"samplingProportion", re.I)),
                ("become_uninfectious", re.compile(r"becomeUninfectiousRate|becomingUninfectious", re.I)),
                ("origin", re.compile(r"^origin(_|\.|$)", re.I)))
CAVEATS = ("Re from sequences depends on the sampling model and on the prior on the origin; neither is checked by the data.",
           "A skyline with many intervals and few tips returns the prior: compare the posterior to the prior before reading it.",
           "Not a replacement for the case-based Rt: set the two side by side.",
           "BEAST2 / BDSKY are not run by GenoSuv; this summary reads the log you produced.")


def prepare(aln: dict, dates: dict, min_dated: int = 20, min_span_days: float = 60.0, partial: str = "drop", exclude=None) -> dict:
    """Dated tips for a BDSKY analysis (stricter defaults than the skygrid: whole dates only, 20 tips, 60 days)."""
    prep = beast.prepare(aln, dates, "", min_dated, min_span_days, partial, exclude)
    prep["trait"] = ",".join(f"{t['taxon']}={t['date']}" for t in prep["tips"]) if prep["ready"] else ""
    return prep


def write_prepared(prep: dict, outdir) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    if prep["dropped"]:
        (out / "bdsky_dropped.tsv").write_text("taxon\tsample_id\treason\n" + "\n".join(
            f"{d['taxon']}\t{d['sample_id']}\t{d['reason']}" for d in prep["dropped"]) + "\n", encoding="utf-8")
    if not prep["ready"]:
        return {"status": "refused", "reason": prep["reason"]}
    (out / "bdsky_tip_dates.tsv").write_text("taxon\tdate_decimal_year\n" + "\n".join(
        f"{t['taxon']}\t{t['date']}" for t in prep["tips"]) + "\n", encoding="utf-8")
    (out / "bdsky_date_trait.txt").write_text(prep["trait"] + "\n", encoding="utf-8")
    return {"status": "ready", "tips": len(prep["tips"]), "span_days": prep.get("span_days")}


def summarise(log_path, burnin: float = 0.1) -> dict:
    cols = read_log(log_path) if Path(log_path).is_file() else {}
    if not cols:
        return {"status": "not_assessed", "need": "a BDSKY log from BEAST2 (the .log file), which is empty or unreadable"}
    n = len(next(iter(cols.values())))
    cut = int(n * burnin)
    if n - cut < 100:
        return {"status": "insufficient", "n": n - cut, "need": f"{n - cut} posterior samples after burn-in; at least 100 are needed"}
    rows = []
    for name, x in cols.items():
        kind = next((k for k, rx in COLUMN_KINDS if rx.search(name)), None)
        if kind is None:
            continue
        x = np.asarray(x[cut:], dtype=float)
        if np.ptp(x) == 0:
            continue
        lo, hi = hpd(x)
        e = _ess(x)
        rows.append({"parameter": name, "kind": kind, "median": round(float(np.median(x)), 4), "hpd_lower": round(lo, 4),
                     "hpd_upper": round(hi, 4), "ess": round(e, 1), "converged": bool(e >= ESS_MIN)})
    if not rows:
        return {"status": "not_assessed", "need": "no BDSKY parameters (reproductiveNumber, samplingProportion, ...) were found in this log"}
    bad = [r["parameter"] for r in rows if not r["converged"]]
    return {"status": "ok", "samples": n - cut, "rows": rows, "converged": not bad,
            "reading": "not converged: do not interpret (ESS below 200 for " + ", ".join(bad[:5]) + ")" if bad else "ESS at least 200 for every parameter",
            "caveats": list(CAVEATS)}


# ---------------------------------------------------------------- XML and running (BEAST2; not run in this build)
XML_DEFAULTS = dict(intervals=5, chain=20_000_000, sample_every=0, seed=1, infectious_days=7.0, origin_max=50.0,
                    re_prior_sd=1.25, sampling_alpha=1.0, sampling_beta=9.0, prior_only=False)
NAMESPACE = ("beast.pkgmgmt:beast.base.core:beast.base.inference:beast.base.evolution.alignment:beast.base.evolution.tree.coalescent:"
             "beast.base.util:beast.base.math:beast.evolution.nuc:beast.base.evolution.operator:beast.base.inference.operator:"
             "beast.base.evolution.sitemodel:beast.base.evolution.substitutionmodel:beast.base.evolution.likelihood:"
             "beast.base.evolution.speciation:beast.base.inference.parameter")


def build_xml(tips: list, prefix: str = "bdsky", **opt) -> str:
    """BEAST2 BDSKY XML for dated tips ([{taxon, seq, date}] as prepare() returns). Time unit: years.

    Priors (all stated in the file and in write_prepared's notes, and meant to be changed on purpose):
      Re ~ LogNormal(0, re_prior_sd); becoming-uninfectious rate ~ LogNormal(ln(365/infectious_days), 0.5);
      sampling proportion ~ Beta(sampling_alpha, sampling_beta); origin ~ Uniform(0, origin_max years).
    The becoming-uninfectious rate is only weakly identified by sequences, so its prior carries the assumed infectious period."""
    import math
    o = {**XML_DEFAULTS, **{k: v for k, v in opt.items() if v is not None}}
    if len(tips) < 3:
        raise ValueError("a birth-death skyline needs at least 3 dated tips")
    n = int(o["intervals"])
    chain = int(o["chain"])
    every = int(o["sample_every"]) or max(1, chain // 10000)
    delta = 365.0 / float(o["infectious_days"])
    last = max(t["date"] for t in tips)
    seqs = "\n".join(f'        <sequence id="seq_{i}" spec="Sequence" taxon={quoteattr(t["taxon"])} value={quoteattr(t["seq"])}/>'
                     for i, t in enumerate(tips))
    trait = ",".join(f"{t['taxon']}={t['date']}" for t in tips)
    f = prefix
    start_origin = round(max((last - min(t["date"] for t in tips)) * 1.5, 1.0), 3)
    prior_only = ' sampleFromPrior="true"' if o["prior_only"] else ""
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<!-- GenoSuv BDSKY analysis. Time unit: years; dates are decimal years (date-forward). Exploratory, not run against BEAST2 in the build that wrote this. -->
<!-- Priors: Re ~ LogNormal(0,{o['re_prior_sd']}); becomeUninfectiousRate ~ LogNormal(ln({delta:.3f}),0.5) (infectious period about {o['infectious_days']} days);
     samplingProportion ~ Beta({o['sampling_alpha']},{o['sampling_beta']}); origin ~ Uniform(0,{o['origin_max']}); {n} intervals. -->
<beast namespace="{NAMESPACE}" version="2.0">
    <data id="alignment" spec="Alignment" dataType="nucleotide" name="alignment">
{seqs}
    </data>
    <tree id="tree" spec="beast.base.evolution.tree.ClusterTree" clusterType="upgma">
        <trait id="dateTrait" spec="beast.base.evolution.tree.TraitSet" traitname="date-forward" value={quoteattr(trait)}>
            <taxa id="TaxonSet" spec="TaxonSet" alignment="@alignment"/>
        </trait>
        <taxonset idref="TaxonSet"/>
    </tree>
    <BirthDeathSkylineModel spec="bdsky.evolution.speciation.BirthDeathSkylineModel" id="birthDeath" tree="@tree">
        <parameter name="origin" id="origin" value="{start_origin}" lower="0."/>
        <parameter name="reproductiveNumber" id="reproductiveNumber" value="1.5" lower="0." dimension="{n}"/>
        <parameter name="becomeUninfectiousRate" id="becomeUninfectiousRate" value="{delta:.3f}" lower="0." dimension="1"/>
        <parameter name="samplingProportion" id="samplingProportion" value="0.05" lower="0." upper="1." dimension="{n}"/>
    </BirthDeathSkylineModel>
    <siteModel id="SiteModel" spec="SiteModel" gammaCategoryCount="4" proportionInvariant="@proportionInvariant">
        <parameter dimension="1" id="mutationRate" name="mutationRate" value="1.0"/>
        <parameter dimension="1" id="gammaShape" name="shape" value="0.5" lower="0.0" upper="1000.0"/>
        <substModel id="gtr" spec="GTR" rateAC="@rateAC" rateGT="@rateGT" rateAT="@rateAT" rateCG="@rateCG" rateCT="@rateCT">
            <parameter dimension="1" id="rateAG" lower="0.0" name="rateAG" value="1.0"/>
            <frequencies estimate="true" id="freqs" spec="Frequencies">
                <parameter name="frequencies" id="freqParameter" value="0.25" dimension="4" lower="0." upper="1."/>
            </frequencies>
        </substModel>
    </siteModel>
    <branchRateModel id="StrictClock" spec="beast.base.evolution.branchratemodel.StrictClockModel">
        <parameter dimension="1" id="clock.rate" name="clock.rate" value="0.001" lower="0." upper="100."/>
    </branchRateModel>
    <distribution id="posterior" spec="beast.base.inference.CompoundDistribution">
        <distribution id="prior" spec="beast.base.inference.CompoundDistribution">
            <distribution id="BDlikelihood" spec="beast.base.inference.CompoundDistribution">
                <distribution idref="birthDeath"/>
            </distribution>
            <distribution id="origin_Prior" x="@origin" spec="beast.base.inference.distribution.Prior">
                <distr spec="beast.base.inference.distribution.Uniform" lower="0." upper="{o['origin_max']}"/>
            </distribution>
            <distribution id="samplingProportion_prior" spec="beast.base.inference.distribution.Prior" x="@samplingProportion">
                <distr spec="beast.base.inference.distribution.Beta" alpha="{o['sampling_alpha']}" beta="{o['sampling_beta']}" offset="0."/>
            </distribution>
            <distribution id="reproductiveNumber_Prior" x="@reproductiveNumber" spec="beast.base.inference.distribution.Prior">
                <distr spec="beast.base.inference.distribution.LogNormalDistributionModel" M="0" S="{o['re_prior_sd']}"/>
            </distribution>
            <distribution id="becomeUninfectiousRate_Prior" x="@becomeUninfectiousRate" spec="beast.base.inference.distribution.Prior">
                <distr spec="beast.base.inference.distribution.LogNormalDistributionModel" M="{math.log(delta):.4f}" S="0.5"/>
            </distribution>
            <distribution id="clock_Prior" x="@clock.rate" spec="beast.base.inference.distribution.Prior">
                <distr spec="beast.base.inference.distribution.LogNormalDistributionModel" M="-6.9" S="1.5"/>
            </distribution>
        </distribution>
        <distribution id="jointTreeLikelihood" spec="beast.base.inference.CompoundDistribution">
            <distribution data="@alignment" id="treeLikelihood" spec="TreeLikelihood" tree="@tree" siteModel="@SiteModel" branchRateModel="@StrictClock"/>
        </distribution>
    </distribution>
    <run chainLength="{chain}" id="mcmc" spec="MCMC" storeEvery="{every}" distribution="@posterior"{prior_only}>
        <state id="state" storeEvery="{max(every * 10, 1)}">
            <stateNode idref="tree"/>
            <stateNode idref="origin"/>
            <stateNode idref="becomeUninfectiousRate"/>
            <stateNode idref="samplingProportion"/>
            <stateNode idref="reproductiveNumber"/>
            <stateNode idref="clock.rate"/>
            <stateNode idref="freqParameter"/>
            <stateNode idref="gammaShape"/>
            <parameter dimension="1" id="rateAC" lower="0.0" upper="100.0" name="stateNode" value="1.0"/>
            <parameter dimension="1" id="rateGT" lower="0.0" upper="100.0" name="stateNode" value="1.0"/>
            <parameter dimension="1" id="rateAT" lower="0.0" upper="100.0" name="stateNode" value="1.0"/>
            <parameter dimension="1" id="rateCG" lower="0.0" upper="100.0" name="stateNode" value="1.0"/>
            <parameter dimension="1" id="rateCT" lower="0.0" upper="100.0" name="stateNode" value="1.0"/>
            <parameter dimension="1" id="proportionInvariant" name="stateNode" value="0.1"/>
        </state>
        <operator id="becomeUninfectiousRate_scaler" spec="ScaleOperator" scaleFactor=".75" weight="10" parameter="@becomeUninfectiousRate"/>
        <operator id="sampling_scaler" spec="ScaleOperator" scaleFactor=".75" weight="10" parameter="@samplingProportion"/>
        <operator id="reproductiveNumber_scaler" spec="ScaleOperator" scaleFactor=".75" weight="10" parameter="@reproductiveNumber"/>
        <operator id="updown" spec="UpDownOperator" scaleFactor=".75" weight="10">
            <up idref="reproductiveNumber"/>
            <down idref="becomeUninfectiousRate"/>
        </operator>
        <operator id="orig_scaler" spec="ScaleOperator" scaleFactor=".75" weight="1" parameter="@origin"/>
        <operator id="tree_updown" spec="UpDownOperator" scaleFactor=".75" weight="10">
            <up idref="tree"/>
            <down idref="clock.rate"/>
        </operator>
        <operator id="clock.rate_Scaler" spec="ScaleOperator" scaleFactor=".75" weight="1" parameter="@clock.rate"/>
        <operator id="treeScaler_root" spec="ScaleOperator" scaleFactor=".75" weight="1" tree="@tree" degreesOfFreedom="1" scaleAllIndependently="false" rootOnly="true"/>
        <operator id="treeScaler" spec="ScaleOperator" scaleFactor=".75" weight="20" tree="@tree"/>
        <operator spec="Uniform" weight="40" tree="@tree"/>
        <operator spec="SubtreeSlide" weight="20" gaussian="true" size="1." tree="@tree"/>
        <operator id="narrow2" spec="Exchange" isNarrow="true" weight="10" tree="@tree"/>
        <operator id="wide2" spec="Exchange" isNarrow="false" weight="10" tree="@tree"/>
        <operator spec="WilsonBalding" weight="10" tree="@tree"/>
        <operator spec="ScaleOperator" scaleFactor=".75" weight=".2" parameter="@rateAC"/>
        <operator spec="ScaleOperator" scaleFactor=".75" weight=".2" parameter="@rateAT"/>
        <operator spec="ScaleOperator" scaleFactor=".75" weight=".2" parameter="@rateCG"/>
        <operator spec="ScaleOperator" scaleFactor=".75" weight=".2" parameter="@rateCT"/>
        <operator spec="ScaleOperator" scaleFactor=".75" weight=".2" parameter="@rateGT"/>
        <operator spec="ScaleOperator" scaleFactor=".75" weight=".2" parameter="@proportionInvariant"/>
        <operator id="gammaShapeScaler" spec="ScaleOperator" scaleFactor=".75" weight=".2" parameter="@gammaShape"/>
        <operator autoOptimize="true" delta="0.2" id="FrequenciesExchanger" integer="false" spec="DeltaExchangeOperator" weight="0.1" parameter="@freqParameter"/>
        <logger fileName="{f}.log" id="tiplog" logEvery="{every}" mode="autodetect" model="@posterior">
            <distribution idref="posterior" name="log"/>
            <log idref="BDlikelihood"/>
            <log idref="jointTreeLikelihood"/>
            <log id="TreeHeight" spec="beast.base.evolution.tree.TreeHeightLogger" tree="@tree"/>
            <log idref="origin"/>
            <log idref="clock.rate"/>
            <log idref="gammaShape"/>
            <log idref="reproductiveNumber"/>
            <log idref="becomeUninfectiousRate"/>
            <log idref="samplingProportion"/>
        </logger>
        <logger id="screenlog" logEvery="{every * 10}" mode="autodetect">
            <distribution idref="posterior" name="log"/>
            <log arg="@posterior" id="ESS.0" spec="util.ESS"/>
            <log idref="BDlikelihood"/>
            <log idref="jointTreeLikelihood"/>
        </logger>
    </run>
</beast>
"""


def find_beast2(name: str = "beast") -> str | None:
    """The BEAST2 launcher: GENOSUV_BEAST2_BIN directory, then PATH. A BEAST 1.10 `beast` is not accepted: it cannot read this XML."""
    env = os.environ.get("GENOSUV_BEAST2_BIN")
    if env and (Path(env) / name).exists():
        return str(Path(env) / name)
    return shutil.which(name + "2") or None


def run_beast2(xml: Path, outdir: Path, prefix: str, seed: int = 1, threads: int = 1, timeout: float | None = None,
               runner=subprocess.run) -> dict:
    """Run BEAST2 in outdir. Returns {ok, returncode, log_tail, error?}; never raises for a missing tool or a failed run."""
    exe = find_beast2()
    if not exe:
        return {"ok": False, "returncode": None,
                "error": "BEAST2 is not installed (set GENOSUV_BEAST2_BIN to its bin folder, or put `beast2` on PATH) with the BDSKY package"}
    outdir, xml = Path(outdir).resolve(), Path(xml).resolve()
    cmd = [exe, "-seed", str(int(seed)), "-overwrite", "-threads", str(int(threads)), str(xml)]
    try:
        p = runner(cmd, cwd=str(outdir), capture_output=True, text=True, timeout=timeout)
    except OSError as e:
        return {"ok": False, "returncode": None, "error": f"BEAST2 could not be started: {e}"}
    except subprocess.TimeoutExpired:
        return {"ok": False, "returncode": None, "error": f"BEAST2 did not finish within {timeout} seconds"}
    text = (p.stdout or "") + (p.stderr or "")
    (outdir / f"{prefix}.beast2.out").write_text(text, encoding="utf-8")
    res = {"ok": p.returncode == 0 and (outdir / f"{prefix}.log").exists(), "returncode": p.returncode, "log_tail": text[-1500:]}
    if not res["ok"]:
        res["error"] = "BEAST2 failed; the template has not been run against BEAST2 in the build that wrote it. See " + f"{prefix}.beast2.out"
    return res


XML_VALIDATION = ("NOT VALIDATED: the generated BEAST2 XML has never been run against BEAST2 and checked against a simulated truth "
                  "(genosuv/simulate.py). Treat any estimate as unchecked until a person has done that: see docs/MODEL_VALIDATION.md and tools/validate_bdsky.py.")


def analyse(aln_path, table_rows: list, outdir, prefix: str = "bdsky", run: bool = True, **opt) -> dict:
    """prepare -> XML -> BEAST2 -> summary. A refusal or failure is recorded in bdsky_status.json and returned; nothing raises for data."""
    import json

    from .seqio import read_fasta
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    dates = {r.get("sample_id"): (r.get("collection_date") or "") for r in table_rows if r.get("sample_id")}
    prep = prepare(read_fasta(aln_path), dates)
    got = write_prepared(prep, out)
    if got["status"] != "ready":
        res = {"status": "refused", "reason": got["reason"]}
    else:
        o = {k: opt[k] for k in opt if k in XML_DEFAULTS}
        xml = out / f"{prefix}.xml"
        xml.write_text(build_xml(prep["tips"], prefix, **o), encoding="utf-8")
        res = {"status": "xml_written", "xml": xml.name, "tips": got["tips"], "parameters": {**XML_DEFAULTS, **o}}
        if run:
            ran = run_beast2(xml, out, prefix, int(o.get("seed", 1)), runner=subprocess.run)
            if not ran["ok"]:
                res.update(status="failed", error=ran["error"], log_tail=ran.get("log_tail", ""))
            else:
                summ = summarise(out / f"{prefix}.log")
                res.update(status=summ["status"], summary={k: v for k, v in summ.items() if k != "rows"})
                if summ["status"] == "ok":
                    from . import metadata
                    metadata.write_tsv(summ["rows"], out / "bdsky_summary.tsv")
    res["xml_validation"] = XML_VALIDATION
    (out / "bdsky_status.json").write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    return res
