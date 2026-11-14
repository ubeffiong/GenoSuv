"""BEAST (1.10 / BEAST X) GMRF Skygrid phylodynamics, as an ALTERNATIVE to TreeTime.

What it does, per segment alignment:

  prepare()   tip dates from the sample table (decimal years). Full dates are exact; "YYYY-MM" and "YYYY" are either sampled
              within their month / year (policy "uncertainty") or the sample is left out and listed (policy "drop").
              REFUSES, in plain words, when too few tips are dated or the dates do not spread out in time. A refusal is
              written to a status table and never fails the run.
  build_xml() a BEAST 1.10-format XML: fixed empirical base frequencies, HKY or GTR + gamma(4) sites, strict or
              uncorrelated-lognormal relaxed clock, GMRF Skygrid coalescent tree prior.
  run()       runs `beast` (found via GENOSUV_BEAST, PATH, or the genosuv-beast conda env), optionally `treeannotator`.
  summarise() reads the BEAST log: posterior mean/median and 95% HPD, effective sample size (ESS), clock rate, root height as a
              calendar date, the skygrid population-size trajectory. ESS < 200 is flagged "not converged: do not interpret".

Optional place trait (setting beast_trait): a discrete-trait analysis with BSSVS and Markov jumps runs in the SAME chain; its summary is in
genosuv/beast_dta.py (files <SEG>_dta_routes/nodes/clusters/summary.tsv). It describes where lineages were among the SAMPLED places only.

What it is NOT: validated on real Lassa data; a statement that the dates carry a clock (check the root-to-tip clock-signal
result first: a rate and a root date from data without temporal signal come from the priors); a source of absolute population
sizes (the skygrid value is effective population size x generation time, in years; sampling is not random).

Default MCMC lengths are SMALL enough to finish in minutes and are NOT long enough for publication: BEAST's own ESS check in the
summary says whether a chain was long enough, and the usual answer for real data is "run it longer".
"""
from __future__ import annotations

import csv
import datetime as dt
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

from .phylo import decimal_year
from .seqio import read_fasta

ESS_MIN = 200
DEFAULTS = dict(model="HKY", clock="strict", grid_points=20, cutoff=0.0, chain=10_000_000, sample_every=0, seed=1, burnin=0.1,
                min_dated=10, min_span_days=30, partial="uncertainty", rate_prior="ctmc",
                trait="none", trait_min_tips=5, bssvs=True, jumps=True, dta_min_bf=3.0, clusters=None)
MODELS = ("HKY", "GTR")
CLOCKS = ("strict", "relaxed")
PARTIAL = ("uncertainty", "drop")


# ---------------------------------------------------------------- dates
def parse_tip_date(raw: str):
    """-> (decimal_year, uncertainty_years, precision) or None. precision: 'day' | 'month' | 'year'.

    uncertainty is the full width of the interval the true date can lie in (0 for a full date)."""
    s = (raw or "").strip()
    if not s:
        return None
    s = re.split(r"[T ]", s)[0]
    d = decimal_year(s)
    if d:
        return (d[0], 1 / 12 if d[1] else 0.0, "month" if d[1] else "day")
    m = re.fullmatch(r"(\d{4})", s)
    if m and 1800 <= int(m.group(1)) <= dt.date.today().year + 1:
        return (int(m.group(1)) + 0.5, 1.0, "year")
    return None


def prepare(aln: dict, dates: dict, segment: str = "", min_dated: int = 10, min_span_days: float = 30, partial: str = "uncertainty",
            exclude=None) -> dict:
    """Choose the tips that can go into BEAST. dates: sample_id or tip name -> date text.

    Returns {tips, dropped, ready, reason}. `tips`: [{taxon, sample_id, seq, date, uncertainty, precision}]."""
    if partial not in PARTIAL:
        raise ValueError(f"partial must be one of {PARTIAL}")
    tips, dropped = [], []
    for name, seq in aln.items():
        if exclude and exclude(name):
            continue
        sid = name.split("|")[0]
        p = parse_tip_date(dates.get(name) or dates.get(sid) or "")
        if p is None:
            dropped.append({"taxon": name, "sample_id": sid, "reason": "no usable collection date"})
            continue
        if p[2] != "day" and partial == "drop":
            dropped.append({"taxon": name, "sample_id": sid, "reason": f"only a {p[2]} is known and partial dates are set to be dropped"})
            continue
        tips.append({"taxon": name, "sample_id": sid, "seq": seq, "date": round(p[0], 5), "uncertainty": round(p[1], 5), "precision": p[2]})
    out = {"tips": tips, "dropped": dropped, "ready": True, "reason": "", "segment": segment}
    if len(tips) < min_dated:
        out.update(ready=False, reason=f"only {len(tips)} sequence(s) have a usable date (at least {min_dated} are needed for a dated analysis)")
        return out
    span = (max(t["date"] for t in tips) - min(t["date"] for t in tips)) * 365.25
    out["span_days"] = round(span, 1)
    if span < min_span_days:
        out.update(ready=False, reason=f"the collection dates span only {span:.0f} days (at least {min_span_days:.0f} are needed): "
                                       "with no spread in time the data cannot tell a clock rate from the prior")
    return out


# ---------------------------------------------------------------- XML
def _freqs(seqs) -> list:
    c = np.zeros(4)
    for s in seqs:
        u = s.upper()
        for i, b in enumerate("ACGT"):
            c[i] += u.count(b)
    if c.sum() == 0:
        return [0.25] * 4
    f = [round(float(x), 8) for x in c / c.sum()]
    f[int(np.argmax(f))] = round(1.0 - (sum(f) - max(f)), 8)       # BEAST insists the frequencies sum to 1: rounding must not break that
    return f


def auto_cutoff(tips: list, rate_guess: float = 1e-3) -> float:
    """Years before the latest sample at which the skygrid stops. Heuristic: the root must be younger than this or the likelihood is
    undefined. 2 x (largest pairwise distance / 2 / a rate of 1e-3 substitutions/site/year), but at least 3 x the sampling span and 5 years.
    It is only a starting guess: set it yourself when you know the age of the clade."""
    seqs = [t["seq"].upper() for t in tips]
    n = len(seqs)
    if n < 2:
        return 5.0
    idx = np.random.default_rng(1).choice(n, size=min(n, 30), replace=False)
    best = 0.0
    for a in idx:
        for b in idx:
            if a < b:
                x, y = seqs[a], seqs[b]
                diff = tot = 0
                for p, q in zip(x, y):
                    if p in "ACGT" and q in "ACGT":
                        tot += 1
                        diff += p != q
                if tot:
                    best = max(best, diff / tot)
    span = max(t["date"] for t in tips) - min(t["date"] for t in tips)
    return round(max(2 * best / 2 / rate_guess, 3 * span, 5.0), 1)


def _esc(s: str) -> str:
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;"))


def build_xml(tips: list, prefix: str = "beast", model: str = "HKY", clock: str = "strict", grid_points: int = 20, cutoff: float = 0.0,
              chain: int = 10_000_000, sample_every: int = 0, rate_prior: str = "ctmc", fixed_rate: float | None = None,
              trait: dict | None = None) -> str:
    """BEAST 1.10-format XML. `tips` as returned by prepare()['tips'].

    grid_points: number of skygrid population-size parameters N (N-1 transition points up to the cutoff; the last epoch is older than it).
    trait: optional discrete-trait analysis (see dta_trait()): {states, by_taxon, bssvs, jumps}. The trait is a second CTMC on the same tree
    (asymmetric rates, own strict clock), with BSSVS indicators when bssvs is on."""
    if model not in MODELS or clock not in CLOCKS:
        raise ValueError(f"model must be one of {MODELS} and clock one of {CLOCKS}")
    if len(tips) < 3:
        raise ValueError("BEAST needs at least three sequences")
    grid_points = int(grid_points)
    if not 3 <= grid_points <= 200:
        raise ValueError("grid_points must be between 3 and 200")
    chain = int(chain)
    sample_every = int(sample_every) or max(1, chain // 2000)
    maxd = max(t["date"] for t in tips)
    if not cutoff or cutoff <= 0:
        cutoff = auto_cutoff(tips)
    span = max(maxd - min(t["date"] for t in tips), 0.05)
    n = len(tips)
    ids = {t["taxon"]: f"t{i + 1}" for i, t in enumerate(tips)}     # XML-safe ids; the real names go in the label map
    fr = _freqs(t["seq"] for t in tips)
    L = []
    w = L.append
    w('<?xml version="1.0" standalone="yes"?>')
    w(f'<!-- Generated by GenoSuv (genosuv/beast.py). Tip dates in decimal years; skygrid cutoff {cutoff} years before the latest tip. -->')
    w("<beast>")
    w('  <taxa id="taxa">')
    for t in tips:
        unc = f' uncertainty="{t["uncertainty"]}"' if t["uncertainty"] else ""
        attr = f'<attr name="location">{_esc(trait["by_taxon"].get(t["taxon"]) or "?")}</attr>' if trait else ""
        w(f'    <taxon id="{ids[t["taxon"]]}"><date value="{t["date"]}" direction="forwards" units="years"{unc}/>{attr}</taxon>')
    w("  </taxa>")
    w('  <alignment id="alignment" dataType="nucleotide">')
    for t in tips:
        w(f'    <sequence><taxon idref="{ids[t["taxon"]]}"/>{t["seq"].upper()}</sequence>')
    w("  </alignment>")
    w('  <patterns id="patterns" from="1" strip="false"><alignment idref="alignment"/></patterns>')
    w('  <constantSize id="initialDemo" units="years"><populationSize><parameter id="initialDemo.popSize" value="%s"/></populationSize></constantSize>'
      % round(max(span / 2, 0.1), 4))
    w('  <coalescentSimulator id="startingTree"><taxa idref="taxa"/><constantSize idref="initialDemo"/></coalescentSimulator>')
    w('  <treeModel id="treeModel">')
    w('    <coalescentTree idref="startingTree"/>')
    w('    <rootHeight><parameter id="treeModel.rootHeight"/></rootHeight>')
    w('    <nodeHeights internalNodes="true"><parameter id="treeModel.internalNodeHeights"/></nodeHeights>')
    w('    <nodeHeights internalNodes="true" rootNode="true"><parameter id="treeModel.allInternalNodeHeights"/></nodeHeights>')
    uncertain = [t for t in tips if t["uncertainty"]]
    for t in uncertain:
        w(f'    <leafHeight taxon="{ids[t["taxon"]]}"><parameter id="age({ids[t["taxon"]]})"/></leafHeight>')
    w("  </treeModel>")
    # --- skygrid
    w(f'  <gmrfSkyGridLikelihood id="skygrid">')
    w(f'    <populationSizes><parameter id="skygrid.logPopSize" dimension="{grid_points}" value="1.0" lower="-Infinity" upper="Infinity"/></populationSizes>')
    w('    <precisionParameter><parameter id="skygrid.precision" value="0.1" lower="0.0"/></precisionParameter>')
    w(f'    <numGridPoints><parameter id="skygrid.numGridPoints" value="{grid_points - 1}.0"/></numGridPoints>')
    w(f'    <cutOff><parameter id="skygrid.cutOff" value="{cutoff}"/></cutOff>')
    w('    <populationTree><treeModel idref="treeModel"/></populationTree>')
    w("  </gmrfSkyGridLikelihood>")
    # --- clock
    if clock == "strict":
        w('  <strictClockBranchRates id="branchRates"><rate><parameter id="clock.rate" value="%s" lower="0.0"/></rate></strictClockBranchRates>'
          % (fixed_rate or 1e-3))
        rate_param = "clock.rate"
    else:
        w('  <discretizedBranchRates id="branchRates">')
        w('    <treeModel idref="treeModel"/>')
        w('    <distribution><logNormalDistributionModel meanInRealSpace="true">')
        w('      <mean><parameter id="ucld.mean" value="%s" lower="0.0"/></mean>' % (fixed_rate or 1e-3))
        w('      <stdev><parameter id="ucld.stdev" value="0.3333333333333333" lower="0.0"/></stdev>')
        w("    </logNormalDistributionModel></distribution>")
        w(f'    <rateCategories><parameter id="branchRates.categories" dimension="{2 * n - 2}" value="1"/></rateCategories>')
        w("  </discretizedBranchRates>")
        w('  <rateStatistic id="meanRate" name="meanRate" mode="mean" internal="true" external="true"><treeModel idref="treeModel"/>'
          '<discretizedBranchRates idref="branchRates"/></rateStatistic>')
        rate_param = "ucld.mean"
    # --- substitution model
    w('  <frequencyModel id="freqModel" dataType="nucleotide"><frequencies><parameter id="frequencies" value="%s"/></frequencies></frequencyModel>'
      % " ".join(str(x) for x in fr))
    if model == "HKY":
        w('  <HKYModel id="subst"><frequencies><frequencyModel idref="freqModel"/></frequencies><kappa><parameter id="kappa" value="2.0" lower="0.0"/></kappa></HKYModel>')
    else:
        w('  <gtrModel id="subst"><frequencies><frequencyModel idref="freqModel"/></frequencies>')
        for r in ("ac", "ag", "at", "cg", "gt"):
            w(f'    <rate{r.upper()}><parameter id="{r}" value="1.0" lower="0.0"/></rate{r.upper()}>')
        w("  </gtrModel>")
    w('  <siteModel id="siteModel"><substitutionModel>' + ('<HKYModel idref="subst"/>' if model == "HKY" else '<gtrModel idref="subst"/>') +
      '</substitutionModel><gammaShape gammaCategories="4"><parameter id="alpha" value="0.5" lower="0.0"/></gammaShape></siteModel>')
    w('  <treeLikelihood id="treeLikelihood" useAmbiguities="false"><patterns idref="patterns"/><treeModel idref="treeModel"/>'
      '<siteModel idref="siteModel"/>' + ('<strictClockBranchRates idref="branchRates"/>' if clock == "strict" else '<discretizedBranchRates idref="branchRates"/>')
      + "</treeLikelihood>")
    if trait:
        K = len(trait["states"])
        R = K * (K - 1)
        w('  <generalDataType id="location.dataType">')
        for st in trait["states"]:
            w(f'    <state code="{_esc(st)}"/>')
        w("  </generalDataType>")
        w('  <attributePatterns id="location.pattern" attribute="location"><taxa idref="taxa"/><generalDataType idref="location.dataType"/></attributePatterns>')
        w('  <strictClockBranchRates id="location.branchRates"><rate><parameter id="location.clock.rate" value="1.0" lower="0.0"/></rate></strictClockBranchRates>')
        w(f'  <frequencyModel id="location.frequencyModel"><generalDataType idref="location.dataType"/><frequencies><parameter id="location.frequencies" dimension="{K}" value="{" ".join([repr(1 / K)] * K)}"/></frequencies></frequencyModel>')
        tag = "svsComplexSubstitutionModel" if trait["bssvs"] else "complexSubstitutionModel"
        w(f'  <{tag} id="location.model"><rootFrequencies><frequencyModel idref="location.frequencyModel"/></rootFrequencies>'
          f'<rates><parameter id="location.rates" dimension="{R}" value="1.0" lower="0.0"/></rates>'
          + (f'<rateIndicator><parameter id="location.indicators" dimension="{R}" value="1.0"/></rateIndicator>' if trait["bssvs"] else "") + f'</{tag}>')
        w(f'  <siteModel id="location.siteModel"><substitutionModel><{tag} idref="location.model"/></substitutionModel></siteModel>')
        if trait["bssvs"]:
            w(f'  <sumStatistic id="location.nonZeroRates" elementwise="true"><parameter idref="location.indicators"/></sumStatistic>')
        if trait["jumps"]:
            w('  <markovJumpsTreeLikelihood id="location.treeLikelihood" stateTagName="location.states" useUniformization="true" numberOfSimulants="1" saveCompleteHistory="true" logCompleteHistory="true">')
            w('    <attributePatterns idref="location.pattern"/><treeModel idref="treeModel"/><siteModel idref="location.siteModel"/><strictClockBranchRates idref="location.branchRates"/>')
            w(f'    <frequencyModel idref="location.frequencyModel"/>')
            w("  </markovJumpsTreeLikelihood>")
        else:
            w('  <ancestralTreeLikelihood id="location.treeLikelihood" stateTagName="location.states" useMAP="false" returnML="true">')
            w('    <attributePatterns idref="location.pattern"/><treeModel idref="treeModel"/><siteModel idref="location.siteModel"/><strictClockBranchRates idref="location.branchRates"/>')
            w(f'    <frequencyModel idref="location.frequencyModel"/>')
            w("  </ancestralTreeLikelihood>")
    # --- operators
    slide = round(max(span / 10, 0.05), 4)
    w('  <operators id="operators" optimizationSchedule="default">')
    if model == "HKY":
        w('    <scaleOperator scaleFactor="0.75" weight="0.1"><parameter idref="kappa"/></scaleOperator>')
    else:
        for r in ("ac", "ag", "at", "cg", "gt"):
            w(f'    <scaleOperator scaleFactor="0.75" weight="0.1"><parameter idref="{r}"/></scaleOperator>')
    w('    <scaleOperator scaleFactor="0.75" weight="0.1"><parameter idref="alpha"/></scaleOperator>')
    if fixed_rate is None:
        w(f'    <scaleOperator scaleFactor="0.75" weight="3.0"><parameter idref="{rate_param}"/></scaleOperator>')
    if clock == "relaxed":
        w('    <scaleOperator scaleFactor="0.75" weight="3.0"><parameter idref="ucld.stdev"/></scaleOperator>')
        w('    <swapOperator size="1" weight="10.0" autoOptimize="false"><parameter idref="branchRates.categories"/></swapOperator>')
        w('    <uniformIntegerOperator weight="10.0"><parameter idref="branchRates.categories"/></uniformIntegerOperator>')
    w(f'    <subtreeSlide size="{slide}" gaussian="true" weight="30.0"><treeModel idref="treeModel"/></subtreeSlide>')
    w('    <narrowExchange weight="30.0"><treeModel idref="treeModel"/></narrowExchange>')
    w('    <wideExchange weight="3.0"><treeModel idref="treeModel"/></wideExchange>')
    w('    <wilsonBalding weight="3.0"><treeModel idref="treeModel"/></wilsonBalding>')
    w('    <scaleOperator scaleFactor="0.75" weight="3.0"><parameter idref="treeModel.rootHeight"/></scaleOperator>')
    w('    <uniformOperator weight="30.0"><parameter idref="treeModel.internalNodeHeights"/></uniformOperator>')
    w('    <gmrfGridBlockUpdateOperator scaleFactor="1.0" weight="10.0"><gmrfSkyrideLikelihood idref="skygrid"/></gmrfGridBlockUpdateOperator>')
    w('    <scaleOperator scaleFactor="0.75" weight="1.0"><parameter idref="skygrid.precision"/></scaleOperator>')
    for t in uncertain:
        w(f'    <uniformOperator weight="1.0"><parameter idref="age({ids[t["taxon"]]})"/></uniformOperator>')
    if trait:
        w('    <scaleOperator scaleFactor="0.75" weight="1.0"><parameter idref="location.clock.rate"/></scaleOperator>')
        w('    <scaleOperator scaleFactor="0.75" weight="%s"><parameter idref="location.rates"/></scaleOperator>' % ("10.0" if trait["bssvs"] else "30.0"))
        if trait["bssvs"]:
            w('    <bitFlipInSubstitutionModelOperator scaleFactor="0.75" weight="10.0"><svsComplexSubstitutionModel idref="location.model"/></bitFlipInSubstitutionModelOperator>')
    w("  </operators>")
    # --- MCMC
    w(f'  <mcmc id="mcmc" chainLength="{chain}" autoOptimize="true" operatorAnalysis="{prefix}.ops">')
    w('    <posterior id="posterior">')
    w('      <prior id="prior">')
    if model == "HKY":
        w('        <logNormalPrior mean="1.0" stdev="1.25" offset="0.0" meanInRealSpace="false"><parameter idref="kappa"/></logNormalPrior>')
    else:
        for r in ("ac", "ag", "at", "cg", "gt"):
            w(f'        <gammaPrior shape="0.05" scale="10.0" offset="0.0"><parameter idref="{r}"/></gammaPrior>')
    w('        <exponentialPrior mean="0.5" offset="0.0"><parameter idref="alpha"/></exponentialPrior>')
    if fixed_rate is None:
        if rate_prior == "ctmc":
            w(f'        <ctmcScalePrior><ctmcScale><parameter idref="{rate_param}"/></ctmcScale><treeModel idref="treeModel"/></ctmcScalePrior>')
        else:
            w(f'        <oneOnXPrior><parameter idref="{rate_param}"/></oneOnXPrior>')
    if clock == "relaxed":
        w('        <exponentialPrior mean="0.3333333333333333" offset="0.0"><parameter idref="ucld.stdev"/></exponentialPrior>')
    w('        <gammaPrior shape="0.001" scale="1000.0" offset="0.0"><parameter idref="skygrid.precision"/></gammaPrior>')
    w('        <gmrfSkyGridLikelihood idref="skygrid"/>')
    if trait:
        w('        <gammaPrior shape="0.001" scale="1000.0" offset="0.0"><parameter idref="location.clock.rate"/></gammaPrior>')
        w('        <gammaPrior shape="1.0" scale="1.0" offset="0.0"><parameter idref="location.rates"/></gammaPrior>')
        if trait["bssvs"]:
            K = len(trait["states"])
            w(f'        <poissonPrior mean="{math.log(2)}" offset="{K - 1}"><statistic idref="location.nonZeroRates"/></poissonPrior>')
    for t in uncertain:
        # the leaf's age (time before its nominal date) may move within the interval the real date lies in
        w(f'        <uniformPrior lower="{-t["uncertainty"] / 2}" upper="{t["uncertainty"] / 2}"><parameter idref="age({ids[t["taxon"]]})"/></uniformPrior>')
    w("      </prior>")
    w('      <likelihood id="likelihood"><treeLikelihood idref="treeLikelihood"/>' + ('<markovJumpsTreeLikelihood idref="location.treeLikelihood"/>' if trait and trait["jumps"] else '<ancestralTreeLikelihood idref="location.treeLikelihood"/>' if trait else '') + '</likelihood>')
    w("    </posterior>")
    w("    <operators idref=\"operators\"/>")
    w(f'    <log id="screenLog" logEvery="{max(sample_every * 10, 1)}"><column label="Posterior" dp="4" width="12"><posterior idref="posterior"/></column>'
      f'<column label="Root height" sf="6" width="12"><parameter idref="treeModel.rootHeight"/></column></log>')
    w(f'    <log id="fileLog" logEvery="{sample_every}" fileName="{prefix}.log" overwrite="true">')
    w('      <posterior idref="posterior"/><prior idref="prior"/><likelihood idref="likelihood"/>')
    w('      <parameter idref="treeModel.rootHeight"/>')
    w('      <parameter idref="skygrid.precision"/><parameter idref="skygrid.logPopSize"/>')
    if model == "HKY":
        w('      <parameter idref="kappa"/>')
    else:
        for r in ("ac", "ag", "at", "cg", "gt"):
            w(f'      <parameter idref="{r}"/>')
    w('      <parameter idref="alpha"/>')
    w(f'      <parameter idref="{rate_param}"/>' if clock == "strict" else '      <parameter idref="ucld.mean"/><parameter idref="ucld.stdev"/><rateStatistic idref="meanRate"/>')
    w('      <treeLikelihood idref="treeLikelihood"/><gmrfSkyGridLikelihood idref="skygrid"/>')
    if trait:
        w('      <parameter idref="location.clock.rate"/><parameter idref="location.rates"/>')
        if trait["bssvs"]:
            w('      <parameter idref="location.indicators"/><sumStatistic idref="location.nonZeroRates"/>')
        w('      ' + ('<markovJumpsTreeLikelihood idref="location.treeLikelihood"/>' if trait["jumps"] else '<ancestralTreeLikelihood idref="location.treeLikelihood"/>'))
    w("    </log>")
    if trait and trait["jumps"]:
        w(f'    <log id="historyLog" logEvery="{sample_every}" fileName="{prefix}.history" overwrite="true"><completeHistoryLogger><markovJumpsTreeLikelihood idref="location.treeLikelihood"/></completeHistoryLogger></log>')
    w(f'    <logTree id="treeFileLog" logEvery="{sample_every}" nexusFormat="true" fileName="{prefix}.trees" sortTranslationTable="true">')
    w('      <treeModel idref="treeModel"/>')
    if clock == "relaxed":
        w('      <trait name="rate" tag="rate"><discretizedBranchRates idref="branchRates"/></trait>')
    if trait:
        w('      <trait name="location.states" tag="location">' + ('<markovJumpsTreeLikelihood idref="location.treeLikelihood"/>' if trait["jumps"] else '<ancestralTreeLikelihood idref="location.treeLikelihood"/>') + '</trait>')
    w('      <posterior idref="posterior"/>')
    w("    </logTree>")
    w("  </mcmc>")
    w('  <report><property name="timer"><mcmc idref="mcmc"/></property></report>')
    w("</beast>")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------- running BEAST
def find_beast(name: str = "beast") -> str | None:
    """The BEAST (or treeannotator) launcher: env GENOSUV_BEAST_BIN dir, PATH, then the genosuv-beast conda env."""
    cands = []
    env = os.environ.get("GENOSUV_BEAST_BIN")
    if env:
        cands.append(Path(env) / name)
    w = shutil.which(name)
    if w:
        return w
    home = Path(os.environ.get("GENOSUV_HOME") or (Path.home() / ".genosuv"))
    cands += [home / "envs" / "genosuv-beast" / "bin" / name, Path.home() / ".genosuv" / "envs" / "genosuv-beast" / "bin" / name]
    for c in cands:
        if c.exists():
            return str(c)
    return None


def _beast_env(exe: str) -> dict:
    """Environment for the launcher: its own bin directory first on PATH, so the `java` of the same conda env is found."""
    env = dict(os.environ)
    bindir = str(Path(exe).resolve().parent)
    env["PATH"] = bindir + os.pathsep + env.get("PATH", "")
    return env


def run_beast(xml: Path, outdir: Path, prefix: str, seed: int = 1, threads: int = 1, timeout: float | None = None, runner=subprocess.run) -> dict:
    """Run BEAST in `outdir` (so its files land there). Returns {ok, returncode, log_tail}.

    BEAST 1.10 needs the native BEAGLE library: its pure-Java fallback cannot compute likelihoods ("getSiteLogLikelihoods not implemented").
    beagle-lib 4.2.0 from bioconda was built with AVX-512 instructions and dies with SIGILL on CPUs without them (seen on an Intel 13th-gen
    laptop, in WSL); beagle-lib 4.0.1 runs there. containers/env/phylodyn.yml pins 4.0.1; the message below says so when it happens."""
    exe = find_beast("beast")
    if not exe:
        return {"ok": False, "returncode": None, "error": "BEAST is not installed (conda package 'beast'; see containers/env/phylodyn.yml)"}
    outdir, xml = Path(outdir).resolve(), Path(xml).resolve()
    cmd = [exe, "-seed", str(int(seed)), "-overwrite", "-threads", str(int(threads)), str(xml)]
    p = runner(cmd, cwd=str(outdir), capture_output=True, text=True, timeout=timeout, env=_beast_env(exe))
    text = (p.stdout or "") + (p.stderr or "")
    (outdir / f"{prefix}.beast.out").write_text(text, encoding="utf-8")
    res = {"ok": p.returncode == 0 and (outdir / f"{prefix}.log").exists(), "returncode": p.returncode, "log_tail": text[-1500:]}
    if p.returncode != 0 and re.search(r"SIGILL|libhmsbeagle", text):
        for f in list(outdir.glob("core.*")) + list(outdir.glob("hs_err_pid*.log")):
            f.unlink(missing_ok=True)
        res["error"] = ("BEAST's BEAGLE library crashed with an illegal instruction (it was built for a newer CPU than this one). "
                        "Install beagle-lib 4.0.1 in the BEAST environment: conda install -c bioconda beagle-lib=4.0.1")
    return res


def run_treeannotator(trees: Path, out: Path, burnin_trees: int, runner=subprocess.run) -> dict:
    exe = find_beast("treeannotator")
    if not exe:
        return {"ok": False, "error": "treeannotator not found"}
    p = runner([exe, "-burninTrees", str(int(burnin_trees)), "-heights", "median", str(trees), str(out)], capture_output=True, text=True, env=_beast_env(exe))
    return {"ok": p.returncode == 0 and Path(out).exists(), "returncode": p.returncode}


# ---------------------------------------------------------------- log statistics (own implementation, checked in tests)
def read_log(path) -> dict:
    """BEAST log -> {column: np.array}. Comment lines start with '#'."""
    cols, rows = None, []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if cols is None:
            cols = parts
            continue
        if len(parts) != len(cols):
            continue                       # a partly written last line
        try:
            rows.append([float(x) for x in parts])
        except ValueError:
            continue
    if not cols or not rows:
        return {}
    a = np.array(rows)
    return {c: a[:, i] for i, c in enumerate(cols)}


def ess(x) -> float:
    """Effective sample size from the integrated autocorrelation time (Tracer's initial-positive-sequence idea: sum
    autocorrelations until the first non-positive value). Returns 0 for a constant or too-short series."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 8:
        return 0.0
    x = x - x.mean()
    var = float(np.dot(x, x) / n)
    if var <= 0:
        return 0.0
    # autocovariance by FFT
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n] / n
    rho = ac / ac[0]
    tau = 1.0
    for k in range(1, n):
        if rho[k] <= 0:
            break
        tau += 2 * rho[k]
    return float(max(min(n / tau, n), 1.0))


def hpd(x, mass: float = 0.95) -> tuple:
    """Shortest interval holding `mass` of the samples."""
    s = np.sort(np.asarray(x, float))
    n = len(s)
    if n == 0:
        return (float("nan"), float("nan"))
    k = max(int(math.ceil(mass * n)), 1)
    if k >= n:
        return (float(s[0]), float(s[-1]))
    w = s[k - 1:] - s[:n - k + 1]
    i = int(np.argmin(w))
    return (float(s[i]), float(s[i + k - 1]))


def _stat(x) -> dict:
    lo, hi = hpd(x)
    e = ess(x)
    return {"mean": float(np.mean(x)), "median": float(np.median(x)), "hpd_lower": lo, "hpd_upper": hi, "ess": round(e, 1)}


def summarise(log_path, tips: list | None = None, burnin: float = 0.1, cutoff: float | None = None, grid_points: int | None = None,
              max_date: float | None = None) -> dict:
    """Posterior summary from a BEAST log. `max_date`: decimal year of the latest tip (to turn heights into dates)."""
    cols = read_log(log_path)
    if not cols:
        return {"ok": False, "reason": "the BEAST log is empty or unreadable"}
    n_all = len(next(iter(cols.values())))
    drop = int(n_all * burnin)
    c = {k: v[drop:] for k, v in cols.items()}
    n = len(next(iter(c.values())))
    if n < 10:
        return {"ok": False, "reason": f"only {n} samples after burn-in: the chain was too short to summarise"}
    if max_date is None and tips:
        max_date = max(t["date"] for t in tips)
    params = {}
    for name, v in c.items():
        if name == "state" or name.startswith("skygrid.logPopSize"):
            continue
        params[name] = _stat(v)
    out = {"ok": True, "samples_after_burnin": n, "burnin_fraction": burnin, "parameters": params}
    rate = next((k for k in ("clock.rate", "meanRate", "ucld.mean") if k in c), None)
    if rate:
        out["clock_rate"] = dict(params[rate], name=rate, unit="substitutions/site/year")
    if "treeModel.rootHeight" in c and max_date:
        h = c["treeModel.rootHeight"]
        lo, hi = hpd(h)
        out["tmrca"] = {"mean_year": max_date - float(np.mean(h)), "median_year": max_date - float(np.median(h)),
                        "hpd_lower_year": max_date - hi, "hpd_upper_year": max_date - lo, "ess": params["treeModel.rootHeight"]["ess"],
                        "root_height_mean_years": float(np.mean(h))}
    pop = sorted((k for k in c if k.startswith("skygrid.logPopSize")), key=lambda k: int(re.sub(r"\D", "", k.split("logPopSize")[1]) or 0))
    traj = []
    if pop and cutoff:
        N = len(pop)
        step = cutoff / max(N - 1, 1)
        for j, k in enumerate(pop):
            lo, hi = hpd(np.exp(c[k]))
            row = {"epoch": j + 1, "years_before_latest_tip_from": round(j * step, 4),
                   "years_before_latest_tip_to": round((j + 1) * step, 4) if j < N - 1 else "older than the cutoff",
                   "log_popsize_mean": float(np.mean(c[k])), "popsize_median": float(np.median(np.exp(c[k]))), "popsize_hpd_lower": lo,
                   "popsize_hpd_upper": hi, "ess": round(ess(c[k]), 1)}
            if max_date:
                row["calendar_from"] = round(max_date - j * step, 3)
                row["calendar_to"] = round(max_date - (j + 1) * step, 3) if j < N - 1 else ""
            traj.append(row)
    out["skygrid"] = traj
    ess_vals = {k: v["ess"] for k, v in params.items() if k in ("posterior", "likelihood", "prior", "treeModel.rootHeight", rate, "skygrid.precision") and k}
    low = sorted(k for k, v in ess_vals.items() if v < ESS_MIN)
    out["converged"] = not low
    out["low_ess"] = low
    out["verdict"] = ("ESS >= %d for the key parameters" % ESS_MIN if not low else
                      "NOT CONVERGED: ESS below %d for %s. Do not interpret these numbers; run a longer chain." % (ESS_MIN, ", ".join(low)))
    return out


def write_summary(res: dict, outdir: Path, prefix: str):
    """Tidy outputs: <prefix>_summary.tsv (parameters), <prefix>_skygrid.tsv, <prefix>_summary.json."""
    import json
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / f"{prefix}_summary.json").write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    if not res.get("ok"):
        return
    with open(outdir / f"{prefix}_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["parameter", "mean", "median", "hpd95_lower", "hpd95_upper", "ess", "note"])
        for k, v in res["parameters"].items():
            w.writerow([k, f"{v['mean']:.6g}", f"{v['median']:.6g}", f"{v['hpd_lower']:.6g}", f"{v['hpd_upper']:.6g}", v["ess"],
                        "ESS<%d: not converged" % ESS_MIN if v["ess"] < ESS_MIN else ""])
        if "tmrca" in res:
            t = res["tmrca"]
            w.writerow(["tmrca_calendar_year", f"{t['mean_year']:.4f}", f"{t['median_year']:.4f}", f"{t['hpd_lower_year']:.4f}", f"{t['hpd_upper_year']:.4f}", t["ess"],
                        "root date = latest tip minus root height"])
    if res.get("skygrid"):
        keys = list(res["skygrid"][0].keys())
        with open(outdir / f"{prefix}_skygrid.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(res["skygrid"])


STATUS_COLS = ["segment", "status", "n_dated", "n_dropped", "n_partial_dates", "model", "clock", "chain", "converged", "reason"]


def append_status(path, **row):
    path = Path(path)
    new = not path.exists()
    with open(path, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=STATUS_COLS, delimiter="\t", extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in STATUS_COLS})


def analyse_segment(aln_path, table_rows: list, outdir, segment: str, status_path=None, exclude=None, run: bool = True, treeannotate: bool = True, **opt) -> dict:
    """prepare -> XML -> BEAST -> summary for one alignment. Never raises for a data reason: a refusal or failure is recorded."""
    o = dict(DEFAULTS, **{k: v for k, v in opt.items() if v is not None})
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    status_path = Path(status_path or outdir / "beast_status.tsv")
    prefix = f"beast_{segment}" if segment else "beast"
    dates = {r.get("sample_id"): (r.get("collection_date") or "").strip() for r in table_rows if r.get("sample_id")}
    prep = prepare(read_fasta(aln_path), dates, segment, o["min_dated"], o["min_span_days"], o["partial"], exclude)
    base = dict(segment=segment, n_dated=len(prep["tips"]), n_dropped=len(prep["dropped"]),
                n_partial_dates=sum(1 for t in prep["tips"] if t["precision"] != "day"), model=o["model"], clock=o["clock"], chain=o["chain"])
    if prep["dropped"]:
        with open(outdir / f"{prefix}_dropped.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["taxon", "sample_id", "reason"], delimiter="\t")
            w.writeheader()
            w.writerows(prep["dropped"])
    if not prep["ready"]:
        append_status(status_path, status="refused", reason=prep["reason"], **base)
        return {"status": "refused", "reason": prep["reason"]}
    cutoff = o["cutoff"] or auto_cutoff(prep["tips"])
    trait, dta_note = None, ""
    if o["trait"] and o["trait"] != "none":
        from . import beast_dta
        tr = beast_dta.dta_trait(prep["tips"], table_rows, o["trait"], int(o["trait_min_tips"]), bool(o["bssvs"]), bool(o["jumps"]))
        if tr["ready"]:
            trait = tr
        else:
            dta_note = tr["reason"]
            beast_dta.write_dta({"status": "not_run", "notes": dta_note}, outdir, segment)
    xml = build_xml(prep["tips"], prefix, o["model"], o["clock"], o["grid_points"], cutoff, o["chain"], o["sample_every"], o["rate_prior"], trait=trait)
    (outdir / f"{prefix}.xml").write_text(xml, encoding="utf-8")
    with open(outdir / f"{prefix}_tips.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["taxon", "sample_id", "date", "uncertainty_years", "precision"])
        for t in prep["tips"]:
            w.writerow([t["taxon"], t["sample_id"], t["date"], t["uncertainty"], t["precision"]])
    if not run:
        append_status(status_path, status="xml_only", reason="XML written, BEAST not run", **base)
        return {"status": "xml_only", "xml": str(outdir / f"{prefix}.xml")}
    r = run_beast(outdir / f"{prefix}.xml", outdir, prefix, o["seed"])
    if not r["ok"]:
        msg = r.get("error") or f"BEAST stopped with exit code {r.get('returncode')}: " + (r.get("log_tail") or "")[-300:].replace("\n", " ")
        append_status(status_path, status="failed", reason=msg, **base)
        return {"status": "failed", "reason": msg}
    res = summarise(outdir / f"{prefix}.log", prep["tips"], o["burnin"], cutoff, o["grid_points"])
    write_summary(res, outdir, prefix)
    if not res.get("ok"):
        append_status(status_path, status="failed", reason=res.get("reason", ""), **base)
        return {"status": "failed", "reason": res.get("reason")}
    if treeannotate and (outdir / f"{prefix}.trees").exists():
        ntree = sum(1 for ln in (outdir / f"{prefix}.trees").read_text(errors="replace").splitlines() if ln.lstrip().startswith("tree "))
        run_treeannotator(outdir / f"{prefix}.trees", outdir / f"{prefix}.mcc.tree", int(ntree * o["burnin"]))
    if trait:
        from . import beast_dta
        dres = beast_dta.summarise_dta(outdir / f"{prefix}.log", outdir / f"{prefix}.trees", outdir / f"{prefix}.history", prep["tips"], trait, o["burnin"],
                                       float(o["dta_min_bf"]), 0.5, o.get("clusters"), o["chain"])
        beast_dta.write_dta(dres, outdir, segment)
        res["dta"] = dres.get("status")
    append_status(status_path, status="done" if res["converged"] else "done_not_converged", converged=str(res["converged"]).lower(),
                  reason=res["verdict"] + (f" | place trait not analysed: {dta_note}" if dta_note else ""), **base)
    return {"status": "done", "summary": res}
