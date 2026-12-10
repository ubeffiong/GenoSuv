"""Lassa-specific names must not leak into a run of another pathogen, and no new module may start naming Lassa without a reason.

Two parts: (1) the functions that were fixed to read the pathogen profile are run with hbv and with lassa; (2) a ratchet over the source:
a file that mentions Lassa / LASV / GPC / CLASV must be in ALLOW with the reason it is legitimate, or it is a failure to fix."""
import json
import re
from pathlib import Path
from types import SimpleNamespace

from genosuv import assoc, pathogens, qreport
from genosuv.dashboard import negatives

ROOT = Path(__file__).resolve().parents[1]

# ---------------------------------------------------------------- behaviour with a non-Lassa profile
def test_qreport_gene_title_follows_the_pathogen(tmp_path):
    def build(pid):
        run = tmp_path / pid
        res = run / "results"
        (res / "10_gpc").mkdir(parents=True)
        (res / "10_gpc" / "gpc_mutations.tsv").write_text("sample\tpos\nA\t1\n", encoding="utf-8")
        (run / "params_used.json").write_text(json.dumps({"pathogen": pid}), encoding="utf-8")
        return Path(qreport.build_qmd(res, run_dir=run)["qmd"]).read_text(encoding="utf-8")
    assert "Gene of interest (GPC)" in build("lassa")           # unchanged for Lassa
    for pid in ("hbv", "sars-cov-2"):
        text = build(pid)
        assert "Gene of interest" in text and "(GPC)" not in text, pid


def test_negatives_pack_uses_the_profile_name(monkeypatch):
    pack = {"title": "LASV read recovery", "kpis": [{"l": "LASV read evidence"}], "p": {"call": "LIKELY_MISSED_LASV", "cap": "reads mapping to LASV, not CLASV"}}
    monkeypatch.setattr(negatives, "_build", lambda R, **o: json.loads(json.dumps(pack)))
    for pid, short in (("hbv", "HBV"), ("sars-cov-2", "SARS-CoV-2")):
        out = negatives.build(SimpleNamespace(profile=pathogens.load(pid)))
        blob = json.dumps(out)
        assert short in blob and "LASV read" not in blob
        assert out["p"]["call"] == "LIKELY_MISSED_LASV"            # a file value the page matches on is untouched
        assert "CLASV" in out["p"]["cap"]
    assert negatives.build(SimpleNamespace(profile=pathogens.load("lassa"))) == pack     # unchanged for Lassa


def test_risk_set_uses_the_profile_segment_not_S():
    prof = pathogens.load("hbv")
    qc = [{"genome": "A|G", "segment": "G", "completeness": "0.99"}, {"genome": "B|G", "segment": "G", "completeness": "0.2"}]
    assert assoc.sequenced_samples([], qc, 0.5, segment=prof.primary) == {"A"}
    assert assoc.sequenced_samples([], qc, 0.5) == set()   # the old default 'S' found no G rows: callers now pass the profile's segment
    lassa = [{"genome": "A|S", "segment": "S", "completeness": "1"}, {"genome": "A|L", "segment": "L", "completeness": "0"}]
    assert assoc.sequenced_samples([], lassa, 0.5, segment=pathogens.load("lassa").primary) == {"A"}


def test_lineage_concordance_default_segment(tmp_path, monkeypatch):
    from genosuv import cli_extra
    monkeypatch.setenv("GENOSUV_PATHOGEN", "hbv")
    pathogens._ACTIVE["id"] = None
    screen = tmp_path / "s.tsv"
    ext = tmp_path / "e.tsv"
    screen.write_text("genome\tsegment\tlineage\nA|G\tG\tD\nB|G\tG\tA\n", encoding="utf-8")
    ext.write_text("seqName\tclade\nA\tD\nB\tA\n", encoding="utf-8")
    cli_extra.cmd_lineage_concordance(SimpleNamespace(screen=str(screen), external=str(ext), id_col="seqName", label_col="clade", segment=None, outdir=str(tmp_path / "o")))
    assert (tmp_path / "o" / "lineage_concordance.tsv").is_file()


# ---------------------------------------------------------------- the ratchet
PILOT = "Lassa pilot data format: the sample table's Ct columns (ct_gpc, ct_l) and the PCR-negative audit were built on the Lassa pilot"
LASSA_ONLY = "a Lassa-only feature: gated on the lassa profile or named for Lassa virus"
EXAMPLE = "explanatory text or a profile branch that uses Lassa as the worked example; the default pathogen is lassa"
GENE = "the gene-of-interest stage still uses its historical GPC file and process names (gpc_mutations.tsv, 10_gpc); renaming them is a data-format change"
DEMO = "synthetic or demonstration data generated in the shape of the Lassa pilot"
ALIAS = "a deprecated Lassa-named alias (lasv_refs, ref_gpc) kept so old runs and settings still work"

ALLOW = {
    "genosuv/importation.py": EXAMPLE, "genosuv/rtadjust.py": EXAMPLE, "genosuv/superspread.py": EXAMPLE, "genosuv/validation.py": EXAMPLE,
    "genosuv/amr.py": GENE, "genosuv/assays.py": EXAMPLE, "genosuv/assoc.py": GENE, "genosuv/audit.py": PILOT, "genosuv/basespace.py": EXAMPLE,
    "genosuv/beast.py": EXAMPLE, "genosuv/benchmark.py": DEMO, "genosuv/benchmark_run.py": EXAMPLE, "genosuv/bias.py": EXAMPLE,
    "genosuv/cli.py": GENE, "genosuv/cli_extra.py": GENE, "genosuv/cli_lineage_tools.py": LASSA_ONLY, "genosuv/cli_study.py": ALIAS,
    "genosuv/commandcatalog.py": GENE, "genosuv/concordance.py": EXAMPLE, "genosuv/dashboard/cohort.py": PILOT, "genosuv/dashboard/common.py": EXAMPLE,
    "genosuv/dashboard/coverage.py": GENE, "genosuv/dashboard/evolution.py": PILOT, "genosuv/dashboard/interp/alignment.py": PILOT,
    "genosuv/dashboard/interp/assays.py": PILOT, "genosuv/dashboard/interp/cohort.py": PILOT, "genosuv/dashboard/interp/lineage.py": EXAMPLE,
    "genosuv/dashboard/interp/negatives.py": "help text of the PCR-negative pack: still says LASV (the panel text is relabelled, this interpretation text is not yet)",
    "genosuv/dashboard/interp/phylodynamics.py": EXAMPLE, "genosuv/dashboard/lineage.py": GENE,
    "genosuv/dashboard/negatives.py": "the pack was written for LASV; its visible text is relabelled with the profile's short name by _relabel, the audit's call codes are file values",
    "genosuv/dashboard/outcomes.py": PILOT, "genosuv/dashboard/phylodynamics.py": EXAMPLE, "genosuv/dashboard_assays.py": PILOT,
    "genosuv/davt/builders.py": EXAMPLE, "genosuv/davt/builders_ext.py": PILOT, "genosuv/davt/contract.py": "the DAVT data contract lists GPC and L as Ct targets and the SORMAS disease value",
    "genosuv/davt/cookbook/__init__.py": EXAMPLE, "genosuv/davt/cookbook/docs.py": EXAMPLE, "genosuv/davt/cookbook/payload.py": EXAMPLE,
    "genosuv/davt/cookbook/sormas.py": "SQL recipes written against SORMAS's Lassa disease value, which the user changes in one view",
    "genosuv/davt/cookbook/views.py": "SQL recipes written against SORMAS's Lassa disease value, which the user changes in one view",
    "genosuv/davt/export.py": EXAMPLE, "genosuv/davt/reference.py": "independent reference implementation of the DAVT builders for the Lassa data set",
    "genosuv/davt/reference_sormas.py": "independent reference implementation of the SORMAS recipes for the Lassa data set",
    "genosuv/davt/selfcheck.py": DEMO, "genosuv/demo.py": DEMO, "genosuv/desktop.py": EXAMPLE, "genosuv/diversity.py": EXAMPLE,
    "genosuv/epitope.py": GENE, "genosuv/export.py": EXAMPLE, "genosuv/fhir.py": "profile branch: Lassa codes for lassa, the profile's own taxon for any other pathogen",
    "genosuv/genomes.py": EXAMPLE, "genosuv/gitops.py": "names the project's own repository and run folders", "genosuv/gpc.py": GENE,
    "genosuv/inputs.py": "profile branch: 'the original rules, unchanged' for lassa, the profile's rules for any other pathogen",
    "genosuv/integration.py": "profile branch: Lassa organism name for lassa, the profile's own for any other pathogen",
    "genosuv/lineage_tools.py": LASSA_ONLY, "genosuv/lineagecall.py": "region-wise lineage calling is written for Lassa's S segment; its default clinical region is GPC",
    "genosuv/metadata.py": PILOT, "genosuv/pathogens.py": EXAMPLE, "genosuv/phylo.py": EXAMPLE,
    "genosuv/pipeline_steps.py": "step descriptions that give Lassa as the worked example; the Lassa-only steps (CLASV) say so",
    "genosuv/qreport.py": "the GPC title is kept for lassa only (see _pathogen_id); the caveat text gives Lassa as the example",
    "genosuv/readbench.py": DEMO, "genosuv/readcohort.py": DEMO, "genosuv/readiness.py": EXAMPLE, "genosuv/refs.py": "profile branch: Lassa length bounds for lassa, the profile's for any other pathogen",
    "genosuv/selection.py": EXAMPLE, "genosuv/seqio.py": EXAMPLE, "genosuv/serialint.py": EXAMPLE, "genosuv/sessionreport.py": EXAMPLE,
    "genosuv/setupcheck.py": "settings checks that give Lassa as the example default and apply a Lassa-only rule when the profile is lassa",
    "genosuv/simulate.py": DEMO, "genosuv/stepmap.py": GENE, "genosuv/structure.py": GENE, "genosuv/studyio.py": EXAMPLE,
    "genosuv/submission_pkg.py": EXAMPLE, "genosuv/tool_params.py": "setting descriptions that give Lassa as the example; the Lassa-only settings (run_clasv) say so",
    "genosuv/transmission.py": EXAMPLE, "genosuv/vaccinematch.py": GENE, "genosuv/variantscore.py": EXAMPLE,
    "genosuv/web.py": ALIAS + " and the historical GPC result-file labels", "genosuv/wizard.py": ALIAS + "; the structure-colouring group is still named GPC",
    "workflows/lib/Pathogen.groovy": "the default pathogen is lassa (a run that does not set --pathogen behaves as it always did)",
    "workflows/main.nf": ALIAS + "; the Lassa-only CLASV guard; the GPC process names are the gene-of-interest stage",
    "workflows/modules/assembly.nf": GENE, "workflows/modules/extras.nf": GENE + "; CLASV is Lassa-only",
    "workflows/modules/phylodyn.nf": EXAMPLE, "workflows/modules/processes.nf": GENE, "workflows/modules/study.nf": ALIAS,
}
PAT = re.compile(r"lassa|lasv|\bgpc\b|clasv", re.I)


def _files():
    for base, pat in (("genosuv", "*.py"), ("workflows", "*.nf"), ("workflows", "*.groovy")):
        yield from (ROOT / base).rglob(pat)


def test_every_file_that_names_lassa_is_listed_with_a_reason():
    found = {f.relative_to(ROOT).as_posix() for f in _files() if PAT.search(f.read_text(encoding="utf-8", errors="replace"))}
    new = sorted(found - set(ALLOW))
    assert not new, f"these files now name Lassa/LASV/GPC; read the value from the pathogen profile, or add them to ALLOW with a reason: {new}"


def test_allowlist_has_no_stale_or_unexplained_entries():
    for rel, why in ALLOW.items():
        assert len(why) > 25, rel
        text = (ROOT / rel).read_text(encoding="utf-8", errors="replace") if (ROOT / rel).is_file() else None
        assert text is not None, f"{rel} no longer exists: remove it from ALLOW"
        assert PAT.search(text), f"{rel} no longer names Lassa: remove it from ALLOW"
