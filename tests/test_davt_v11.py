"""Schema 1.1.0: per-lineage variants and drug-target marker screening, with planted truth."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import metadata  # noqa: E402
from genosuv.davt import contract as C, export  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402


def _tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows), encoding="utf-8")


def _env(r):
    return json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))


def _setup(tmp):
    rows = _rows(n=120)
    res = _write(tmp, rows)
    ids_by = {"II": [r["sample_id"] for r in rows if r["lineage"] == "II"], "III": [r["sample_id"] for r in rows if r["lineage"] == "III"]}
    muts = []
    for s in ids_by["II"][:40]:                       # A1T in 40 of 60 lineage-II genomes: shown
        muts.append((s, 1, "A", "T", "sub"))
    for s in ids_by["III"][:2]:                       # A2T in only 2 lineage-III genomes: never listed
        muts.append((s, 2, "A", "T", "sub"))
    for s in ids_by["III"][:57]:                      # A3T in 57 of 60: non-carriers 3 (<k) -> withheld
        muts.append((s, 3, "A", "T", "sub"))
    _tsv(res / "10_gpc" / "gpc_summary.tsv", ["sample"], [(r["sample_id"],) for r in rows])
    _tsv(res / "10_gpc" / "gpc_mutations.tsv", ["sample", "pos", "ref", "alt", "type"], muts)
    sites, markers = [], [{"id": "M1", "target_id": "L", "position": 10, "drug": "DrugX", "effect": "reduced", "evidence": "in vitro", "sources": ["Ref 1"]},
                         {"id": "M2", "target_id": "L", "position": 20, "drug": "DrugX", "effect": "", "evidence": "", "sources": []},
                         {"id": "M3", "target_id": "L", "position": 30, "drug": "DrugY", "effect": "", "evidence": "", "sources": []},
                         {"id": "M4", "target_id": "L", "position": 40, "drug": "DrugY", "effect": "", "evidence": "", "sources": []}]
    allids = [r["sample_id"] for r in rows]
    for i, s in enumerate(allids[:60]):
        sites.append((s, "L", "M1", "marker_alt" if i < 20 else "reference"))      # 20/60 shown
        sites.append((s, "L", "M2", "marker_alt" if i < 2 else "reference"))       # 2 carriers: withheld
        sites.append((s, "L", "M3", "reference"))                                   # none: exact zero with a bound
    for s in allids[:5]:
        sites.append((s, "L", "M4", "reference"))                                   # 5 readable: no estimate
    _tsv(res / "30_amr" / "amr_sites.tsv", ["sample", "target_id", "marker_id", "state"], sites)
    (res / "30_amr" / "amr_status.json").write_text(json.dumps({"markers": markers, "targets": [], "phenotypes": []}), encoding="utf-8")
    return res


def test_schema_is_1_1_and_the_new_tables_are_marked_1_1(tmp_path):
    assert C.SCHEMA_VERSION == "1.7.0"
    assert C.TABLES["GenomicVariantByLineage"].version == "1.1.0" and C.TABLES["GenomicResistanceMarkerSummary"].version == "1.1.0"
    assert C.TABLES["GenomicRunSummary"].version == "1.0.0"


def test_variants_by_lineage(tmp_path):
    r = export.export(_setup(tmp_path), tmp_path / "o")
    rows = _env(r)["Tables"]["GenomicVariantByLineage"]["Rows"]
    shown = {(x["Label"], x["Variant"]): x for x in rows}
    a = shown[("II", "A1T")]
    assert (a["NGenomes"], a["NCarriers"], a["Suppressed"]) == (60, 40, False)
    assert not any(x["Variant"] == "A2T" for x in rows)                       # fewer than k carriers in the lineage: not listed
    w = shown[("III", "A3T")]
    assert w["Suppressed"] is True and w["NGenomes"] is None and w["NCarriers"] is None   # 3 non-carriers: withheld, never zero
    for x in rows:
        assert x["NCarriers"] is None or x["NCarriers"] >= 5


def test_resistance_markers(tmp_path):
    r = export.export(_setup(tmp_path), tmp_path / "o")
    rows = {x["MarkerId"]: x for x in _env(r)["Tables"]["GenomicResistanceMarkerSummary"]["Rows"]}
    m1 = rows["M1"]
    assert (m1["NReadable"], m1["NCarriers"], m1["Drug"], m1["Position"]) == (60, 20, "DrugX", 10)
    assert m1["ShareLo95"] < 20 / 60 < m1["ShareHi95"] and m1["UpperBoundIfNone"] is None
    assert rows["M2"]["Suppressed"] is True and rows["M2"]["NCarriers"] is None and rows["M2"]["NReadable"] is None
    m3 = rows["M3"]
    assert (m3["NCarriers"], m3["Suppressed"]) == (0, False) and m3["UpperBoundIfNone"] and 0 < m3["UpperBoundIfNone"] < 0.1
    m4 = rows["M4"]
    assert m4["NReadable"] == 5 and m4["NCarriers"] is None and m4["ShareLo95"] is None and not m4["Suppressed"]


def test_both_tables_are_skipped_not_errors_without_inputs(tmp_path):
    r = export.export(_write(tmp_path, _rows()), tmp_path / "o")
    t = _env(r)["Tables"]
    assert "GenomicVariantByLineage" not in t and "GenomicResistanceMarkerSummary" not in t


# ---------------------------------------------------------------- schema 1.2.0
def _setup12(tmp):
    res = _setup(tmp)
    rows = _rows(n=120)
    base = "ACGT" * 25
    def mut(seq, pos):
        return seq[:pos] + ("T" if seq[pos] != "T" else "A") + seq[pos + 1:]
    fa = []
    for i, r in enumerate(rows):
        seq = base
        if r["lineage"] == "III":
            for p in range(10):                                  # lineage III is 10 SNPs from lineage II
                seq = mut(seq, p)
        seq = mut(seq, 50 + i % 3) if i % 2 else seq             # a little within-lineage spread
        fa.append(f">{r['sample_id']}|x\n{seq}\n")
    (res / "07_phylo").mkdir(exist_ok=True)
    (res / "07_phylo" / "S.aln.fasta").write_text("".join(fa), encoding="utf-8")
    return res


def test_schema_1_2_tables_are_marked(tmp_path):
    for n in ("GenomicLineageNational", "GenomicVariantByLineagePeriod", "GenomicLineageDistance"):
        assert C.TABLES[n].version == "1.2.0"


def test_national_roll_up_counts_and_pools(tmp_path):
    rows = _rows(n=120)
    rows[0]["lineage"] = "IV"                              # one genome of a rare lineage: must be pooled, never shown alone
    res = _write(tmp_path, rows)
    r = export.export(res, tmp_path / "o")
    nat = _env(r)["Tables"]["GenomicLineageNational"]["Rows"]
    assert nat and all(x["NGenomes"] is None or x["NGenomes"] >= 5 for x in nat)
    assert not any(x["Label"] == "IV" for x in nat)
    first = [x for x in nat if x["Period"] == "2023-01"]
    assert sum(x["NGenomes"] for x in first) == 10           # 120 genomes over 12 months, all shown or pooled: nothing lost


def test_variants_by_lineage_and_quarter_cannot_be_recovered_by_subtraction(tmp_path):
    r = export.export(_setup12(tmp_path), tmp_path / "o")
    t = _env(r)["Tables"]
    per = [x for x in t["GenomicVariantByLineagePeriod"]["Rows"] if x["Label"] == "II" and x["Variant"] == "A1T"]
    assert per
    hidden = [x for x in per if x["Suppressed"]]
    shown = [x for x in per if not x["Suppressed"]]
    assert all(x["NGenomes"] >= 5 and (x["NCarriers"] == 0 or x["NCarriers"] >= 5) for x in shown)
    run = next(x for x in t["GenomicVariantByLineage"]["Rows"] if x["Label"] == "II" and x["Variant"] == "A1T")
    left = run["NCarriers"] - sum(x["NCarriers"] for x in shown)
    assert left == 0 or left >= 5                              # whatever the withheld quarters held is 0 or at least k
    assert (len(hidden) == 0) == (left == 0 or not hidden)


def test_lineage_distance_is_aggregate_and_separates_the_lineages(tmp_path):
    r = export.export(_setup12(tmp_path), tmp_path / "o")
    rows = {(x["LabelA"], x["LabelB"]): x for x in _env(r)["Tables"]["GenomicLineageDistance"]["Rows"]}
    within, between = rows[("II", "II")], rows[("II", "III")]
    assert 9 <= between["MedianSnp"] <= 12 and within["MedianSnp"] <= 2
    assert between["NPairs"] == 60 * 60 and between["NGenomesA"] == 60
    assert not any("sample" in k.lower() or k == "SampleId" for k in between)
