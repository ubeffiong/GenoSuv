"""Antiviral drug-target screen: input rules, the call state machine, and the counts that depend on it.

Every input here is synthetic (tests/amrrun.py). The rule under test throughout is that a residue which could
not be read is uncallable and leaves the denominator: it is never counted as the reference residue.
"""
import json

import pytest

import amrrun as F
from genosuv import amr, amr_inputs
from genosuv.dashboard import amr as PACK
from genosuv.dashboard import common as C


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    fx = F.make_amr_inputs(tmp_path_factory.mktemp("amr"))
    chk = amr_inputs.check(fx["targets"], fx["markers"], fx["regions"], None, segments=[F.SEGMENT, "L"])
    return fx, chk


@pytest.fixture(scope="module")
def screened(inputs):
    fx, chk = inputs
    samples, truth = F.make_samples(fx["protein"])
    res = amr.screen(samples, chk["targets"], chk["markers"], {F.TARGET_ID: fx["protein"]}, chk["regions"])
    return fx, chk, samples, truth, res


def _marker_sites(res, truth):
    return {s["sample"]: s for s in res["sites"] if s["marker_id"] == F.MARKER_ID}


# ---------------------------------------------------------------- inputs (W1)
def test_the_supplied_tables_are_read_with_their_sources(inputs):
    _, chk = inputs
    assert [t["target_id"] for t in chk["targets"]] == [F.TARGET_ID]
    assert all(t["source"] for t in chk["targets"])
    assert {m["marker_id"] for m in chk["markers"]} == {F.MARKER_ID, "SYN-2"}
    assert all(m["sources"] and all(s for s in m["sources"]) for m in chk["markers"])
    assert not chk["problems"]
    assert chk["files"]["markers"]["sha256"]                       # the page can say which table version produced a result


def test_a_marker_without_a_source_is_rejected_with_its_line(tmp_path):
    fx = F.make_amr_inputs(tmp_path, with_source=False)
    targets, _ = amr_inputs.read_targets(fx["targets"])
    markers, problems = amr_inputs.read_markers(fx["markers"], targets)
    assert markers == []
    assert [p["code"] for p in problems] == ["source_missing", "source_missing"]
    assert all(p["line"] > 1 for p in problems)


def test_bad_marker_rows_are_reported_rather_than_guessed_at(tmp_path):
    p = tmp_path / "m.tsv"
    p.write_text(
        "marker_id\ttarget_id\tposition\twildtype\talt\teffect\tevidence\tsource\n"
        "m1\tT\tzero\tA\tT\tunknown\tclinical\ts\n"          # position not a number
        "m2\tT\t-3\tA\tT\tunknown\tclinical\ts\n"            # position not positive
        "m3\tT\t10\tZ\tT\tunknown\tclinical\ts\n"            # wildtype not an amino acid
        "m4\tT\t10\tA\tB\tunknown\tclinical\ts\n"            # alt not an amino acid
        "m5\tT\t10\tA\tT\tmagic\tclinical\ts\n"              # effect outside the enumeration
        "m6\tT\t10\tA\tT\tunknown\thearsay\ts\n"             # evidence outside the enumeration
        "m7\tT\t10\tA\tT\tunknown\tclinical\ts\n", encoding="utf-8")
    markers, problems = amr_inputs.read_markers(p)
    codes = [x["code"] for x in problems]
    assert codes == ["position_invalid", "position_invalid", "wildtype_invalid", "alt_invalid", "effect_invalid", "evidence_invalid"]
    assert [m["marker_id"] for m in markers] == ["m7"]


def test_two_claims_about_one_site_are_both_kept_and_flagged(tmp_path):
    p = tmp_path / "m.tsv"
    p.write_text("marker_id\ttarget_id\tposition\twildtype\talt\teffect\tevidence\tsource\n"
                 "m1\tT\t10\tA\tT\treduced_susceptibility\tclinical\tpaper one\n"
                 "m2\tT\t10\tA\tT\tno_effect_reported\tin_vitro_phenotype\tpaper two\n", encoding="utf-8")
    markers, problems = amr_inputs.read_markers(p)
    assert len(markers) == 1 and markers[0]["conflicting_effect"] is True
    assert markers[0]["sources"] == ["paper one", "paper two"]      # neither claim is dropped
    assert [x["code"] for x in problems] == ["conflicting_effect"]


def test_a_region_outside_the_protein_is_refused(tmp_path):
    p = tmp_path / "r.tsv"
    p.write_text("target_id\tregion_name\tstart\tend\tkind\tsource\n"
                 "T\tgood\t10\t20\tdomain\ts\n"
                 "T\tbackwards\t30\t20\tdomain\ts\n"
                 "T\tpast the end\t10\t900\tdomain\ts\n", encoding="utf-8")
    regions, problems = amr_inputs.read_regions(p, lengths={"T": 300})
    assert [r["region_name"] for r in regions] == ["good"]
    assert [x["code"] for x in problems] == ["region_out_of_range", "region_out_of_range"]


def test_an_empty_marker_table_is_valid_and_means_no_rows(tmp_path):
    p = tmp_path / "empty.tsv"
    p.write_text("marker_id\ttarget_id\tposition\twildtype\talt\teffect\tevidence\tsource\n", encoding="utf-8")
    markers, problems = amr_inputs.read_markers(p)
    assert markers == [] and problems == []                         # blocked, not "no resistance"


def test_a_missing_file_is_named_rather_than_ignored(tmp_path):
    markers, problems = amr_inputs.read_markers(tmp_path / "nope.tsv")
    assert markers == [] and problems[0]["code"] == "file_missing"


# ---------------------------------------------------------------- the call state machine (W2)
def test_every_planted_sample_gets_the_state_it_should(screened):
    _, _, _, truth, res = screened
    sites = _marker_sites(res, truth)
    expected = {"carrier": ("marker_alt", ""), "reference": ("reference", ""), "reverse": ("reference", ""),
                "ambig_same": ("reference", ""), "ambig_diff": ("uncallable", "ambiguous_codon"),
                "masked": ("uncallable", "masked_codon"), "deletion": ("deletion", ""),
                "stop": ("uncallable", "not_covered"), "truncated": ("uncallable", "gene_not_found"),
                "decoy": ("uncallable", "gene_not_found")}
    for sample, kind in truth.items():
        got = (sites[sample]["state"], sites[sample]["reason"])
        assert got == expected[kind], (sample, kind, got)


def test_a_residue_that_could_not_be_read_is_never_counted_as_reference(screened):
    _, _, _, truth, res = screened
    sites = _marker_sites(res, truth)
    for sample, kind in truth.items():
        if kind in ("masked", "ambig_diff", "stop", "truncated", "decoy"):
            assert sites[sample]["state"] == "uncallable", (sample, kind)
            assert not amr.is_callable(sites[sample]["state"])
            assert sites[sample]["sample_aa"] == ""


def test_the_carrier_share_is_over_callable_samples_only(screened):
    _, _, _, truth, res = screened
    sites = _marker_sites(res, truth)
    callable_n = sum(1 for s in sites.values() if amr.is_callable(s["state"]))
    carriers = sum(1 for s in sites.values() if s["state"] == "marker_alt")
    unreadable = sum(1 for k in truth.values() if k in ("masked", "ambig_diff", "stop", "truncated", "decoy"))
    assert carriers == F.N_CARRIERS
    assert callable_n == len(truth) - unreadable
    assert carriers / callable_n > F.N_CARRIERS / len(truth)        # dropping unreadable samples raises the share, as it must


def test_the_reverse_strand_gives_the_same_answer_as_the_forward_strand(screened):
    _, _, _, truth, res = screened
    sites = _marker_sites(res, truth)
    forward = {sites[s]["sample_aa"] for s, k in truth.items() if k == "reference"}
    reverse = {sites[s]["sample_aa"] for s, k in truth.items() if k == "reverse"}
    assert forward == reverse == {F.WILDTYPE}


def test_an_ambiguous_codon_is_called_only_when_it_has_one_reading(screened):
    _, _, _, truth, res = screened
    sites = _marker_sites(res, truth)
    same = [sites[s] for s, k in truth.items() if k == "ambig_same"]
    assert all(x["state"] == "reference" and "ambiguity_resolved" in x["note"] for x in same)
    assert amr.codon_residues("GCY") == {"A"}
    assert amr.codon_residues("RCA") == {"T", "A"}                  # two readings: not callable
    assert amr.codon_residues("NNN") == set() or len(amr.codon_residues("NNN")) > 1
    assert amr.codon_residues("GC") == set()


def test_the_funnel_accounts_for_every_sample(screened):
    _, _, samples, _, res = screened
    steps = {f["step"]: f["n"] for f in res["funnel"] if f["marker_id"] == "*" and f["step"] != "lost"}
    assert steps["samples"] == len(samples) >= steps["segment present"] >= steps["gene found"]
    lost = sum(f["count"] for f in res["funnel"] if f["step"] == "lost")
    assert lost == steps["samples"] - steps["gene found"]


def test_a_marker_in_the_table_numbering_follows_the_stated_offset(inputs):
    fx, chk = inputs
    protein = fx["protein"]
    samples, _ = F.make_samples(protein)
    shifted = [dict(t, numbering="mature:0", offset=0) for t in chk["targets"]]
    base = amr.screen(samples, shifted, chk["markers"], {F.TARGET_ID: protein})
    moved = [dict(t, numbering="mature:-5", offset=-5) for t in chk["targets"]]
    other = amr.screen(samples, moved, chk["markers"], {F.TARGET_ID: protein})
    b = {s["sample"]: s for s in base["sites"] if s["marker_id"] == F.MARKER_ID}
    o = {s["sample"]: s for s in other["sites"] if s["marker_id"] == F.MARKER_ID}
    assert any(b[s]["sample_aa"] != o[s]["sample_aa"] for s in b)   # the offset really moves which residue is read
    assert all(x["position"] == F.MARKER_POS for x in o.values())   # the table's own numbering is what is reported


def test_a_position_past_the_end_of_the_protein_is_uncallable(inputs):
    fx, chk = inputs
    samples, _ = F.make_samples(fx["protein"])
    marker = [dict(chk["markers"][0], marker_id="SYN-far", position=len(fx["protein"]) + 50)]
    res = amr.screen(samples, chk["targets"], marker, {F.TARGET_ID: fx["protein"]})
    assert {s["state"] for s in res["sites"]} == {"uncallable"}
    reasons = {s["reason"] for s in res["sites"]}
    assert "position_out_of_range" in reasons                       # genes that were found still have no such residue
    assert reasons <= {"position_out_of_range", "gene_not_found"}


def test_a_target_without_a_reference_protein_is_reported_not_screened(inputs):
    fx, chk = inputs
    samples, _ = F.make_samples(fx["protein"])
    res = amr.screen(samples, chk["targets"], chk["markers"], {})
    assert res["sites"] == []
    assert res["status"]["warnings"][0]["code"] == "no_reference_protein"


def test_region_sites_are_aggregates_with_no_sample_identifiers(screened):
    _, _, _, _, res = screened
    planted = [r for r in res["regions"] if r["position"] == F.MARKER_POS]
    assert planted and planted[0]["alt_aa"] == F.ALT_AA
    assert planted[0]["alt_n"] == F.N_CARRIERS and planted[0]["n_callable"] >= F.N_CARRIERS
    assert planted[0]["known_marker"] == 1 and planted[0]["entropy_bits"] > 0
    assert all("sample" not in r for r in res["regions"])


def test_entropy_is_zero_when_every_readable_genome_agrees():
    from collections import Counter
    assert amr.entropy_bits(Counter({"A": 40})) == 0.0
    assert amr.entropy_bits(Counter({"A": 20, "T": 20})) == 1.0
    assert amr.entropy_bits(Counter()) == 0.0


# ---------------------------------------------------------------- spread (W5)
def test_fitch_counts_one_origin_for_a_clade_and_several_for_scattered_carriers():
    """The screen counts origins with genosuv.phylo.fitch_states, which can say 'this tip could not be read'."""
    from genosuv import phylo
    root, nodes = phylo.parse_newick("((t1:1,t2:1)n1:1,(t3:1,t4:1)n2:1);")
    one_clade = phylo.fitch_states(root, nodes, {"t1": "carrier", "t2": "carrier", "t3": "other", "t4": "other"}, prefer="other")
    assert one_clade["introductions"]["carrier"] == 1
    # 'other' breaks the ties, so the reconstruction never quietly decides the ancestor already carried it.
    scattered = phylo.fitch_states(root, nodes, {"t1": "carrier", "t2": "other", "t3": "carrier", "t4": "other"}, prefer="other")
    assert scattered["introductions"]["carrier"] == 2
    none = phylo.fitch_states(root, nodes, {t: "other" for t in ("t1", "t2", "t3", "t4")}, prefer="other")
    assert none["introductions"].get("carrier", 0) == 0
    # A tip nobody could read takes no part: it is not counted as a non-carrier.
    unread = phylo.fitch_states(root, nodes, {"t1": "carrier", "t2": "carrier", "t3": "other"}, prefer="other")
    assert unread["introductions"]["carrier"] <= one_clade["introductions"]["carrier"]


# ---------------------------------------------------------------- minority variants (W4)
def test_minority_variants_are_mapped_to_the_marker_residue_and_gated(screened):
    fx, chk, samples, truth, res = screened
    carrier = next(s for s, k in truth.items() if k == "reference")
    orf = amr.extract_orf(samples[carrier][F.SEGMENT], fx["protein"])
    marker_site = next(s for s in res["sites"] if s["sample"] == carrier and s["marker_id"] == F.MARKER_ID)
    # The extracted gene can start partway into the reference, so the marker's codon is found through the
    # index the screen recorded, not by assuming reference and gene positions line up.
    codon_start = orf["nt_start"] + int(marker_site["codon_index"]) * 3
    rows = [{"sample": carrier, "pos": codon_start, "ref": "G", "alt": "A", "depth": 500, "alt_freq": 0.12, "status": "PASS"},
            {"sample": carrier, "pos": codon_start, "ref": "G", "alt": "A", "depth": 20, "alt_freq": 0.12, "status": "PASS"}]
    sites = [s for s in res["sites"] if s["sample"] == carrier and s["marker_id"] == F.MARKER_ID]
    out, report = amr.minority_at_markers(rows, sites, {(carrier, F.TARGET_ID): orf})
    assert len(out) == 2
    assert report["rows_seen"] == 2 and report["in_target"] == 2 and report["outside_target"] == 0
    assert out[0]["assessable"] == 1 and out[0]["passes_gates"] == 1
    assert out[1]["assessable"] == 0 and out[1]["passes_gates"] == 0   # too shallow to look, which is not "nothing there"
    assert out[0]["major_aa"] and out[0]["minor_aa"]
    # A row far outside the gene is counted as unmapped rather than silently dropped: that count is how a
    # mismatch between the variant table's coordinates and the consensus becomes visible.
    far = [{"sample": carrier, "pos": 10 ** 7, "ref": "G", "alt": "A", "depth": 500, "alt_freq": 0.2, "status": "PASS"}]
    _, report2 = amr.minority_at_markers(far, sites, {(carrier, F.TARGET_ID): orf})
    assert report2["rows_seen"] == 1 and report2["outside_target"] == 1 and report2["in_target"] == 0


# ---------------------------------------------------------------- the step and the dashboard pack (W6, W7)
@pytest.fixture(scope="module")
def run(tmp_path_factory):
    fx = F.make_amr_run(tmp_path_factory.mktemp("amrrun"))
    R = C.Results(fx["results"], fx["run"])
    return fx, R, PACK.build(R)


def test_the_step_writes_the_four_tables_and_a_status_file(run):
    fx, _, _ = run
    out = fx["results"] / "30_amr"
    for name in ("amr_sites.tsv", "amr_callable.tsv", "amr_regions.tsv", "amr_minor.tsv", "amr_status.json"):
        assert (out / name).is_file(), name
    status = json.loads((out / "amr_status.json").read_text(encoding="utf-8"))
    assert status["inputs"]["markers"]["sha256"]
    assert status["markers"][0]["sources"]
    assert any("not resistance" in c for c in status["caveats"])


def test_the_pack_reports_the_planted_carrier_share_over_readable_genomes(run):
    fx, R, pack = run
    panel = pack["panels"]["amr_markers"]
    assert panel["status"] == "ok"
    row = next(r for r in panel["rows"] if F.MARKER_ID in r["label"])
    assert row["hits"] == F.N_CARRIERS
    assert row["n"] < len(fx["samples"])                             # unreadable genomes left the denominator
    assert row["lo"] <= row["value"] <= row["hi"]


def test_the_pack_never_carries_a_sample_identifier_sequence_or_codon(run):
    fx, _, pack = run
    blob = json.dumps(pack)
    assert "LAB/SECRET" not in blob
    for sid in fx["samples"]:
        assert sid not in blob
    assert fx["inputs"]["protein"][:30] not in blob                  # no protein or nucleotide sequence travels to the page
    for panel in pack["panels"].values():
        assert "codon" not in json.dumps(panel.get("table", {})).lower()


def test_small_carrier_counts_are_withheld(tmp_path):
    fx = F.make_amr_run(tmp_path, k=40)                              # with k this high, no marker can be shown
    R = C.Results(fx["results"], fx["run"])
    pack = PACK.build(R)
    panel = pack["panels"]["amr_markers"]
    assert panel["status"] in ("insufficient", "ok")
    if panel["status"] == "ok":
        for row in panel["rows"]:
            # Either nobody carried it (0 discloses nobody and is shown exactly), or both sides clear k.
            assert row["hits"] == 0 or (row["hits"] >= R.k and row["n"] - row["hits"] >= R.k)
    blob = json.dumps(panel)
    assert f"<{R.k}" in blob or panel["status"] == "insufficient"
    assert str(F.N_CARRIERS) not in [str(r.get("hits")) for r in panel.get("rows", [])]   # the planted carrier count is withheld at this k


def test_without_a_marker_table_every_panel_is_blocked_and_names_the_input(tmp_path):
    fx = F.make_amr_run(tmp_path, with_markers=False, with_screen=False)
    R = C.Results(fx["results"], fx["run"])
    pack = PACK.build(R)
    blocked = [p for p in pack["panels"].values() if p["status"] == "not_assessed"]
    assert len(blocked) >= 5
    assert any("resistance_markers" in str(p.get("setting", "")) for p in blocked)
    assert pack["panels"]["amr_limits"]["status"] == "ok"            # the limits card is always readable
    json.dumps(pack, allow_nan=False)


def test_no_panel_calls_a_genome_resistant(run):
    _, _, pack = run
    text = json.dumps(pack).lower()
    for phrase in ("is resistant", "resistant genome", "treatment failure", "will not respond", "drug resistance detected"):
        assert phrase not in text
    assert "not resistance" in text                                  # the page says so itself


# ---------------------------------------------------------------- the catalogue (what ships, and from where)
def test_no_resistance_catalogue_ships_written_from_memory():
    from genosuv import amrcatalog
    rows = amrcatalog.status()
    assert len(rows) >= 20                                           # every pathogen profile is accounted for
    for row in rows:
        if not row["shipped"]:
            assert "not a statement that this virus has no resistance" in row["reason"]
    assert all(src.get("url") and src.get("licence") and src.get("covers") for src in amrcatalog.SOURCES.values())


def test_a_catalogue_row_without_a_citation_is_refused():
    from genosuv import amrcatalog
    rows = [{"marker_id": "m1", "target_id": "T", "position": "10", "wildtype": "A", "alt": "T", "evidence": "clinical", "source": "a paper"},
            {"marker_id": "m2", "target_id": "T", "position": "11", "wildtype": "A", "alt": "T", "evidence": "clinical", "source": ""},
            {"marker_id": "m1", "target_id": "T", "position": "12", "wildtype": "A", "alt": "T", "evidence": "clinical", "source": "a paper"},
            {"marker_id": "m3", "target_id": "T", "position": "13", "wildtype": "A", "alt": "T", "evidence": "hearsay", "source": "a paper"},
            {"marker_id": "m4", "target_id": "T", "position": "900", "wildtype": "A", "alt": "T", "evidence": "clinical", "source": "a paper"}]
    usable, problems = amrcatalog.validate(rows, protein_lengths={"T": 300})
    assert [r["marker_id"] for r in usable] == ["m1"]
    assert sorted(p["code"] for p in problems) == ["duplicate", "evidence_invalid", "position_out_of_range", "source_missing"]


def test_a_fetched_catalogue_is_written_as_draft_with_its_licence(tmp_path):
    from genosuv import amrcatalog
    rows = [{"marker_id": "m1", "target_id": "T", "position": "10", "wildtype": "A", "alt": "T", "drug": "d",
             "effect": "reduced_susceptibility", "evidence": "clinical", "source": "a cited paper"}]
    got = amrcatalog.write_catalogue("hiv-1", rows, "hivdb", dest=tmp_path)
    assert got["written"] == 1
    written = (tmp_path / "markers.tsv").read_text(encoding="utf-8")
    assert "draft" in written and "hivdb" not in written.lower().split("\n")[0]
    loaded = amrcatalog.load("hiv-1")                                # the shipped folder is untouched by a fetch elsewhere
    assert loaded["markers"] == [] or all(r.get("status") in ("draft", "reviewed") for r in loaded["markers"])
    notes = (tmp_path / "SOURCES.md").read_text(encoding="utf-8")
    assert "Stanford HIV Drug Resistance Database" in notes and "not resistance" in notes
    assert "validated interpretation tool" in notes                  # the HIV-1 stance travels with the catalogue


def test_every_registered_catalogue_source_can_actually_be_fetched():
    """A source registered with no parser would promise a catalogue the build cannot produce.

    tests/test_amrcatalog_sources.py holds each parser to its source's published shape, and covers the
    message a future parserless source would have to give.
    """
    from genosuv import amrcatalog
    assert set(amrcatalog.SOURCES) <= set(amrcatalog._PARSERS)
    for sid, src in amrcatalog.SOURCES.items():
        assert src.get("url") and src.get("licence"), sid
        assert isinstance(src.get("redistributable"), bool), sid


def test_the_pack_says_where_a_marker_table_can_come_from(run):
    _, _, pack = run
    panel = pack["panels"]["amr_catalogue"]
    assert panel["status"] == "ok"
    assert any("shipped" in str(r[0]).lower() for r in panel["table"]["rows"])
    assert [c for c in panel["sources"]["columns"]] == ["Source id", "Database", "Pathogen", "Licence", "Fetchable here", "May be shipped"]
    assert "not resistance" in panel["note"]


# ---------------------------------------------------------------- the target map (three layers, one axis)
def test_the_target_map_carries_the_protein_its_regions_and_its_markers(run):
    _, R, pack = run
    panel = pack["panels"]["amr_track"]
    assert panel["status"] == "ok"
    chart = next(c for c in panel["charts"] if c["target_id"] == F.TARGET_ID)
    assert chart["length"] == F.PROTEIN_LEN
    assert chart["numbering"] == "reference"
    assert any(r["name"] == "synthetic core" for r in chart["regions"])
    marker = next(m for m in chart["markers"] if m["marker_id"] == F.MARKER_ID)
    assert marker["position"] == F.MARKER_POS and marker["carriers"] == F.N_CARRIERS
    assert marker["lo"] <= marker["share"] <= marker["hi"]
    assert marker["evidence"] and marker["sources"]


def test_the_readable_band_is_a_share_per_residue(run):
    _, _, pack = run
    chart = pack["panels"]["amr_track"]["charts"][0]
    assert chart["readable"], "the band is what keeps an unread stretch from looking conserved"
    for r in chart["readable"]:
        assert 0.0 <= r["callable"] <= 1.0
        assert r["entropy"] >= 0.0
    planted = next(r for r in chart["readable"] if r["position"] == F.MARKER_POS)
    assert planted["variants"] == F.N_CARRIERS and planted["entropy"] > 0


def test_a_withheld_marker_carries_no_count_on_the_map(tmp_path):
    fx = F.make_amr_run(tmp_path, k=40)
    R = C.Results(fx["results"], fx["run"])
    panel = PACK.build(R)["panels"]["amr_track"]
    for chart in panel["charts"]:
        for m in chart["markers"]:
            if m["masked"]:
                assert m["carriers"] is None and m["share"] is None and m["lo"] is None
    assert any(m["masked"] for c in panel["charts"] for m in c["markers"])


def test_the_map_names_no_sample_and_claims_no_resistance(run):
    fx, _, pack = run
    blob = json.dumps(pack["panels"]["amr_track"])
    for sid in fx["samples"]:
        assert sid not in blob
    assert "codon" not in blob.lower()
    assert "not resistance" in pack["panels"]["amr_track"]["note"].lower() or "never that they matter" in pack["panels"]["amr_track"]["note"]


# ---------------------------------------------------------------- the marker screen grid (panel 3)
def test_the_grid_shows_every_marker_against_every_group(run):
    _, R, pack = run
    panel = pack["panels"]["amr_grid"]
    assert panel["status"] == "ok"
    grid = panel["grids"][panel["start"]]
    assert len(grid["groups"]) >= 2
    row = next(r for r in grid["rows"] if F.MARKER_ID in r["marker_id"])
    shown = [c for c in row["cells"] if c["state"] == "ok"]
    assert shown, "the planted marker is readable in at least one group"
    for cell in shown:
        assert cell["text"].endswith("/" + str(cell["n"]))          # always x/n, never a bare percentage
        assert cell["carriers"] == 0 or (cell["carriers"] >= R.k and cell["n"] - cell["carriers"] >= R.k)


def test_the_three_views_come_from_the_same_counts(run):
    _, _, pack = run
    for grid in pack["panels"]["amr_grid"]["grids"].values():
        for row in grid["rows"]:
            states = [c["state"] for c in row["cells"]]
            # Whichever view is drawn, the cells that can be shown are the same ones.
            assert all((c["value"] is None) == (c["scaled"] is None) == (c["rank"] is None) for c in row["cells"])
            assert states == [c["state"] for c in row["cells"]]
            shown = [c for c in row["cells"] if c["state"] == "ok"]
            if shown:
                best = max(c["value"] for c in shown)
                assert any(c["scaled"] == 100.0 for c in shown) or best == 0
                assert min(c["rank"] for c in shown) == 1


def test_a_group_too_small_to_assess_is_empty_not_zero(run):
    _, R, pack = run
    for grid in pack["panels"]["amr_grid"]["grids"].values():
        for row in grid["rows"]:
            for cell in row["cells"]:
                if cell["state"] == "insufficient":
                    assert cell["text"] == "" and cell["value"] is None
                if cell["state"] == "masked":
                    assert cell["text"] == f"<{R.k}" and cell["value"] is None


def test_the_comparison_is_two_groups_with_holm_adjustment(run):
    _, _, pack = run
    compare = pack["panels"]["amr_grid"]["compare"]
    assert compare, "the two largest groups are compared where both sides clear k"
    for got in compare.values():
        assert len(got["groups"]) == 2
        for r in got["rows"]:
            assert 0 <= r["p"] <= 1 and r["holm"] >= r["p"]          # adjustment never makes a p-value smaller
        ps = [r["p"] for r in got["rows"]]
        qs = [r["holm"] for r in got["rows"]]
        assert [q for _, q in sorted(zip(ps, qs))] == sorted(qs)     # Holm is monotone in p
    assert "no model adjusts for anything" in pack["panels"]["amr_grid"]["note"]


def test_holm_matches_a_hand_worked_example():
    from genosuv.dashboard.amr import _holm
    # 0.01*3 = 0.03; 0.03*2 = 0.06; 0.04*1 = 0.04 but can never fall below the step before it, so it stays 0.06.
    assert _holm([0.01, 0.04, 0.03]) == [0.03, 0.06, 0.06]
    assert _holm([0.5]) == [0.5]
    assert all(q == 1.0 for q in _holm([0.9, 0.95]))


def test_the_grid_names_no_sample(run):
    fx, _, pack = run
    blob = json.dumps(pack["panels"]["amr_grid"])
    for sid in fx["samples"]:
        assert sid not in blob


# ---------------------------------------------------------------- novel variation (panel 4)
def test_the_planted_novel_substitution_is_ranked_and_marked_as_unlisted(run):
    _, _, pack = run
    panel = pack["panels"]["amr_novel"]
    assert panel["status"] == "ok"
    cols = panel["table"]["columns"]
    row = next(r for r in panel["table"]["rows"] if r[cols.index("Position")] == F.NOVEL_POS)
    assert row[cols.index("Seen instead")] == F.NOVEL_AA
    assert row[cols.index("Genomes with it")] >= F.N_CARRIERS // 2       # planted in every fifth readable sample
    assert row[cols.index("In the marker table")] == "no"
    assert row[cols.index("Region")] == "synthetic core"                  # region membership comes from the region bounds


def test_a_listed_marker_never_appears_in_the_novel_ranking(run):
    _, _, pack = run
    cols = pack["panels"]["amr_novel"]["table"]["columns"]
    positions = [r[cols.index("Position")] for r in pack["panels"]["amr_novel"]["table"]["rows"]]
    assert F.MARKER_POS not in positions


def test_a_residue_too_thin_to_assess_is_drawn_as_unread_not_conserved(run):
    _, _, pack = run
    chart = pack["panels"]["amr_novel"]["charts"][0]
    for site in chart["sites"]:
        if not site["assessed"]:
            assert site["callable"] < 10
        assert 0.0 <= site["readable"] <= 1.0
        if site["conservation"] is not None:
            assert 0.0 <= site["conservation"] <= 1.0
    assert any(s["entropy"] > 0 for s in chart["sites"]), "the planted substitutions make some residue vary"


def test_a_residue_carried_by_fewer_than_k_genomes_is_pooled_not_named(tmp_path):
    fx = F.make_amr_run(tmp_path, k=20)
    R = C.Results(fx["results"], fx["run"])
    panel = PACK.build(R)["panels"]["amr_novel"]
    pooled = [p for ch in panel["charts"] for s in ch["sites"] for p in s["composition"] if p.get("pooled")]
    assert pooled, "with k this high the minority residues must be pooled"
    for part in pooled:
        assert part["residue"] == "other"
    for ch in panel["charts"]:
        for site in ch["sites"]:
            for part in site["composition"]:
                if not part.get("pooled"):
                    assert part["n"] == 0 or part["n"] >= R.k or part.get("reference")


def test_the_site_composition_adds_up_to_what_could_be_read(run):
    _, _, pack = run
    for ch in pack["panels"]["amr_novel"]["charts"]:
        for site in ch["sites"]:
            total = sum(p["n"] for p in site["composition"])
            assert total <= site["callable"]
            if site["composition"]:
                assert total == site["callable"]                      # nothing readable is silently dropped


def test_region_statistics_wait_for_enough_readable_residues(run):
    _, _, pack = run
    rows = pack["panels"]["amr_novel"]["regions_table"]["rows"]
    assert rows
    for row in rows:
        if isinstance(row[3], str):
            assert "too few readable residues" in row[3]
        else:
            assert row[3] >= 10 and row[4] <= row[3]


def test_the_novel_panel_names_no_sample(run):
    fx, _, pack = run
    blob = json.dumps(pack["panels"]["amr_novel"])
    for sid in fx["samples"]:
        assert sid not in blob


# ---------------------------------------------------------------- minority variants (panel 5)
@pytest.fixture(scope="module")
def minor_run(tmp_path_factory):
    fx = F.make_amr_run(tmp_path_factory.mktemp("amrminor"), with_isnv=True)
    R = C.Results(fx["results"], fx["run"])
    return fx, R, PACK.build(R)


def test_detection_power_is_arithmetic_and_matches_the_binomial():
    from genosuv.dashboard.amr import _detection_power
    rows = _detection_power([100], [0.05])
    # P(at least 3 of 100 reads carry a 5% allele) = 1 - P(0) - P(1) - P(2)
    import math
    miss = sum(math.comb(100, i) * 0.05 ** i * 0.95 ** (100 - i) for i in range(3))
    assert rows[0]["points"][0]["power"] == pytest.approx(1 - miss, abs=1e-3)
    deeper = _detection_power([50, 100, 400], [0.05])[0]["points"]
    assert [p["power"] for p in deeper] == sorted(p["power"] for p in deeper)   # deeper can only help
    rarer = _detection_power([200], [0.01, 0.1])
    assert rarer[0]["points"][0]["power"] < rarer[1]["points"][0]["power"]


def test_the_curves_are_shown_even_when_no_within_host_table_exists(run):
    _, _, pack = run
    panel = pack["panels"]["amr_minor"]
    assert panel["status"] == "not_assessed"
    assert panel["power"], "what a depth could have found needs no sample data, so it shows anyway"
    assert panel["context"]["gate_depth"] >= 1


def test_samples_below_the_depth_gate_are_counted_apart_from_samples_with_nothing(minor_run):
    _, _, pack = minor_run
    panel = pack["panels"]["amr_minor"]
    assert panel["status"] == "ok"
    labels = {row["label"]: row["n"] for row in panel["coverage"]}
    assert labels["Deep enough to assess"] == F.N_MINOR + F.N_MINOR_STRAND
    assert labels["Below the depth gate"] == F.N_MINOR_SHALLOW
    assert "not the same as no minority variant" in panel["note"]


def test_the_strand_gate_is_reported_rather_than_silently_dropping_readings(minor_run):
    _, _, pack = minor_run
    gates = dict(pack["panels"]["amr_minor"]["gates"]["rows"])
    assert gates["PASS"] == F.N_MINOR + F.N_MINOR_SHALLOW
    assert gates["FILTERED"] == F.N_MINOR_STRAND
    assert gates["excluded: strand_bias"] == F.N_MINOR_STRAND


def test_frequency_bands_are_aggregates_with_small_bands_withheld(minor_run):
    _, R, pack = minor_run
    panel = pack["panels"]["amr_minor"]
    for marker in panel["distribution"]:
        for band in marker["bins"]:
            assert band["masked"] or band["n"] == 0 or band["n"] >= R.k
            if band["masked"]:
                assert band["n"] is None
    blob = json.dumps(panel)
    assert "alt_freq" not in blob                                   # no per-reading frequency travels to the page


def test_the_depth_against_frequency_grid_withholds_small_cells(minor_run):
    _, R, pack = minor_run
    for row in pack["panels"]["amr_minor"]["grid"]:
        for cell in row["cells"]:
            if cell["value"] is None:
                assert cell["text"] == f"<{R.k}"
            else:
                assert cell["value"] == 0 or cell["value"] >= R.k


def test_the_minority_panel_names_no_sample(minor_run):
    fx, _, pack = minor_run
    blob = json.dumps(pack["panels"]["amr_minor"])
    for sid in fx["samples"]:
        assert sid not in blob
    assert "LAB/SECRET" not in blob


# ---------------------------------------------------------------- spread (panel 6)
@pytest.fixture(scope="module")
def tree_run(tmp_path_factory):
    fx = F.make_amr_run(tmp_path_factory.mktemp("amrtree"), with_tree=True)
    R = C.Results(fx["results"], fx["run"])
    return fx, R, PACK.build(R)


def test_the_planted_single_origin_is_recovered(tree_run):
    _, _, pack = tree_run
    panel = pack["panels"]["amr_spread"]
    assert panel["status"] == "ok"
    got = next(d for d in panel["dumbbell"] if d["marker_id"] == F.MARKER_ID)
    assert got["carriers"] == F.N_CARRIERS                          # every carrier sits in one clade in this fixture
    assert got["origins"] == 1 and got["ratio"] == float(F.N_CARRIERS)
    assert "one change spreading" in got["reading"]


def test_a_marker_nobody_carries_gets_no_origin_count(tree_run):
    _, _, pack = tree_run
    waiting = {r[0]: r[2] for r in pack["panels"]["amr_spread"]["waiting"]["rows"]}
    assert "SYN-2" in waiting and "no readable tip carries it" in waiting["SYN-2"]


def test_an_unreadable_tip_is_not_counted_as_a_non_carrier():
    from genosuv import phylo
    root, nodes = phylo.parse_newick("((t1:1,t2:1)n1:1,(t3:1,t4:1)n2:1);")
    all_read = phylo.fitch_states(root, nodes, {"t1": "carrier", "t2": "other", "t3": "other", "t4": "other"}, prefer="other")
    partly = phylo.fitch_states(root, nodes, {"t1": "carrier", "t3": "other"}, prefer="other")
    assert all_read["introductions"]["carrier"] == 1
    assert partly["introductions"]["carrier"] == 1                  # dropping unread tips cannot invent an origin


def test_lineage_shares_carry_intervals_and_respect_k(tree_run):
    _, R, pack = tree_run
    for row in pack["panels"]["amr_spread"]["rows"]:
        assert row["lo"] <= row["value"] <= row["hi"]
        assert row["hits"] == 0 or (row["hits"] >= R.k and row["n"] - row["hits"] >= R.k)


def test_the_spread_panel_claims_no_transmission(tree_run):
    _, _, pack = tree_run
    text = json.dumps(pack["panels"]["amr_spread"]).lower()
    for phrase in ("infected", "transmission event occurred", "spread from", "outbreak"):
        assert phrase not in text or "not a transmission event" in text
    assert "not a transmission event" in text


def test_the_spread_panel_names_no_sample(tree_run):
    fx, _, pack = tree_run
    blob = json.dumps(pack["panels"]["amr_spread"])
    for sid in fx["samples"]:
        assert sid not in blob


def test_without_a_tree_the_origins_half_is_simply_absent(run):
    _, _, pack = run
    panel = pack["panels"]["amr_spread"]
    if panel["status"] == "ok":
        assert not panel["dumbbell"]
    else:
        assert panel["status"] in ("not_assessed", "insufficient")


# ---------------------------------------------------------------- time and place (panel 7)
def test_each_place_carries_its_own_denominator_and_interval(run):
    _, R, pack = run
    panel = pack["panels"]["amr_spacetime"]
    assert panel["status"] == "ok"
    points = panel["by_place"][panel["start"]]
    assert points
    for pt in points:
        if pt["state"] == "ok":
            assert pt["lo"] <= pt["value"] <= pt["hi"]
            assert pt["carriers"] == 0 or (pt["carriers"] >= R.k and pt["n"] - pt["carriers"] >= R.k)
        else:
            assert pt["value"] is None and pt["label"]


def test_a_place_without_enough_readable_genomes_is_not_shown_rather_than_zero(run):
    _, _, pack = run
    panel = pack["panels"]["amr_spacetime"]
    for series in (panel["by_place"], panel["by_quarter"]):
        for points in series.values():
            for pt in points:
                if pt["state"] != "ok":
                    assert pt["value"] is None
                    assert "not shown" in pt["label"] or "too few" in pt["label"]
    assert "never drawn as zero" in panel["caption"]


def test_the_map_carries_only_the_places_this_run_holds(run):
    _, _, pack = run
    panel = pack["panels"]["amr_spacetime"]
    drawn = {b["name"] for b in panel["boundaries"]}
    assert drawn and drawn <= set(panel["places"])                   # not a whole country of outlines
    for poly in panel["boundaries"]:
        assert poly["type"] in ("Polygon", "MultiPolygon") and poly["coordinates"]


def test_the_trend_waits_for_four_quarters(run):
    _, _, pack = run
    panel = pack["panels"]["amr_spacetime"]
    assert panel["enough_quarters"] == (len(panel["quarters"]) >= 4)
    if not panel["enough_quarters"]:
        assert "at least four are needed" in panel["note"]
    assert "No trend test is reported" in panel["note"]


def test_the_place_by_quarter_cells_respect_k(run):
    _, R, pack = run
    for rows in pack["panels"]["amr_spacetime"]["matrix"].values():
        for row in rows:
            for cell in row["cells"]:
                if cell["value"] is None:
                    assert cell["text"] in ("", f"<{R.k}")
                else:
                    assert cell["n"] >= R.k


def test_the_time_and_place_panel_names_no_sample(run):
    fx, _, pack = run
    blob = json.dumps(pack["panels"]["amr_spacetime"])
    for sid in fx["samples"]:
        assert sid not in blob
    assert "LAB/SECRET" not in blob
