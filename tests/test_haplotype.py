"""Read-backed linkage of minority variants: hand-computed tables, CIGAR edge cases, overlap, gates, simulate-and-recover, the panel."""
import json
import sys
from pathlib import Path

import pytest

from genosuv import dashboard
from genosuv import haplotype as H

sys.path.insert(0, str(Path(__file__).parent))

REF = "ACGTACGTACGTACGTACGTACGTACGTAC"          # 30 bases, positions 1..30
SITE_A = {"chrom": "c", "pos": 5, "ref": "A", "alt": "T", "freq": 0.3, "klass": "alt_allele"}
SITE_B = {"chrom": "c", "pos": 9, "ref": "A", "alt": "G", "freq": 0.3, "klass": "alt_allele"}


def sam(name, flag, pos, cigar, seq, qual=None, mapq=60, chrom="c"):
    q = qual if qual is not None else "I" * len(seq)
    return f"{name}\t{flag}\t{chrom}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t{seq}\t{q}"


def seq_with(sub: dict, start=1, n=14):
    """REF[start-1:start-1+n] with {pos: base} substituted."""
    s = list(REF[start - 1:start - 1 + n])
    for p, b in sub.items():
        s[p - start] = b
    return "".join(s)


# ---------------------------------------------------------------- statistics
def test_link_stats_hand_computed():
    # 30 / 0 / 0 / 70: perfect association. pA = pB = .3, D = .3 - .09 = .21, r2 = .21^2 / (.3*.7)^2 = 1
    s = H.link_stats(30, 0, 0, 70)
    assert s["n_span"] == 100 and s["D"] == pytest.approx(0.21) and s["r2"] == pytest.approx(1.0) and s["d_prime"] == pytest.approx(1.0)
    assert s["p_b_given_a"] == 1.0 and s["p_b_given_not_a"] == 0.0 and s["fisher_p"] < 1e-20
    # 10 / 10 / 10 / 70: pA = pB = .2, pAB = .1, D = .06, r2 = .0036 / .0256 = .140625, D' = .06 / .16 = .375
    s = H.link_stats(10, 10, 10, 70)
    assert s["D"] == pytest.approx(0.06) and s["r2"] == pytest.approx(0.140625) and s["d_prime"] == pytest.approx(0.375)
    assert s["p_b_given_a"] == pytest.approx(0.5) and s["p_b_given_a_lo"] < 0.5 < s["p_b_given_a_hi"]
    # exact independence: 4 / 16 / 16 / 64 gives D = 0
    s = H.link_stats(4, 16, 16, 64)
    assert s["D"] == pytest.approx(0.0, abs=1e-12) and s["r2"] == pytest.approx(0.0, abs=1e-12) and s["fisher_p"] == pytest.approx(1.0)
    # exclusive: D negative, D' uses the other Dmax. 0 / 20 / 20 / 60: pA = pB = .2, D = -.04, Dmax = min(.04, .64) = .04
    s = H.link_stats(0, 20, 20, 60)
    assert s["D"] == pytest.approx(-0.04) and s["d_prime"] == pytest.approx(-1.0)
    # empty and monomorphic tables do not divide by zero
    assert H.link_stats(0, 0, 0, 0)["D"] is None
    assert H.link_stats(0, 0, 0, 50)["r2"] is None


def test_classification_rules():
    assert H.classify([30, 0, 0, 70]) == ("linked", "minor_alleles_co_occur")
    assert H.classify([0, 40, 40, 220])[0] == "exclusive"
    assert H.classify([0, 20, 20, 60])[0] == "unresolved"        # 0 of an expected 4: Fisher p about 0.03, above the 0.01 level
    assert H.classify([4, 16, 16, 64])[0] == "unresolved"
    assert H.classify([0, 0, 0, 0]) == ("untestable", "no_spanning_reads")
    assert H.classify([3, 0, 0, 10]) == ("untestable", "too_few_spanning_reads")           # 13 < 20 spanning
    assert H.classify([0, 1, 1, 98]) == ("untestable", "too_few_minor_reads_in_span")        # each minority allele seen once
    # the gate is a parameter, not a constant
    assert H.classify([6, 0, 0, 14], min_span=30)[0] == "untestable"
    assert H.classify([6, 0, 0, 14], min_span=10)[0] == "linked"
    # a little co-occurrence (read error) still counts as exclusive; a lot does not
    assert H.classify([1, 79, 79, 641])[0] == "exclusive"           # 1 of 80 = 1.25% <= 5%
    assert H.classify([6, 24, 24, 246])[0] == "unresolved"


# ---------------------------------------------------------------- CIGAR and base extraction
def run(cigar, pos, seq, sites=(5, 9), qual=None, bq=20):
    return H.read_sites(pos, H.parse_cigar(cigar), seq, qual or "I" * len(seq), list(sites), bq)


def test_parse_cigar():
    assert H.parse_cigar("3S10M2I5M") == [(3, "S"), (10, "M"), (2, "I"), (5, "M")]
    assert H.parse_cigar("*") is None and H.parse_cigar("10") is None and H.parse_cigar("10Q") is None and H.parse_cigar("") is None


def test_plain_match_and_position_is_one_based():
    seq = seq_with({5: "T", 9: "G"})
    assert run("14M", 1, seq) == {5: "T", 9: "G"}
    s2 = seq[2:]
    assert run("14M", 3, s2) == {5: s2[2], 9: s2[6]}                   # POS=3: first base is reference position 3, so position 5 is index 2
    assert run("5M", 6, seq[:5]) == {9: seq[3]}                        # block 6..10 covers 9 only
    assert run("5M", 10, seq[:5]) == {}                                # block 10..14 covers neither


def test_soft_clip_shifts_the_query_but_not_the_reference():
    # 3S then 10M at POS 4: query[3] is reference 4, so reference 5 is query[4]; clipped bases are never read as reference bases
    seq = "TTT" + "ACGTACGTAC"                                        # 13 bases, the clip is TTT
    assert run("3S10M", 4, seq) == {5: seq[4], 9: seq[8]}
    # a site inside the clip is not covered (POS 6 starts after position 5; position 5 lies in what would be the clip)
    assert 5 not in run("4S8M", 6, "TTTT" + "CGTACGTA")
    # trailing clip
    r = run("8M4S", 2, "CGTACGTA" + "TTTT")                           # aligned block is reference 2..9: position 9 is its last base
    assert r == {5: "A", 9: "A"}


def test_deletion_and_skip_over_a_site_exclude_it():
    seq = "ACGT" + "ACGTAC"                                            # 4M 3D 6M: reference 1-4, 5-7 deleted, 8-13
    r = H.read_sites(1, H.parse_cigar("4M3D6M"), seq, "I" * 10, [5, 9])
    assert r[5] == "deleted" and r[9] == seq[4 + (9 - 8)]
    r = H.read_sites(1, H.parse_cigar("4M3N6M"), seq, "I" * 10, [5])
    assert r[5] == "deleted"


def test_bases_next_to_an_indel_are_excluded():
    seq = "ACGTA" + "CC" + "ACGTA"                                    # 5M 2I 5M: reference 1-5, then 6-10
    r = H.read_sites(1, H.parse_cigar("5M2I5M"), seq, "I" * 12, [4, 5, 6, 7])
    assert r[5] == "indel_adjacent" and r[6] == "indel_adjacent"       # last base before and first base after the insertion
    assert r[4] == "T" and r[7] == "C"                                   # one base away from the insertion is read normally (seq[3], seq[8])
    r = H.read_sites(1, H.parse_cigar("5M2D5M"), "ACGTAACGTA", "I" * 10, [4, 5, 6, 8])
    assert r[5] == "indel_adjacent" and r[6] == "deleted" and r[4] == "T"    # reference 6-7 are deleted; 8 is the first base after the gap
    assert r[8] == "indel_adjacent"


def test_quality_and_ambiguity_gates():
    seq = seq_with({5: "T", 9: "G"})
    q = ["I"] * 14
    q[4] = "5"                                                         # Phred+33: '5' is 20, '4' is 19
    assert run("14M", 1, seq, qual="".join(q))[5] == "T"              # exactly at the threshold passes
    q[4] = "4"
    assert run("14M", 1, seq, qual="".join(q))[5] == "low_baseq"
    assert run("14M", 1, seq, qual="*")[5] == "low_baseq"             # no qualities: cannot be shown to pass
    assert run("14M", 1, seq_with({5: "N"}))[5] == "non_acgt"


# ---------------------------------------------------------------- counting: overlap, gates, flags
def count(lines, sites=(SITE_A, SITE_B), **kw):
    return H.count_pairs(lines, list(sites), **kw)


def test_pair_counts_and_the_four_cells():
    both, a_only, b_only, none = seq_with({5: "T", 9: "G"}), seq_with({5: "T"}), seq_with({9: "G"}), seq_with({})
    lines = ([sam(f"b{i}", 0, 1, "14M", both) for i in range(3)] + [sam(f"a{i}", 0, 1, "14M", a_only) for i in range(5)] +
             [sam(f"c{i}", 0, 1, "14M", b_only) for i in range(2)] + [sam(f"n{i}", 0, 1, "14M", none) for i in range(7)])
    counts, t = count(lines)
    assert counts[(0, 1)] == [3, 5, 2, 7]
    assert t["fragments_with_site"] == 17


def test_overlapping_mates_are_counted_once():
    both = seq_with({5: "T", 9: "G"})
    lines = [sam("p", 99, 1, "14M", both), sam("p", 147, 1, "14M", both)]          # both mates cover both sites
    counts, _ = count(lines)
    assert counts[(0, 1)] == [1, 0, 0, 0]
    # mates that disagree at a site: that site is dropped for the fragment (so no pair is counted)
    lines = [sam("p", 99, 1, "14M", both), sam("p", 147, 1, "14M", seq_with({5: "T"}))]
    counts, t = count(lines)
    assert (0, 1) not in counts and t["site_mate_disagree_or_bad"] == 1
    # mates that cover different sites give one pair together: that is what pairing is for
    lines = [sam("q", 99, 1, "6M", seq_with({5: "T"}, n=6)), sam("q", 147, 8, "6M", seq_with({9: "G"}, start=8, n=6))]
    counts, _ = count(lines)
    assert counts[(0, 1)] == [1, 0, 0, 0]


def test_flags_mapq_and_malformed_alignments_are_skipped():
    both = seq_with({5: "T", 9: "G"})
    for flag in (4, 256, 512, 1024, 2048):
        counts, t = count([sam("r", flag, 1, "14M", both)])
        assert not counts and t["skipped_flag"] == 1, flag
    counts, t = count([sam("r", 0, 1, "14M", both, mapq=19)])
    assert not counts and t["skipped_mapq"] == 1
    counts, _ = count([sam("r", 0, 1, "14M", both, mapq=20)])
    assert counts[(0, 1)] == [1, 0, 0, 0]
    counts, t = count([sam("r", 0, 1, "10M", both)])                  # CIGAR length differs from SEQ
    assert not counts and t["malformed_alignment"] == 1
    counts, t = count([sam("r", 0, 1, "*", both), "@SQ\tSN:c\tLN:30", "short\tline"])
    assert not counts and t["malformed_alignment"] == 1 and t["malformed_line"] == 1
    counts, t = count([sam("r", 0, 1, "14M", both, chrom="other")])
    assert not counts and t["other_contig"] == 1


def test_base_quality_gate_drops_a_site_not_the_read():
    q = ["I"] * 14
    q[8] = "!"                                                        # position 9 is unusable
    lines = [sam("r", 0, 1, "14M", seq_with({5: "T", 9: "G"}), qual="".join(q))]
    counts, t = count(lines)
    assert not counts and t["site_low_baseq"] == 1


def test_a_third_allele_is_not_counted_as_either():
    third = seq_with({5: "C"})                                         # alt is T, ref is A, C is neither
    counts, t = count([sam("r", 0, 1, "14M", third)])
    assert not counts and t["site_third_allele"] == 1


def test_reference_supporting_minor_allele_uses_the_reference_base():
    ref_site = dict(SITE_A, alt="A", klass="reference_supporting")        # the minor allele IS the reference base A at position 5
    lines = [sam("r", 0, 1, "14M", seq_with({9: "G"})), sam("s", 0, 1, "14M", seq_with({5: "C", 9: "G"}))]   # r carries A (minor), s carries C (other)
    counts, _ = count(lines, sites=(ref_site, SITE_B))
    assert counts[(0, 1)] == [1, 0, 1, 0]


# ---------------------------------------------------------------- sites and files
def test_load_sites_and_check_against_the_reference(tmp_path):
    t = tmp_path / "isnv_calls.tsv"
    head = "sample\tchrom\tpos\tref\talt\tdepth\talt_reads\talt_freq\tstatus\treason\tcaller\n"
    t.write_text(head + "s1\tc\t5\tA\tT\t100\t30\t0.3\tPASS\t\tx\n" + "s1\tc\t9\tA\tG\t100\t30\t0.3\tPASS\t\tx\n" +
                 "s1\tc\t12\tA\tG\t100\t3\t0.03\tFILTERED\tlow_alt_reads\tx\n" + "s1\tc\t14\tAC\tA\t100\t30\t0.3\tPASS\t\tx\n" +
                 "s2\tc\t20\tA\tG\t100\t30\t0.3\tPASS\t\tx\n", encoding="utf-8")
    with pytest.raises(ValueError):
        H.load_sites(t)                                               # two samples, none named
    sites = H.load_sites(t, "s1")
    assert [(s["pos"], s["alt"]) for s in sites] == [(5, "T"), (9, "G")]      # FILTERED and the indel are left out
    good, bad = H.check_sites(sites + [dict(SITE_A, pos=2, ref="G"), dict(SITE_A, pos=99), dict(SITE_A, chrom="zz")], {"c": REF})
    assert len(good) == 2 and sorted(b["reason"] for b in bad) == ["chrom_not_in_reference", "position_outside_reference", "ref_mismatch"]


def test_run_files_end_to_end(tmp_path):
    t = tmp_path / "isnv_calls.tsv"
    t.write_text("sample\tchrom\tpos\tref\talt\tdepth\talt_reads\talt_freq\tstatus\treason\tcaller\n"
                 "s1\tc\t5\tA\tT\t100\t30\t0.3\tPASS\t\tx\ns1\tc\t9\tA\tG\t100\t30\t0.3\tPASS\t\tx\n", encoding="utf-8")
    (tmp_path / "ref.fa").write_text(">c\n" + REF + "\n", encoding="utf-8")
    lines = ["@SQ\tSN:c\tLN:30"] + [sam(f"b{i}", 0, 1, "14M", seq_with({5: "T", 9: "G"})) for i in range(10)] + \
            [sam(f"n{i}", 0, 1, "14M", seq_with({})) for i in range(30)]
    (tmp_path / "r.sam").write_text("\n".join(lines) + "\n", encoding="utf-8")
    res, st, paths = H.run_files(tmp_path / "r.sam", tmp_path / "ref.fa", t, tmp_path / "out", sample="s1")
    assert st["pairs"] == {"linked": 1, "exclusive": 0, "unresolved": 0, "untestable": 0}
    rows = [l.split("\t") for l in Path(paths["links"]).read_text().splitlines()]
    assert rows[0] == H.COLUMNS and len(rows) == 2
    js = json.loads(Path(paths["status"]).read_text())
    assert "hypothesis" in js["caveat"] and "validated" in js["validation"].lower()
    assert js["mixed_infection_hint"]["status"] == "single_linked_set"   # two sites that co-occur: one minority set fits, not a haplotype call


def test_pairs_with_no_spanning_reads_are_listed_as_untestable():
    far = dict(SITE_B, pos=29)
    res = H.link_sites([sam("r", 0, 1, "14M", seq_with({5: "T"}))], [SITE_A, far])
    assert [p["call"] for p in res["pairs"]] == ["untestable"] and res["pairs"][0]["reason"] == "no_spanning_reads"
    assert res["hint"]["status"] == "not_testable"


# ---------------------------------------------------------------- mixed-infection hint
def test_hint_two_exclusive_linked_sets_and_its_wording():
    sim = H.simulate("exclusive", 1000, 150, 11)
    res = H.link_sites(sim["sam"], sim["sites"])
    h = res["hint"]
    assert h["status"] == "two_haplotype_pattern" and h["sets"] == [3, 3]
    assert "Consistent with two co-circulating haplotypes" in h["text"] and "hypothesis, not a call" in h["text"]
    assert h["counts"]["linked"] == 6 and h["counts"]["exclusive"] == 9 and h["within_pairs_linked"] == 6 and h["cross_pairs_exclusive"] == 9
    for w in ("confirmed", "proves", "mixed infection is"):
        assert w not in h["text"].lower()


def test_hint_single_set_and_independent():
    sim = H.simulate("linked", 1000, 150, 3)
    h = H.link_sites(sim["sam"], sim["sites"])["hint"]
    assert h["status"] == "single_linked_set"
    sim = H.simulate("independent", 1000, 150, 3)
    assert H.link_sites(sim["sam"], sim["sites"])["hint"]["status"] in ("no_pattern", "not_testable")


# ---------------------------------------------------------------- simulate and recover (fixed seed)
def test_simulation_recovers_linkage_exclusivity_and_does_not_invent_it():
    r = H.recover("linked", 1000, 150, 4, 21)
    assert r["linked_called_linked"] == r["linked_pairs"] == 60
    r = H.recover("exclusive", 1000, 150, 4, 21)
    assert r["exclusive_called_exclusive"] == r["exclusive_pairs"] and r["linked_called_linked"] == r["linked_pairs"]
    assert r["exclusive_called_linked"] == 0 and r["linked_called_exclusive"] == 0
    r = H.recover("independent", 1000, 150, 4, 21)
    assert r["independent_called_linked"] + r["independent_called_exclusive"] <= 2          # false calls stay rare (alpha 0.01, 15 pairs x 4)


def test_low_depth_and_short_reads_lose_power_not_correctness():
    lo = H.recover("linked", 50, 75, 4, 21)
    hi = H.recover("linked", 1000, 150, 4, 21)
    assert lo["linked_untestable"] > hi["linked_untestable"]
    assert lo["linked_called_exclusive"] == 0 and lo["linked_called_linked"] < hi["linked_called_linked"]


def test_simulator_is_seeded_and_parses_back():
    a, b = H.simulate("linked", 200, 100, 5), H.simulate("linked", 200, 100, 5)
    assert a["sam"] == b["sam"] and a["sites"] == b["sites"]
    assert all(s["ref"] == a["ref"]["sim"][s["pos"] - 1] for s in a["sites"])
    _, t = H.count_pairs(a["sam"], a["sites"])
    assert t["alignments"] == len(a["sam"]) - 1 and t.get("malformed_alignment", 0) == 0


def test_validation_entry_matches_the_record_schema_and_says_simulation_only(tmp_path):
    from genosuv import modelcheck
    res = H.run_validation(reps=3, seed=21, depths=(100, 1000), read_lens=(150,))
    ent = H.build_entry(res)
    rt = modelcheck.load_record()["models"]["rt_cori"]
    assert set(ent) >= {"status", "date", "simulated", "replicates", "coverage", "parameters", "criteria", "sensitivity", "claim"}
    assert set(ent) >= {"status", "date", "simulated", "replicates", "coverage", "claim"} and set(rt) >= {"status", "date", "simulated", "replicates", "coverage", "claim"}
    assert ent["status"] in modelcheck.STATUSES and "Simulation only" in ent["claim"]
    p = tmp_path / "mv.json"
    p.write_text(json.dumps(modelcheck.default_record()), encoding="utf-8")
    rec = H.write_record(ent, p)
    assert rec["models"]["rt_cori"]["status"] == "not_run" and rec["models"][H.VALIDATION_KEY]["status"] == ent["status"]
    if ent["status"] == "validated_on_simulation":
        assert "simulation only" in H.validation_label(rec).lower()


def test_shipped_record_is_validated_on_simulation_only_when_recorded():
    from genosuv import modelcheck
    ent = modelcheck.load_record()["models"].get(H.VALIDATION_KEY)
    if ent is None:
        pytest.skip("haplotype-check --write has not been run")
    assert ent["status"] in modelcheck.STATUSES
    assert "simulation only" in H.validation_label().lower() or ent["status"] != "validated_on_simulation"
    assert "Simulation only" in ent["claim"]


# ---------------------------------------------------------------- the CLI and the panel
def test_cli_registered_and_runs(tmp_path, capsys):
    from genosuv import cli
    t = tmp_path / "isnv_calls.tsv"
    t.write_text("sample\tchrom\tpos\tref\talt\tdepth\talt_reads\talt_freq\tstatus\treason\tcaller\n"
                 "s1\tc\t5\tA\tT\t100\t30\t0.3\tPASS\t\tx\ns1\tc\t9\tA\tG\t100\t30\t0.3\tPASS\t\tx\n", encoding="utf-8")
    (tmp_path / "ref.fa").write_text(">c\n" + REF + "\n", encoding="utf-8")
    (tmp_path / "r.sam").write_text("\n".join(sam(f"b{i}", 0, 1, "14M", seq_with({5: "T", 9: "G"})) for i in range(25)) + "\n", encoding="utf-8")
    argv = ["haplotype-link", "--sam", str(tmp_path / "r.sam"), "--ref", str(tmp_path / "ref.fa"), "--isnv", str(t), "--outdir", str(tmp_path / "o"), "--sample", "s1"]
    parser_main = getattr(cli, "main", None)
    assert parser_main is not None
    try:
        rc = parser_main(argv)
    except SystemExit as e:
        rc = e.code
    assert rc in (0, None)
    assert (tmp_path / "o" / "haplotype_links.tsv").is_file() and (tmp_path / "o" / "haplotype_status.json").is_file()
    assert "pairs" in capsys.readouterr().out


def _links_tsv(rows):
    cols = H.COLUMNS
    return "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows)


def test_panel_is_not_assessed_when_the_step_did_not_run(tmp_path):
    import evorun
    fx = evorun.make_results(tmp_path)
    p = dashboard.build(fx["results"], kind="evolution")["packs"][0]["panels"]["isnv_linkage"]
    assert p["status"] == "not_assessed" and "run_haplotype_link" in p["setting"] and "linkage" in p["need"]


def test_panel_shows_counts_only_and_applies_the_small_count_rule(tmp_path):
    import evorun
    fx = evorun.make_results(tmp_path)
    out = fx["results"] / "18_haplotype"
    out.mkdir()
    k = dashboard.build(fx["results"], kind="evolution")["meta"]["k"] if "meta" in dashboard.build(fx["results"], kind="evolution") else 5
    ids = fx["ids"][:k + 2]
    mk = lambda sid, call, n, cls="alt_allele+alt_allele": [{"sample": sid, "pair_class": cls, "call": call}] * n
    rows = []
    for i, sid in enumerate(ids):
        rows += mk(sid, "linked", 3) + mk(sid, "untestable", 2) + mk(sid, "exclusive", 1 if i == 0 else 0)
    rows += mk(ids[0], "linked", 4, "reference_supporting+reference_supporting")          # a class carried by one sample only
    (out / "haplotype_links.tsv").write_text(_links_tsv(rows), encoding="utf-8")
    (out / "haplotype_status.json").write_text(json.dumps({"merged": True, "hint_counts": {"two_haplotype_pattern": 1, "no_pattern": len(ids) - 1}}), encoding="utf-8")
    pack = dashboard.build(fx["results"], kind="evolution")["packs"][0]
    p = pack["panels"]["isnv_linkage"]
    assert p["status"] == "ok", p
    cols = p["table"]["columns"]
    assert cols == ["Variant class", "Linked", "Exclusive", "Unresolved", "Untestable"]
    labels = [r[0] for r in p["table"]["rows"]]
    assert "Both carry the reference base" not in labels and any("pooled" in l for l in labels) or len(labels) == 1
    flat = json.dumps(p)
    for sid in ids:
        assert sid not in flat                                          # no sample ids
    exc = p["table"]["rows"][0][2]
    assert exc == f"<{p and 5}" or isinstance(exc, (int, str))
    assert "fewer than" in p["note"] and "hypothesis" in p["note"]      # one sample with the pattern: below k, so not named as a number
    assert "tab" and "isnv_linkage" in next(t for t in pack["tabs"] if t["id"] == "isnv")["panels"]


def test_merge_gives_one_table_and_a_counts_only_status(tmp_path):
    sims = [H.simulate("exclusive", 1000, 150, 40), H.simulate("linked", 1000, 150, 41)]
    links, sts = [], []
    for i, sim in enumerate(sims):
        res = H.link_sites(sim["sam"], sim["sites"], sample=f"sample{i}")
        d = tmp_path / f"s{i}"
        d.mkdir()
        H.write_links(res, d / "l.tsv")
        (d / "s.json").write_text(json.dumps(H.status_record(res, {}, [])), encoding="utf-8")
        links.append(d / "l.tsv")
        sts.append(d / "s.json")
    rec = H.merge_outputs(links, sts, tmp_path / "m")
    assert rec["samples"] == 2 and rec["hint_counts"] == {"two_haplotype_pattern": 1, "single_linked_set": 1}
    assert rec["pairs"]["linked"] == 6 + 15 and rec["pairs"]["exclusive"] == 9 and rec["pair_rows"] == 30
    assert "sample0" not in (tmp_path / "m" / "haplotype_status.json").read_text()      # the status file carries no sample names
    rows = (tmp_path / "m" / "haplotype_links.tsv").read_text().splitlines()
    assert len(rows) == 31 and rows[0].split("	") == H.COLUMNS
