"""Per-position evidence and relatedness: an unread position is never agreement, and never a difference."""
import pytest

import posmaprun as F
from genosuv import posmap


@pytest.fixture(scope="module")
def built():
    ref = F.reference()
    seqs, kind = F.make_sequences(ref)
    tracks = posmap.classify(ref, seqs)
    return ref, seqs, kind, tracks


def classes_of(track):
    return {c for _, _, c in track["runs"]}


def test_every_planted_coverage_problem_gets_its_own_class(built):
    _, _, _, tracks = built
    counts = {s: {} for s in tracks}
    for s, t in tracks.items():
        for start, end, cls in t["runs"]:
            counts[s][cls] = counts[s].get(cls, 0) + end - start + 1
    assert counts["clean"].get("called_ref") == F.REF_LEN
    assert counts["two_snp"].get("called_alt") == len(F.SNP_POS)
    assert counts["masked_mid"].get("masked") == F.MASK_LEN
    assert counts["truncated"].get("absent") == F.REF_LEN - F.TRUNC      # the genome stops; it does not disagree
    assert counts["deleted"].get("gap_deletion") == F.DEL_LEN
    assert counts["iupac"].get("ambiguous") == F.AMBIG_N


def test_a_truncated_end_is_absent_and_an_internal_hole_is_masked(built):
    _, _, _, tracks = built
    assert "masked" not in classes_of(tracks["truncated"])
    assert "absent" not in classes_of(tracks["masked_mid"])              # an internal N run is covered but unread


def test_run_length_encoding_round_trips(built):
    _, _, _, tracks = built
    for sample, track in tracks.items():
        flat = posmap.expand(track)
        assert len(flat) == F.REF_LEN, sample
        assert posmap.runs(flat) == track["runs"], sample


def test_summary_counts_what_each_genome_could_speak_to(built):
    _, _, _, tracks = built
    rows = {r["sample"]: r for r in posmap.summarise(tracks)}
    assert rows["clean"]["called"] == F.REF_LEN and rows["clean"]["identity_to_reference"] == 1.0
    assert rows["masked_mid"]["called"] == F.REF_LEN - F.MASK_LEN
    assert rows["truncated"]["truncated_3prime"] == F.REF_LEN - F.TRUNC
    assert rows["masked_mid"]["longest_unread_run"] == F.MASK_LEN
    assert rows["two_snp"]["identity_to_reference"] == pytest.approx(1 - len(F.SNP_POS) / F.REF_LEN, abs=1e-4)


def test_the_site_matrix_is_an_aggregate_with_no_sample_names(built):
    _, _, _, tracks = built
    bins = posmap.site_matrix(tracks, bin_size=50)
    assert len(bins) == F.REF_LEN // 50
    blob = str(bins)
    for sample in tracks:
        assert sample not in blob
    hole = [b for b in bins if b["start"] >= F.MASK_START and b["end"] <= F.MASK_START + F.MASK_LEN]
    assert all(b["masked"] >= 1 for b in hole)
    tail = [b for b in bins if b["start"] > F.TRUNC]
    assert all(b["absent"] >= 1 for b in tail)


def test_a_difference_is_counted_only_where_both_genomes_called_the_position(built):
    _, seqs, _, tracks = built
    d = posmap.distance(tracks["clean"], tracks["two_snp"], seqs["clean"], seqs["two_snp"])
    assert d["enough_overlap"] and d["differences"] == len(F.SNP_POS)
    twins = posmap.distance(tracks["twin_a"], tracks["twin_b"], seqs["twin_a"], seqs["twin_b"])
    assert twins["differences"] == 0
    # The masked genome shares fewer positions, and the hole is neither a match nor a difference.
    masked = posmap.distance(tracks["clean"], tracks["masked_mid"], seqs["clean"], seqs["masked_mid"])
    assert masked["shared"] == F.REF_LEN - F.MASK_LEN and masked["differences"] == 0


def test_too_little_shared_sequence_is_reported_rather_than_called_close(built):
    _, seqs, _, tracks = built
    d = posmap.distance(tracks["half_masked"], tracks["truncated"], seqs["half_masked"], seqs["truncated"])
    assert d["enough_overlap"] is False
    assert d["differences"] is None and d["reason"]
    # ... and with the gate relaxed the same pair does compare, so the refusal is the gate and not an error.
    relaxed = posmap.distance(tracks["half_masked"], tracks["truncated"], seqs["half_masked"], seqs["truncated"], min_overlap=100, min_share=0.1)
    assert relaxed["enough_overlap"] and relaxed["differences"] is not None


def test_distance_is_symmetric(built):
    _, seqs, _, tracks = built
    names = ["clean", "two_snp", "masked_mid", "deleted"]
    for a in names:
        for b in names:
            x = posmap.distance(tracks[a], tracks[b], seqs[a], seqs[b])
            y = posmap.distance(tracks[b], tracks[a], seqs[b], seqs[a])
            assert (x["differences"], x["shared"]) == (y["differences"], y["shared"])


def test_nearest_neighbour_only_counts_comparable_genomes(built):
    _, seqs, _, tracks = built
    rows = {r["sample"]: r for r in posmap.neighbours(tracks, seqs)}
    assert rows["twin_a"]["nearest_differences"] == 0
    assert rows["clean"]["comparable_genomes"] >= 2
    for row in rows.values():
        assert row["nearest_differences"] is None or row["shared_positions"] >= posmap.MIN_OVERLAP


def test_single_and_complete_linkage_answer_different_questions(built):
    _, seqs, _, tracks = built
    small = {k: tracks[k] for k in ("clean", "two_snp", "twin_a", "twin_b")}
    seq_small = {k: seqs[k] for k in small}
    single = posmap.clusters(small, seq_small, threshold=2, linkage="single")
    complete = posmap.clusters(small, seq_small, threshold=2, linkage="complete")
    assert any(len(g) == 4 for g in single)                              # two SNPs chains them all together
    assert max(len(g) for g in complete) == 4                            # every pair is within two here as well
    tight = posmap.clusters(small, seq_small, threshold=0, linkage="complete")
    assert sorted(len(g) for g in tight) == [1, 3]                       # only the identical genomes group at zero


def test_classify_site_is_explicit_about_every_symbol():
    assert posmap.classify_site("A", "A") == "called_ref"
    assert posmap.classify_site("A", "G") == "called_alt"
    assert posmap.classify_site("A", "N") == "masked"
    assert posmap.classify_site("A", "R") == "ambiguous"
    assert posmap.classify_site("A", "-") == "gap_deletion"
    assert posmap.classify_site("A", "") == "absent"


# ---------------------------------------------------------------- the pipeline step
def test_the_step_writes_tracks_summaries_and_a_matrix_without_identifiers(tmp_path):
    """`genosuv posmap` turns alignments into the denominators later analyses take their shares from."""
    import json

    from genosuv import metadata
    from genosuv.cli import main

    ref = F.reference()
    seqs, _ = F.make_sequences(ref)
    aln = tmp_path / "S.aln.fasta"
    aln.write_text(">REF_NC_000001|S\n" + ref + "\n" + "".join(f">{n}|S\n{s}\n" for n, s in seqs.items()), encoding="utf-8")
    out = tmp_path / "31_posmap"
    assert main(["posmap", str(aln), "--outdir", str(out), "--bin-size", "50"]) == 0

    matrix = metadata.read_tsv(out / "posmap_site_matrix.tsv")
    assert matrix and all(r["segment"] == "S" for r in matrix)
    blob = (out / "posmap_site_matrix.tsv").read_text(encoding="utf-8")
    for sample in seqs:
        assert sample not in blob                                    # the aggregate carries no sample identifier

    summary = {r["sample"]: r for r in metadata.read_tsv(out / "posmap_summary.tsv")}
    assert summary["clean"]["called"] == str(F.REF_LEN)
    assert int(summary["masked_mid"]["masked"]) == F.MASK_LEN
    assert int(summary["truncated"]["absent"]) == F.REF_LEN - F.TRUNC
    status = json.loads((out / "posmap_status.json").read_text(encoding="utf-8"))
    assert status["segments"][0]["reference"].startswith("REF")      # a reference record is used as the frame, not a sample


def test_the_step_refuses_an_alignment_with_nothing_to_compare(tmp_path, capsys):
    from genosuv.cli import main
    thin = tmp_path / "S.aln.fasta"
    thin.write_text(">only|S\nACGTACGTACGT\n", encoding="utf-8")
    assert main(["posmap", str(thin), "--outdir", str(tmp_path / "out")]) == 1
    assert "fewer than two sequences" in capsys.readouterr().out
