"""The coverage-truth and relatedness pack: planted coverage and relatedness recovered, and nothing said about transmission."""
import json

import pytest

import posmaprun as F
from genosuv import posmap
from genosuv.dashboard import alignment as A
from genosuv.dashboard import common as C


class _FakeResults:
    """Just enough of common.Results to build the pack from planted sequences, with no pipeline run."""

    def __init__(self, ref, seqs, rows, k=5):
        self.k = k
        self.segments = ["S"]
        self._ref = ref
        self._seqs = seqs
        self.table = rows
        self.params = {"min_depth": 10}

    def tsv(self, rel):
        return []

    def glob(self, pattern):
        return []

    def genome_ready(self, rows=None, completeness=0.9, min_depth=None):
        ready = sum(1 for r in self.table if (C.num(r.get("completeness_S")) or 0) >= completeness)
        return {"ready": ready, "assessed": len(self.table), "total": len(self.table), "completeness": completeness, "min_depth": 10}


@pytest.fixture(scope="module")
def built():
    ref = F.reference()
    seqs, kind = F.make_sequences(ref)
    rows = []
    for sample in sorted(seqs):
        ct = F.ct_of(sample)
        called = sum(1 for b in seqs[sample] if b.upper() in "ACGT")
        rows.append({"sample_id": sample, "lab_id": "LAB/SECRET/" + sample, "result": "POSITIVE",
                     "state": "Bauchi" if sample.endswith(("0", "2", "4", "6", "8")) else "Taraba",
                     "ct_l": "" if ct is None else f"{ct:.1f}", "completeness_S": f"{called / len(ref):.4f}",
                     "collection_date": "2023-05-15"})
    R = _FakeResults(ref, seqs, rows)
    S = A._S(R)
    S._seqs = {"S": seqs}
    S._tracks = {"S": posmap.classify(ref, seqs)}
    return ref, seqs, kind, R, S


def test_the_coverage_track_shows_the_planted_hole_and_the_planted_truncation(built):
    _, _, _, _, S = built
    panel = A.p_coverage(S)
    assert panel["status"] == "ok"
    bins = panel["charts"][0]["bins"]
    hole = [b for b in bins if b["start"] >= F.MASK_START and b["end"] <= F.MASK_START + F.MASK_LEN]
    assert hole and all(b["masked"] > 0 for b in hole)
    tail = [b for b in bins if b["start"] > F.TRUNC]
    assert tail and all(b["absent"] > 0 for b in tail)
    assert all(b["called"] + b["masked"] + b["absent"] <= 1.0001 for b in bins)


def test_recovery_falls_as_the_planted_ct_rises(built):
    _, _, _, _, S = built
    panel = A.p_ct_recovery(S)
    assert panel["status"] == "ok"
    shares = [r["value"] for r in panel["rows"]]
    assert shares == sorted(shares, reverse=True)                  # the planted bands recover less as Ct rises
    for r in panel["rows"]:
        assert r["lo"] <= r["value"] <= r["hi"] and r["n"] >= S.k


def test_identical_genomes_are_found_and_poorly_covered_ones_are_refused(built):
    _, seqs, _, _, S = built
    panel = A.p_neighbours(S)
    assert panel["status"] == "ok"
    rows = posmap.neighbours(S.tracks["S"], seqs, matrix=S.pair_matrix("S"))
    by = {r["sample"]: r for r in rows}
    assert by["twin_a"]["nearest_differences"] == 0 and by["twin_b"]["nearest_differences"] == 0
    full = posmap.distance(S.tracks["S"]["clean"], S.tracks["S"]["two_snp"], seqs["clean"], seqs["two_snp"])
    assert full["differences"] == len(F.SNP_POS)                    # over the whole genome, the planted two
    # Its nearest neighbour may differ at fewer positions, because a partly masked genome shares fewer of them:
    # that is the point of counting over shared callable positions, so the nearest can only be smaller, never larger.
    assert by["two_snp"]["nearest_differences"] <= len(F.SNP_POS)
    assert by["half_masked"]["comparable_genomes"] < len(rows) - 1  # it cannot be compared with everything


def test_cluster_counts_are_reported_at_several_thresholds_and_both_linkages(built):
    _, _, _, _, S = built
    panel = A.p_clusters(S)
    assert panel["status"] == "ok"
    linkages = {s["linkage"] for s in panel["series"]}
    assert linkages == {"single", "complete"}
    for s in panel["series"]:
        groups = [p["groups"] for p in s["points"]]
        assert groups == sorted(groups)                             # a looser threshold never makes fewer groups
    assert "no single threshold should be quoted" in panel["note"]


def test_the_pack_never_names_a_sample_or_claims_transmission(built):
    _, seqs, _, R, S = built
    pack = A.build(R)
    blob = json.dumps(pack)
    assert "LAB/SECRET" not in blob
    for sample in seqs:
        assert f'"{sample}"' not in blob
    low = blob.lower()
    for phrase in ("transmitted from", "the source of infection is", "outbreak confirmed", "proves a link", "same chain of transmission"):
        assert phrase not in low
    assert "consistent with a shared source" in low                 # the page says plainly what a distance is not


def test_every_panel_is_json_safe_and_carries_a_table(built):
    _, _, _, R, _ = built
    pack = A.build(R)
    json.dumps(pack, allow_nan=False)
    for panel in pack["panels"].values():
        assert panel["status"] in ("ok", "not_assessed", "insufficient")
        if panel["status"] == "ok":
            assert panel["table"]["columns"], panel["id"]


def test_without_alignments_the_pack_blocks_and_names_what_it_needs():
    R = _FakeResults("ACGT" * 10, {}, [{"sample_id": "x", "result": "POSITIVE"}])
    pack = A.build(R)
    blocked = [p for p in pack["panels"].values() if p["status"] == "not_assessed"]
    assert len(blocked) >= 4
    assert all(p["need"] for p in blocked)
    assert pack["panels"]["al_limits"]["status"] == "ok"
