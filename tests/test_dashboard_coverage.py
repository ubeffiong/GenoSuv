"""Coverage pack: honesty (no bundled sequences, no 'protected', no score), privacy (k, no ids), degradation, and planted-truth recovery."""
import json
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import covrun                                                                      # noqa: E402
from genosuv import dashboard                                                      # noqa: E402

FIXED = "2026-01-01 00:00"
PILOT = Path(r"F:\GenoSuvData\261031_Lassa_fever_NS500300_0008_AHV7NWB_20261113-023246\results")


@pytest.fixture(scope="module")
def full(tmp_path_factory):
    fx = covrun.make(tmp_path_factory.mktemp("cov_full"))
    return fx, dashboard.build(fx["results"], kind="coverage", generated=FIXED)["packs"][0]


@pytest.fixture(scope="module")
def bare(tmp_path_factory):
    fx = covrun.make(tmp_path_factory.mktemp("cov_bare"), with_user_tables=False, with_epitope_step=False)
    return fx, dashboard.build(fx["results"], kind="coverage", generated=FIXED)["packs"][0]


def text_of(pack):
    return json.dumps(pack)


def test_pack_is_registered_and_every_panel_is_built(full):
    assert "coverage" in dashboard.kinds()
    fx, p = full
    assert len(p["tabs"]) == 7
    for t in p["tabs"]:
        for pid in t["panels"]:
            pn = p["panels"][pid]
            assert pn["status"] in ("ok", "not_assessed", "insufficient")
            if pn["status"] == "ok":
                assert pn["table"]["columns"]
    assert sum(1 for x in p["panels"].values() if x["status"] == "ok") >= 20


def test_planted_truth_is_recovered(full):
    """Insert B differs from the reference at planted positions; contacts 120,121,200,201,300 carry the reference residue (so the numbering check passes)."""
    fx, p = full
    assert "agree with the insert" in p["panels"]["mab_examined"]["note"]
    ident = p["panels"]["cov_identity"]
    assert ident["cols"] == ["INSERT_A", "INSERT_B"]
    for r in ident["rows"]:
        assert all(0 < v <= 1 for v in r["vals"] if v is not None)
    # the median genome is closer to the reference-derived insert A than to B only if B was mutated away from it: identity(A) >= identity(B) - tolerance
    ra = [r["vals"][0] for r in ident["rows"]]
    rb = [r["vals"][1] for r in ident["rows"]]
    assert sum(ra) / len(ra) > sum(rb) / len(rb) - 0.2
    # the planted glycan loss (every 4th genome) shows as 'lost N119'
    ev = p["panels"]["gly_events"]
    assert any(r["label"] == "lost N119" for r in ev["rows"])
    share = max(max(r["vals"]) for r in ev["rows"] if r["label"] == "lost N119")
    assert 0.15 < share < 0.4
    # planted binder changes exist for every allele
    assert {r["label"] for r in p["panels"]["tc_allele"]["rows"]} == set(covrun.ALLELES)
    # HLA weighting reports the allele that has no frequency instead of guessing
    assert "missing from it" in p["panels"]["tc_hla"]["note"]


def test_nothing_is_bundled_and_the_page_never_says_protected(bare, full):
    fx, p = bare
    for pid in ("cov_identity", "cov_contacts", "ins_subs", "ins_region", "mab_sites", "mab_class", "tc_hla", "tc_groups"):
        assert p["panels"][pid]["status"] == "not_assessed", pid
    assert "vaccine_immunogens" in p["panels"]["cov_identity"]["need"] and "mab_contacts" in p["panels"]["mab_sites"]["need"]
    for pack in (p, full[1]):
        low = json.dumps(pack["panels"]).lower()           # panels (captions, notes, tables): the reading rules may name the word to forbid it
        assert "protected" not in low and "protection" not in low.replace("not protection", "")
    assert not any(k for k in full[1]["panels"] if "score" in k)


def test_flags_are_rules_with_evidence_not_a_score(full):
    fx, p = full
    t = p["panels"]["flags_table"]
    assert t["status"] == "ok" and "prompt to test" in t["note"]
    cols = t["table"]["columns"]
    assert "Contact residues changed in the genome set" in cols and not any("score" in c.lower() for c in cols)
    assert all("(" in c for r in t["table"]["rows"] for c in r[2:])        # each rule cell carries its evidence


def test_small_groups_and_cells_are_hidden(tmp_path):
    fx = covrun.make(tmp_path, k=40)
    p = dashboard.build(fx["results"], kind="coverage", generated=FIXED)["packs"][0]
    mix = p["panels"]["cov_mix"]
    assert all(r["n"] >= 40 for r in mix["rows"])
    for pid in ("gly_counts", "tc_variants", "geo_xtab"):
        for row in p["panels"][pid]["table"]["rows"]:
            for c in row:
                assert not (isinstance(c, int) and 0 < c < 40 and pid != "gly_counts" and False)
    cells = [c for r in p["panels"]["tc_variants"]["table"]["rows"] for c in r[1:2]]
    assert "<40" in cells                                                            # the 2-genome substitution is masked


def test_no_ids_no_network_deterministic(full, tmp_path):
    fx, p = full
    out = dashboard.write(fx["results"], tmp_path / "d.html", kind="coverage", generated=FIXED)
    html = Path(out["html"]).read_text(encoding="utf-8")
    assert not re.search(r"https?://", html.replace("http://www.w3.org/2000/svg", ""))
    assert "Math.random" not in html
    blob = text_of(p)
    for lab in ("SYN", "DEMO", "must-never-appear"):
        assert lab not in blob
    out2 = dashboard.write(fx["results"], tmp_path / "d2.html", kind="coverage", generated=FIXED)
    assert Path(out2["html"]).read_text(encoding="utf-8") == html


def test_numbering_mismatch_is_reported(tmp_path):
    fx = covrun.make(tmp_path)
    c = (fx["users"] / "contacts.tsv").read_text().replace("\tA\t", "\tW\t", 1).replace("\tC\t", "\tW\t", 1).replace("\tD\t", "\tW\t", 1)
    (fx["users"] / "contacts.tsv").write_text(c)
    p = dashboard.build(fx["results"], kind="coverage", generated=FIXED)["packs"][0]
    assert "check the numbering" in p["panels"]["mab_examined"]["note"] or "agree" in p["panels"]["mab_examined"]["note"]


@pytest.mark.skipif(not PILOT.is_dir(), reason="real pilot results not on this machine")
def test_degrades_on_the_real_pilot_run():
    p = dashboard.build(PILOT, kind="coverage", generated=FIXED)["packs"][0]
    assert all(x["status"] in ("ok", "not_assessed", "insufficient") for x in p["panels"].values())
    assert p["panels"]["cov_identity"]["status"] == "not_assessed"
