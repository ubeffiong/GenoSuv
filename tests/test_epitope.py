"""Epitope windows, binder calls, the NetMHCpan/NetNGlyc parsers (on fixtures: NOT run against the licensed programs), the glycosylation
scan, and (where mhcflurry and its models are installed) a real MHCflurry run."""
import importlib.util
import subprocess
from pathlib import Path

import pytest

from genosuv import epitope, pathogens
from genosuv.cli import main
from genosuv.seqio import read_fasta, write_fasta

REF = pathogens.active().antigen["protein"]            # 491 residues; sequons at 79, 89, 99, 109, 119, 167, 224, 365 ...


def sub(prot: str, pos: int, new: str) -> str:
    return prot[:pos - 1] + new + prot[pos:]


class FakePredictor(epitope.Predictor):
    """Deterministic stand-in: a peptide 'binds' when it starts with a letter in the allele's favourite set."""
    name = "fake"

    def __init__(self, strong=set("LIVM")):
        self.strong = strong

    def predict(self, peptides, alleles):
        return {(p, a): ({"affinity_nm": 50.0, "rank": 0.5} if p[0] in self.strong else {"affinity_nm": 9000.0, "rank": 30.0}) for p in peptides for a in alleles}


# ---------------------------------------------------------------- parsing of settings
def test_alleles_and_lengths():
    assert epitope.canon_allele("hla-a0201") == "HLA-A*02:01" and epitope.canon_allele("B*07:02") == "HLA-B*07:02" and epitope.canon_allele("HLA-A02:01") == "HLA-A*02:01"
    assert epitope.parse_alleles("HLA-A*02:01, A*02:01 ,B0702") == ["HLA-A*02:01", "HLA-B*07:02"]
    for bad in ("HLA-Z*01:01", "A*2:1", ""):
        with pytest.raises(ValueError):
            epitope.parse_alleles(bad)
    assert epitope.parse_lengths("8-11") == [8, 9, 10, 11] and epitope.parse_lengths("9") == [9] and epitope.parse_lengths("8,10") == [8, 10]
    for bad in ("7-9", "9-16", "x", ""):
        with pytest.raises(ValueError):
            epitope.parse_lengths(bad)
    assert len(epitope.DEFAULT_ALLELES) >= 6 and epitope.parse_alleles(epitope.DEFAULT_ALLELES) == epitope.DEFAULT_ALLELES


# ---------------------------------------------------------------- windows
def test_windows_span_each_change_and_carry_the_sample_peptide():
    prot = sub(REF, 100, "W" if REF[99] != "W" else "A")
    wins, notes = epitope.variant_windows(REF, prot, (9,))
    assert len(wins) == 9 and notes == []                              # every 9-mer that contains position 100
    assert {w["start"] for w in wins} == set(range(92, 101))
    w = next(w for w in wins if w["start"] == 100)
    assert w["ref_peptide"] == REF[99:108] and w["var_peptide"][0] == prot[99] and w["variants"] == [f"{REF[99]}100{prot[99]}"]
    assert epitope.variant_windows(REF, REF, (8, 9, 10, 11)) == ([], [])


def test_two_changes_in_one_window_give_one_variant_peptide_and_unknowns_are_skipped_not_mutated():
    prot = sub(sub(REF, 100, "W"), 103, "W")
    wins, _ = epitope.variant_windows(REF, prot, (9,))
    both = next(w for w in wins if w["start"] == 98)
    assert both["var_peptide"][2] == "W" and both["var_peptide"][5] == "W" and len(both["variants"]) == 2
    unk = sub(REF, 100, "X")
    wins, notes = epitope.variant_windows(REF, unk, (9,))
    assert wins == [] and "unknown in the sample" in notes[0]                  # missing data is not a variant


def test_deletion_and_insertion_windows():
    dele = REF[:99] + REF[102:]                                           # delete residues 100-102
    wins, notes = epitope.variant_windows(REF, dele, (9, 10))
    assert wins and all(8 <= len(w["var_peptide"]) <= 15 for w in wins) and any("del" in v for w in wins for v in w["variants"])
    ins = REF[:99] + "WWW" + REF[99:]
    wins, _ = epitope.variant_windows(REF, ins, (9,))
    assert wins and any(len(w["var_peptide"]) == 12 for w in wins)


# ---------------------------------------------------------------- calls
def test_binder_rule_and_change_labels():
    assert epitope.is_binder(100, 1.0) is True and epitope.is_binder(100, 5.0) is False and epitope.is_binder(900, 1.0) is False
    assert epitope.is_binder(None, 1.0) is True and epitope.is_binder(100, None) is True and epitope.is_binder(None, None) is None
    assert epitope.change_label(True, False) == "binder_loss" and epitope.change_label(False, True) == "binder_gain"
    assert epitope.change_label(True, True) == "both_bind" and epitope.change_label(False, False) == "both_nonbinders" and epitope.change_label(None, True) == "not_predicted"


def test_predict_samples_loss_gain_and_summary():
    # the fake predictor binds peptides starting with L/I/V/M. Find a window start whose reference residue is one of them.
    p = next(i for i in range(120, 300) if REF[i - 1] in "LIVM")
    lost = sub(REF, p, "D")                                               # a binder becomes a non-binder at its first residue
    q = next(i for i in range(320, 450) if REF[i - 1] not in "LIVM")
    gained = sub(REF, q, "L")
    rows, notes = epitope.predict_samples(REF, {"lost": lost, "gain": gained, "same": REF}, FakePredictor(), ["HLA-A*02:01", "HLA-B*07:02"], (9,))
    assert not any(r["sample"] == "same" for r in rows)
    ls = [r for r in rows if r["sample"] == "lost" and r["ref_start"] == p]
    assert {r["change"] for r in ls} == {"binder_loss"} and {r["allele"] for r in ls} == {"HLA-A*02:01", "HLA-B*07:02"}
    gs = [r for r in rows if r["sample"] == "gain" and r["ref_start"] == q]
    assert {r["change"] for r in gs} == {"binder_gain"} and gs[0]["backend"] == "fake"
    srows, vrows = epitope.summarise(rows, ["lost", "gain", "same"])
    by = {r["sample"]: r for r in srows}
    assert by["lost"]["binder_loss_calls"] >= 2 and by["gain"]["binder_gain_calls"] >= 2 and by["same"]["windows_tested"] == 0
    assert {v["variant"] for v in vrows} == {f"{REF[p - 1]}{p}D", f"{REF[q - 1]}{q}L"}


# ---------------------------------------------------------------- NetMHCpan (fixture text, not the real program)
NETMHCPAN = """# NetMHCpan version 4.1

# Input is in PEPTIDE format

# Peptide length 9

# Make binding affinity predictions

HLA-A02:01 : Distance to training data  0.000 (using nearest neighbor HLA-A02:01)

-----------------------------------------------------------------------------------------------------------------------------------------------------------
 Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity   Score_EL %Rank_EL  Score_BA %Rank_BA  Aff(nM)   BindLevel
-----------------------------------------------------------------------------------------------------------------------------------------------------------
   1 HLA-A*02:01       LLWNAYTTL  LLWNAYTTL  0  0  0  0  0    LLWNAYTTL         PEPLIST 0.9124530   0.0215 0.8123450   0.0310     12.50 <= SB
   1 HLA-A*02:01       DLWNAYTTL  DLWNAYTTL  0  0  0  0  0    DLWNAYTTL         PEPLIST 0.0012300  12.5000 0.1123450  18.0000  21500.20
-----------------------------------------------------------------------------------------------------------------------------------------------------------

Protein PEPLIST. Allele HLA-A*02:01. Number of high binders 1. Number of weak binders 0. Number of peptides 2
"""


def test_netmhcpan_parser_reads_ba_and_el_layouts():
    r = epitope.parse_netmhcpan(NETMHCPAN)
    assert [x["peptide"] for x in r] == ["LLWNAYTTL", "DLWNAYTTL"] and r[0]["allele"] == "HLA-A*02:01"
    assert r[0]["affinity_nm"] == 12.5 and r[0]["rank"] == 0.031 and r[0]["rank_type"] == "BA" and r[1]["affinity_nm"] == 21500.2
    el_only = NETMHCPAN.replace("Score_BA %Rank_BA  Aff(nM)   BindLevel", "BindLevel")
    el_only = "\n".join(l if "PEPLIST" not in l else " ".join(l.split()[:13]) + (" <= SB" if "SB" in l else "") for l in el_only.splitlines())
    r = epitope.parse_netmhcpan(el_only)
    assert r and r[0]["affinity_nm"] is None and r[0]["rank"] == 0.0215 and r[0]["rank_type"] == "EL"
    assert epitope.parse_netmhcpan("nothing here\n") == []


def test_netmhcpan_runner_uses_the_users_binary_and_reports_failure(tmp_path):
    calls = []

    def fake(cmd, **k):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, NETMHCPAN, "")
    pr = epitope.NetMHCpanPredictor("/opt/netMHCpan-4.1/netMHCpan", runner=fake, workdir=tmp_path)
    out = pr.predict(["LLWNAYTTL", "DLWNAYTTL"], ["HLA-A*02:01"])
    assert calls[0][0] == "/opt/netMHCpan-4.1/netMHCpan" and "-BA" in calls[0] and calls[0][calls[0].index("-a") + 1] == "HLA-A02:01"
    assert out[("LLWNAYTTL", "HLA-A*02:01")] == {"affinity_nm": 12.5, "rank": 0.031}
    bad = epitope.NetMHCpanPredictor("x", runner=lambda c, **k: subprocess.CompletedProcess(c, 1, "", "license expired"), workdir=tmp_path)
    with pytest.raises(RuntimeError, match="license expired"):
        bad.predict(["LLWNAYTTL"], ["HLA-A*02:01"])
    with pytest.raises(RuntimeError, match="path"):
        epitope.NetMHCpanPredictor("")


def test_auto_backend_error_is_a_reason_and_names_the_options(monkeypatch):
    monkeypatch.setattr(epitope, "MhcflurryPredictor", lambda: (_ for _ in ()).throw(RuntimeError("mhcflurry is not installed")))
    with pytest.raises(RuntimeError, match="no epitope predictor available.*NetMHCpan"):
        epitope.get_predictor("auto")
    assert isinstance(epitope.get_predictor("auto", netmhcpan="/x/netMHCpan"), epitope.NetMHCpanPredictor)


# ---------------------------------------------------------------- glycosylation
NETNGLYC = """Name         Pos  Sequon  Potential   Jury agreement   N-Glyc result
---------------------------------------------------------------------
lost1         79  NYTK    0.7412      (9/9)            +++
lost1        167  NGTV    0.5120      (6/9)            +
gain1        300  NATA    0.6120      (7/9)            ++
# comment line that is not a result
"""


def test_netnglyc_parser():
    r = epitope.parse_netnglyc(NETNGLYC)
    assert r[("lost1", 79)] == {"potential": 0.7412, "jury": "9/9", "result": "+++"} and r[("gain1", 300)]["result"] == "++" and len(r) == 3


def test_glyco_scan_retained_lost_uncertain_gained():
    p79 = sub(REF, 80, "D") if REF[79] != "D" else sub(REF, 80, "E")                 # N79-X-S/T: breaking X (pos 80) with D keeps the sequon unless P
    assert REF[78] == "N"
    lost = sub(REF, 81, "A")                                              # S/T at 81 -> A: sequon at 79 lost
    unk = sub(REF, 81, "X")                                               # unknown third residue: uncertain, never lost
    q = next(i for i in range(250, 330) if REF[i - 1] != "N" and REF[i] not in "P" and REF[i + 1] not in "ST")
    gained = REF[:q - 1] + "N" + REF[q:q + 1] + "T" + REF[q + 2:]
    rows = epitope.glyco_scan(REF, {"lost": lost, "unk": unk, "gain": gained, "same": REF}, epitope.parse_netnglyc(NETNGLYC))
    st = {(r["sample"], r["ref_pos"]): r for r in rows}
    assert st[("same", 79)]["state"] == "retained" and st[("lost", 79)]["state"] == "lost" and f"{REF[80]}81A" in st[("lost", 79)]["cause"]
    assert st[("unk", 79)]["state"] == "uncertain"
    g = [r for r in rows if r["sample"] == "gain" and r["state"] == "gained"]
    assert g and g[0]["ref_pos"] == q and g[0]["sample_sequon"].startswith("N") and g[0]["sample_sequon"].endswith("T")
    assert not [r for r in rows if r["sample"] == "same" and r["state"] != "retained"]


def test_glyco_scan_deleted_sequon_is_lost():
    dele = REF[:77] + REF[82:]                                            # delete 78-82, which holds the sequon at 79
    rows = epitope.glyco_scan(REF, {"d": dele})
    assert {r["ref_pos"]: r["state"] for r in rows}[79] == "lost"


# ---------------------------------------------------------------- command line
def test_cli_epitope_and_glyco_with_a_fake_binary_and_skip(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(epitope, "MhcflurryPredictor", lambda: (_ for _ in ()).throw(RuntimeError("mhcflurry is not installed")))
    p = next(i for i in range(120, 300) if REF[i - 1] in "LIVM")
    write_fasta({"s1": sub(REF, p, "D"), "s2": REF}, tmp_path / "gpc_proteins.faa")
    out = tmp_path / "o"
    assert main(["epitope-predict", "--proteins", str(tmp_path / "gpc_proteins.faa"), "--skip-if-unavailable", "--outdir", str(out)]) == 0
    assert (out / "epitope_status.txt").read_text().startswith("skipped:") and (out / "epitope_caveats.txt").exists()
    assert not (out / "epitope_predictions.tsv").exists()
    with pytest.raises(SystemExit):
        main(["epitope-predict", "--proteins", str(tmp_path / "gpc_proteins.faa"), "--outdir", str(out)])
    monkeypatch.setattr(epitope, "get_predictor", lambda *a, **k: FakePredictor())
    assert main(["epitope-predict", "--proteins", str(tmp_path / "gpc_proteins.faa"), "--alleles", "HLA-A*02:01", "--lengths", "9", "--outdir", str(out)]) == 0
    rows = epitope.read_tsv(out / "epitope_predictions.tsv")
    assert rows and {r["sample"] for r in rows} == {"s1"} and "binder_loss" in {r["change"] for r in rows}
    assert (out / "epitope_summary.tsv").exists() and (out / "epitope_variants.tsv").exists() and "ok: backend fake" in (out / "epitope_status.txt").read_text()
    assert main(["epitope-summary", str(out / "epitope_predictions.tsv"), "--outdir", str(tmp_path / "s")]) == 0
    assert main(["glyco-scan", "--proteins", str(tmp_path / "gpc_proteins.faa"), "--outdir", str(tmp_path / "g")]) == 0
    assert {r["state"] for r in epitope.read_tsv(tmp_path / "g" / "glyco_scan.tsv")} == {"retained"}


# ---------------------------------------------------------------- the real predictor, where installed
HAVE_FLURRY = importlib.util.find_spec("mhcflurry") is not None


def _flurry_ready():
    try:
        epitope.MhcflurryPredictor()
        return True
    except Exception:
        return False


@pytest.mark.skipif(not HAVE_FLURRY or not _flurry_ready(), reason="needs mhcflurry and its downloaded models (genosuv-epitope environment)")
def test_real_mhcflurry_separates_a_known_binder_from_a_known_nonbinder():
    pr = epitope.MhcflurryPredictor()
    out = pr.predict(["SLLMWITQC", "GGGGGGGGG"], ["HLA-A*02:01"])           # NY-ESO-1 157-165: a classic HLA-A*02:01 binder; poly-G is not
    good, bad = out[("SLLMWITQC", "HLA-A*02:01")], out[("GGGGGGGGG", "HLA-A*02:01")]
    assert good["affinity_nm"] < 500 < bad["affinity_nm"]
    assert good["rank"] is not None and good["rank"] < 2 < bad["rank"]
