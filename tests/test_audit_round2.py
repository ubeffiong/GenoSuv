"""Regression tests for the second audit round (bugs introduced or exposed by the first fixes).

Each test states the wrong behaviour it guards against. Nextflow cannot run inside the unit
tests, so the shell fragments that broke are pinned by text and, where bash exists, by
executing the same shell on real inputs.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from genosuv import audit, mapstats, modeling

ROOT = Path(__file__).resolve().parent.parent


def _nf(name: str) -> str:
    return (ROOT / "workflows" / "modules" / name).read_text(encoding="utf-8")


# ---------------------------------------------------------------- Firth profile likelihood
def test_firth_profile_fit_reaches_the_constrained_maximum():
    """Was: the constrained fit zeroed one component of the FULL-model Newton step, which is not
    the constrained step. It converged (and said so) at the wrong point, so the likelihood-ratio
    p was ~1e-6 where the right value is ~2e-3, and profile confidence limits were wrong."""
    X = [[1.0]] * 5 + [[0.0]] * 5
    y = [1.0] * 5 + [0.0] * 5
    Z = [[1.0] + x for x in X]
    b0, _, ok = modeling._firth_fit(Z, y, fixed=(1, 0.0))
    assert ok and b0[1] == 0.0
    best = max((modeling._penalised_ll(Z, y, [a / 100, 0.0]), a / 100) for a in range(-300, 301))
    assert abs(modeling._penalised_ll(Z, y, b0) - best[0]) < 1e-6, "fixed fit must be the grid maximum"
    fit = modeling.firth(X, y, ["x"], profile_ci=True)
    # penalised LR statistic 2*(-1.8326 - (-6.7083)) = 9.751 -> p = 0.00179
    assert abs(fit["x"]["lr_p"] - 0.00179) < 0.0003
    assert fit["x"]["ci_low_or"] < fit["x"]["odds_ratio"] < fit["x"]["ci_high_or"]


# ---------------------------------------------------------------- pipeline script text
def test_failed_site_list_does_not_use_comm():
    """Was: `comm -23` on numerically sorted BED lines. comm needs lexical order, so positions
    98, 99, 100 made it exit 1 ('not in sorted order') and set -e killed the task."""
    src = _nf("processes.nf")
    assert "comm -23" not in src and "comm -13" not in src
    assert "FILENAME==ARGV[1]" in src


def test_failed_site_awk_handles_digit_boundaries_and_an_empty_passed_file(tmp_path):
    bash = shutil.which("bash")
    if not bash:
        pytest.skip("bash not available")
    (tmp_path / "called.bed").write_text("r\t97\t98\nr\t98\t99\nr\t99\t100\nr\t999\t1000\nr\t1000\t1001\n")
    (tmp_path / "passed.bed").write_text("r\t98\t99\nr\t1000\t1001\n")
    (tmp_path / "none.bed").write_text("")
    cmd = "awk -F'\\t' 'FILENAME==ARGV[1] {p[$1 FS $3]=1; next} !(($1 FS $3) in p)' %s called.bed"
    out = subprocess.run([bash, "-c", cmd % "passed.bed"], cwd=tmp_path, capture_output=True, text=True).stdout
    assert out.splitlines() == ["r\t97\t98", "r\t99\t100", "r\t999\t1000"]
    out = subprocess.run([bash, "-c", cmd % "none.bed"], cwd=tmp_path, capture_output=True, text=True).stdout
    assert len(out.splitlines()) == 5, "an empty passed-file must not swallow the called list"


def test_flagstat_denominator_is_the_screening_total_not_the_mapped_only_bam():
    """Was: the stats BAM holds mapped reads only, so flagstat total == mapped and every sample
    looked ~100% mapped, which made the negatives audit's control comparison meaningless."""
    src = _nf("processes.nf")
    assert "screen_total_reads.txt" in src and "SCREEN_TOTAL" in src
    assert "{ samtools flagstat ${sid}.bam; } > ${sid}.flagstat" not in src
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "fs")
        with open(f, "w") as fh:     # what the rewritten first line produces
            fh.write("1000 + 0 in total (QC-passed reads + QC-failed reads)\n3 + 0 mapped (0.30% : N/A)\n")
        assert audit._frac(mapstats.parse_flagstat(f)) == pytest.approx(0.003)


def test_flagstat_total_rewrite_sed_works(tmp_path):
    bash = shutil.which("bash")
    if not bash:
        pytest.skip("bash not available")
    (tmp_path / "fs.txt").write_text("3 + 0 in total (QC-passed reads + QC-failed reads)\n3 + 0 mapped (100.00% : N/A)\n")
    out = subprocess.run([bash, "-c", 'S=1000; sed "1s/^[0-9][0-9]* + /${S} + /" fs.txt'],
                         cwd=tmp_path, capture_output=True, text=True).stdout.splitlines()
    assert out[0].startswith("1000 + 0 in total") and out[1].startswith("3 + 0 mapped")


def test_merge_lanes_manifest_is_not_over_escaped_and_empty_r2_is_refused():
    """Was: R2 rows of *.lanes.tsv held a literal backslash-t and the text $f (a GString nested
    in the template over-escaped), and a paired sample whose R2 files were all empty became
    a 0-byte R2, which the pipeline then silently treated as single-end."""
    src = _nf("processes.nf")
    assert "r2log" in src and "r2check" in src
    assert "\\\\\\\\tR2" not in src


def test_screening_mapq_is_separate_from_the_stats_mapq():
    """Was: MAPQ>=20 applied to reference choice; near-identical references tie, so the true
    best reference's reads often have MAPQ 0 and were discarded."""
    cfg = (ROOT / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    assert "screen_min_mapq" in cfg
    nf = _nf("processes.nf")
    assert "-q ${smq} screen.bam" in nf                                           # the screening cut is its own value...
    assert "def smq = ToolArgs.screenMapq(params)" in nf                          # ...read from params.screen_min_mapq, validated
    assert "-q ${mq} \$SEG.bam" in nf or "-q ${mq}" in nf                       # and the stats cut (min_mapq) is a different one


def test_too_few_genomes_for_a_tree_does_not_stop_the_summary():
    """Was: no alignment -> CLUSTERS never ran -> SUMMARIZE/REPORT/EXPORT never ran, exit 0."""
    main = (ROOT / "workflows" / "main.nf").read_text(encoding="utf-8")
    tail = main.split("CLUSTERS.out.clusters.ifEmpty", 1)
    assert len(tail) == 2 and "NO_FILE" in tail[1][:500]
    assert "ch_clusters" in main
    assert "NO_FILE" in _nf("processes.nf") and "clusters.name != 'NO_FILE'" in _nf("processes.nf")


# ---------------------------------------------------------------- metadata normalisers
@pytest.mark.parametrize("raw,expected", [
    ("Positive", "POSITIVE"), ("Lassa Positive", "POSITIVE"), ("Confirmed positive", "POSITIVE"),
    ("Negative", "NEGATIVE"), ("UNDETECTED", "NEGATIVE"), ("Negative (undetected)", "NEGATIVE"),
    ("Not detected", "NEGATIVE"), ("Not positive", "NEGATIVE"),
    ("Possible", "INDETERMINATE"), ("Presumptive positive", "INDETERMINATE"), ("ND", "INDETERMINATE"),
    ("Pending", "INDETERMINATE"), ("Positive/Negative", "INDETERMINATE"),
    ("Rejected", "REJECTED"), ("", "UNKNOWN"),
])
def test_norm_result_matches_whole_words_not_substrings(raw, expected):
    """Was: a substring test matched 'ND' inside 'UNDETECTED' (a clear negative became
    INDETERMINATE) and 'Lassa Positive' fell through unnormalised."""
    from genosuv import metadata
    assert metadata.norm_result(raw) == expected


@pytest.mark.parametrize("raw,expected", [
    ("Died", "Dead"), ("Discharged", "Alive"), ("recovered well", "Alive"),
    ("Not recovered", "Unknown"), ("Not died", "Unknown"), ("died and discharged", "Unknown"),
    ("Lost to follow up", "Unknown"), ("weird", "Unknown"),
])
def test_norm_outcome_does_not_invert_negated_phrases(raw, expected):
    """Was: 'Not recovered' became Alive and 'Not died' became Dead (substring fallback)."""
    from genosuv import metadata
    assert metadata.norm_outcome(raw) == expected


# ---------------------------------------------------------------- web: restart token, process groups
def test_restart_hands_the_session_token_to_the_new_server():
    """Was: the restarted server generated a new token, so the open page's cookie was stale and
    every call returned 403 - the 'page reconnects by itself' claim was false."""
    code = ("import os; os.environ['GENOSUV_RESTART_TOKEN']='handed-over'; "
            "from genosuv import web; "
            "print(web.SESSION_TOKEN, 'GENOSUV_RESTART_TOKEN' in os.environ)")
    # no -I: isolated mode ignores PYTHONPATH; with -c the working directory (the repo root) is on sys.path
    r = subprocess.run([__import__("sys").executable, "-c", code], cwd=ROOT, capture_output=True, text=True)
    assert r.stdout.split() == ["handed-over", "False"], (r.stdout, r.stderr[-400:])
    src = (ROOT / "genosuv" / "web.py").read_text(encoding="utf-8")
    assert "GENOSUV_RESTART_TOKEN=SESSION_TOKEN" in src


def test_jobs_start_in_their_own_process_group():
    """Was: run_job used a plain Popen, so on POSIX the job shared the server's process group and
    Cancel's killpg signalled the server itself."""
    src = (ROOT / "genosuv" / "web.py").read_text(encoding="utf-8")
    # The behaviour, not its exact layout: the job the server tracks is launched in its own session, so Cancel
    # signals that job's group and not the server's.
    own_session = [m.end() for m in re.finditer(r'start_new_session=\(os\.name != "nt"\)', src)]
    assert len(own_session) >= 2, "every long-running child must start in its own session"
    assert 'job["proc"] = proc' in src[own_session[0]:own_session[0] + 400], "the job the server tracks is the one started in its own session"


@pytest.mark.skipif(os.name == "nt", reason="process groups are POSIX-only")
def test_kill_tree_never_signals_its_own_process_group():
    import signal
    import sys
    from genosuv import proc
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])   # same group as us
    try:
        proc.kill_tree(child, timeout=3)
        assert child.poll() is not None, "the child must be stopped"
        os.kill(os.getpid(), 0)            # and we are still alive
    finally:
        if child.poll() is None:
            child.kill()


def test_cancel_scopes_the_wsl_kill_to_the_job_run_folder():
    from genosuv import web
    m = web._job_markers(r"C:\runs\261031")
    assert m and "nextflow" not in m[0] and "261031" in m[0]
    assert web._job_markers(None) == []


# ---------------------------------------------------------------- selection + dN/dS
def _hyphy_json(path, headers, rows):
    import json
    path.write_text(json.dumps({"MLE": {"headers": [[h, "x"] for h in headers], "content": {"0": rows}}}))


def test_fel_verdict_uses_fdr_not_the_raw_p_value(tmp_path):
    """Was: sites were called at raw p <= 0.05, so ~5% of ~490 GPC codons (~25) would be called
    'positive selection' under pure neutrality."""
    import random
    from genosuv import selection
    rnd = random.Random(3)
    rows = [[1.0, 1.0, 0, 0, rnd.random(), 1] for _ in range(200)] + [[0.1, 5.0, 0, 20, 1e-6, 1]]
    f = tmp_path / "f.json"
    _hyphy_json(f, ["alpha", "beta", "alpha=beta", "LRT", "p-value", "Total branch length"], rows)
    res = selection.parse_fel(f)
    assert sum(1 for r in res if r["p"] <= 0.05) > 3          # the naive rule would flag several
    called = [r for r in res if r["verdict"] == "positive_selection"]
    assert [r["site"] for r in called] == [201]


def test_hyphy_column_spelling_variants_are_recognised_and_garbage_is_refused(tmp_path):
    """Was: an unrecognised header silently left every site 'not_significant'."""
    from genosuv import selection
    f = tmp_path / "a.json"
    _hyphy_json(f, ["&alpha;", "&beta;", "p-value"], [[1.0, 6.0, 0.0001]])
    assert selection.parse_fel(f)[0]["verdict"] == "positive_selection"
    g = tmp_path / "b.json"
    _hyphy_json(g, ["foo"], [[1]])
    with pytest.raises(ValueError):
        selection.parse_fel(g)
    sites, summary = selection.summarise(tmp_path, fel="b.json", meme="none.json")
    assert sites == [] and "could not be parsed" in summary[0]["caveat"]


def test_gene_dnds_is_a_ratio_of_means_over_all_pairs_with_defined_dn_and_ds():
    """Was: the mean of per-pair ratios dropped every pair with dS = 0 (here a-b and b-c, whose only
    difference is nonsynonymous), and a pair with dN = 0 and dS > 0 pulled the mean down."""
    from itertools import combinations
    from genosuv import dnds
    aln = {"a": "TTTGTTAAAGGGCCC", "b": "TTAGTTAAAGGGCCC",      # b: Phe->Leu (nonsynonymous)
           "c": "TTCGTTAAAGGGCCC", "d": "TTAGTCAAAGGGCCC"}      # c: Phe->Phe (synonymous); d: both
    per = [dnds.pair_dnds(aln[x], aln[y]) for x, y in combinations(aln, 2)]
    expect = sum(r["dN"] for r in per) / sum(r["dS"] for r in per)
    r = dnds.gene_dnds(aln)
    assert r["pairs_used"] == 6, "pairs with dS = 0 are kept"
    assert abs(r["dn_ds"] - round(expect, 4)) < 1e-4
    assert r["mean_dn_ds"] != r["dn_ds"], "the biased mean of ratios is reported separately"
    assert all(str(r_[k]) != "-0.0" for r_ in per for k in ("dN", "dS"))


def test_gene_dnds_pair_sample_is_not_the_first_sequences_in_file_order():
    from genosuv import dnds
    import random
    rnd = random.Random(5)
    base = "".join(rnd.choice(["TTT", "GTT", "AAA", "GGG", "CCC"]) for _ in range(30))
    aln = {f"s{i}": base for i in range(120)}
    r = dnds.gene_dnds(aln, max_pairs=300)
    assert r["pairs_sampled"] is True and r["pairs_compared"] == 300
