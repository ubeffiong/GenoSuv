"""TEST FIXTURE for the coverage pack: the rich synthetic results folder of tests/dashrun.py plus what the user would supply (insert table, antibody contact table,
HLA frequencies) and CANNED epitope-step outputs in the exact file formats genosuv/epitope.py writes. The inserts and contact residues are made up from the
simulated reference protein: nothing here is a real vaccine, antibody or epitope."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import dashrun                                                                     # noqa: E402
from genosuv.seqio import read_fasta                                               # noqa: E402

ALLELES = ["HLA-A*02:01", "HLA-B*07:02", "HLA-B*58:01"]


def make(tmp: Path, with_user_tables: bool = True, with_epitope_step: bool = True, k: int = 5) -> dict:
    fx = dashrun.make_results(tmp, k=k)
    res, run, sim = fx["results"], fx["run"], fx["sim"]
    ref = "".join(l.strip() for l in (sim / "ref_gpc.faa").read_text().splitlines() if not l.startswith(">"))
    prm = json.loads((run / "params_used.json").read_text())
    users = run / "user_tables"
    users.mkdir(exist_ok=True)
    if with_user_tables:
        alt = list(ref)
        for p in range(10, 450, 29):                      # insert B differs from the reference at 16 positions
            alt[p] = "A" if alt[p] != "A" else "G"
        (users / "inserts.tsv").write_text("name\tprotein_sequence\tsource\tlineage\nINSERT_A\t%s\tmade-up fixture A\tII\nINSERT_B\t%s\tmade-up fixture B\t\n" % (ref, "".join(alt)))
        pos = [120, 121, 200, 201, 300]
        (users / "contacts.tsv").write_text("antibody\tposition\twildtype\tnote\tsource\tclass\n" + "".join(
            f"{ab}\t{p}\t{ref[p - 1]}\t\tmade-up fixture\t{cl}\n" for ab, cl, ps in (("AB1", "class one", pos[:3]), ("AB2", "class two", pos[3:])) for p in ps))
        (users / "hla.tsv").write_text("allele\tfrequency\nHLA-A*02:01\t0.20\nHLA-B*07:02\t0.10\n")
        prm.update(vaccine_immunogens=str(users / "inserts.tsv"), mab_contacts=str(users / "contacts.tsv"), hla_frequencies=str(users / "hla.tsv"))
    if with_epitope_step:
        d = res / "26_epitopes"
        d.mkdir(exist_ok=True)
        samples = sorted(read_fasta(str(res / "10_gpc" / "gpc_proteins.faa")))
        T = chr(9)
        cols = ["sample", "ref_start", "length", "ref_peptide", "var_peptide", "variants", "allele", "ref_affinity_nm", "var_affinity_nm", "ref_rank", "var_rank", "ref_binder", "var_binder", "change", "backend"]
        lines = [T.join(cols)]
        for i, s in enumerate(samples):
            for a in ALLELES:
                ch = "binder_loss" if (i + len(a)) % 3 == 0 else "binder_gain" if (i + len(a)) % 7 == 0 else "no_change"
                lines.append(T.join([s, "100", "9", "AAAAAAAAA", "AAAAGAAAA", "A104G", a, "100", "900", "0.5", "4", "yes", "no", ch, "fixture"]))
        (d / "epitope_predictions.tsv").write_text(chr(10).join(lines) + chr(10))
        (d / "epitope_variants.tsv").write_text(T.join(["variant", "n_samples", "loss_calls", "gain_calls"]) + chr(10) + T.join(["A104G", "30", "9", "3"]) + chr(10) + T.join(["T51S", "2", "1", "0"]) + chr(10))
        gl = [T.join(["sample", "ref_pos", "sample_pos", "ref_sequon", "sample_sequon", "state", "cause", "netnglyc_potential", "netnglyc_jury", "netnglyc_result"])]
        for i, s in enumerate(samples):
            if i % 4 == 0:
                gl.append(T.join([s, "119", "119", "NAS", "NAA", "lost", "S121A", "", "", ""]))
            if i % 9 == 0:
                gl.append(T.join([s, "250", "250", "NGT", "NGT", "retained", "", "", "", ""]))
        (d / "glyco_scan.tsv").write_text(chr(10).join(gl) + chr(10))
        (d / "epitope_status.txt").write_text("ran with the fixture predictor" + chr(10))
        (d / "epitope_caveats.txt").write_text("Predicted binding is not immunogenicity or escape. (fixture text)" + chr(10))
    (run / "params_used.json").write_text(json.dumps(prm))
    fx["users"] = users
    return fx
