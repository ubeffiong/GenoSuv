"""TEST FIXTURE (synthetic, not real data): genomes and tables for the antiviral drug-target screen.

Everything here is invented. The protein is a random sequence named SYN, the markers are SYN-1..SYN-4 and the
"drug" is a placeholder. Nothing in this file may be read as a resistance catalogue; the real tables are
supplied by the user with a source per row.

Planted truth over N_SAMPLES samples of one segment:
    N_CARRIERS        carry the marker substitution at MARKER_POS (wildtype -> ALT_AA)
    N_MASKED          have N bases over the marker codon            -> must be uncallable, never 'reference'
    N_TRUNCATED       have the gene cut before the marker           -> uncallable
    N_REVERSE         carry the gene on the complementary strand    -> identical calls to the forward samples
    N_STOP            have an internal stop codon                   -> gene state 'frameshift', so uncallable
    N_AMBIG_SAME      have an ambiguous codon that still encodes the reference residue -> reference, ambiguity_resolved
    N_AMBIG_DIFF      have an ambiguous codon that could encode two residues           -> uncallable
    N_DELETION        have the marker codon deleted                 -> 'deletion' (a called state)
    N_DECOY           carry an unrelated ORF only                   -> gene not found
the rest are reference at the marker.
"""
import random

from genosuv.seqio import CODON, revcomp

SEGMENT = "S"
TARGET_ID = "SYN-TARGET"
MARKER_ID = "SYN-1"
MARKER_POS = 120            # residue number in the reference protein
WILDTYPE = "A"
ALT_AA = "T"
PROTEIN_LEN = 300
N_SAMPLES = 60
N_CARRIERS = 12
N_MASKED = 6
N_TRUNCATED = 4
N_REVERSE = 3
N_STOP = 2
N_AMBIG_SAME = 2
N_AMBIG_DIFF = 2
N_DELETION = 2
N_DECOY = 3
NOVEL_POS = 140            # a substitution planted away from any marker: the novel-variation ranking must find it
NOVEL_AA = "W"
N_NOVEL = 9                # carried by this many samples, so it clears a small-cell limit of 5
MINOR_AF = 0.08            # planted minority allele fraction, above the 3% gate
N_MINOR = 8                # samples with a minority allele deep enough to assess
N_MINOR_SHALLOW = 6        # samples whose depth is below the gate: not assessable, which is not "nothing there"
N_MINOR_STRAND = 5         # samples whose minority allele the strand gate excluded

AA2CODON = {}
for _c, _aa in CODON.items():
    AA2CODON.setdefault(_aa, _c)


def _protein(seed=11):
    rng = random.Random(seed)
    letters = [a for a in "ACDEFGHIKLMNPQRSTVWY"]
    prot = [rng.choice(letters) for _ in range(PROTEIN_LEN)]
    prot[MARKER_POS - 1] = WILDTYPE
    return "".join(prot)


def _cds(protein):
    return "".join(AA2CODON[a] for a in protein)


def make_amr_inputs(tmp, with_markers=True, with_source=True, with_regions=True):
    """Write the user-supplied tables and the reference protein FASTA. Returns the paths and the planted truth."""
    from pathlib import Path
    tmp = Path(tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    protein = _protein()
    (tmp / "ref_target.faa").write_text(f">{TARGET_ID} synthetic test protein\n{protein}\n", encoding="utf-8")
    (tmp / "resistance_targets.tsv").write_text(
        "target_id\tgene\tsegment\tdrug_class\tref_accession\tref_protein_file\tnumbering\tsource\n"
        f"{TARGET_ID}\tsynthetic polymerase\t{SEGMENT}\tplaceholder class\t\t{tmp / 'ref_target.faa'}\treference\tsynthetic fixture, not a real target\n",
        encoding="utf-8")
    if with_markers:
        src = "synthetic fixture, not a real marker" if with_source else ""
        rows = [f"{MARKER_ID}\t{TARGET_ID}\t{MARKER_POS}\t{WILDTYPE}\t{ALT_AA}\tplaceholder drug\treduced_susceptibility\tin_vitro_phenotype\t{src}",
                f"SYN-2\t{TARGET_ID}\t{MARKER_POS + 40}\t{protein[MARKER_POS + 39]}\t\tplaceholder drug\tunknown\tpredicted\t{src}"]
        (tmp / "resistance_markers.tsv").write_text(
            "# synthetic fixture\nmarker_id\ttarget_id\tposition\twildtype\talt\tdrug\teffect\tevidence\tsource\n" + "\n".join(rows) + "\n", encoding="utf-8")
    if with_regions:
        (tmp / "resistance_regions.tsv").write_text(
            "target_id\tregion_name\tstart\tend\tkind\tsource\n"
            f"{TARGET_ID}\tsynthetic core\t{MARKER_POS - 20}\t{MARKER_POS + 60}\tdomain\tsynthetic fixture\n", encoding="utf-8")
    return {"dir": tmp, "protein": protein, "targets": tmp / "resistance_targets.tsv",
            "markers": tmp / "resistance_markers.tsv" if with_markers else tmp / "missing.tsv",
            "regions": tmp / "resistance_regions.tsv" if with_regions else tmp / "missing.tsv",
            "ref_protein": tmp / "ref_target.faa"}


def make_amr_run(tmp, with_markers=True, with_screen=True, k=5, seed=3, with_isnv=False, with_tree=False):
    """A results folder with genomes, a sample table and (optionally) the 30_amr outputs the dashboard pack reads.

    `with_isnv` also plants a within-host variant table at the marker codon: N_MINOR samples carry a minority
    allele deep enough to assess, N_MINOR_SHALLOW carry one below the depth gate (not assessable, which is not
    the same as nothing there), and N_MINOR_STRAND carry one the strand gate excluded.
    """
    import json
    from pathlib import Path

    from genosuv import metadata
    from genosuv.cli import main

    tmp = Path(tmp)
    run = tmp / "run"
    res = run / "results"
    (res / "11_summary").mkdir(parents=True, exist_ok=True)
    fx = make_amr_inputs(tmp / "inputs", with_markers=with_markers)
    samples, truth = make_samples(fx["protein"], seed=seed)
    lines = []
    rows = []
    states = ["Bauchi"] * 30 + ["Taraba"] * 16 + ["Gombe"] * 14
    for i, (sid, segs) in enumerate(sorted(samples.items())):
        lines.append(f">{sid}|{SEGMENT}\n{segs[SEGMENT]}\n")
        rows.append({"sample_id": sid, "lab_id": f"LAB/SECRET/{i}", "is_primary_library": "1", "result": "POSITIVE",
                     "state": states[i % len(states)], "collection_date": f"2023-{1 + i % 12:02d}-15", "lineage": "II" if i % 3 else "III",
                     "completeness_S": "0.96", "mean_depth_S": "40", "genome_status": "PASS"})
    consensus = res / "05_genome_qc" / "all_consensus.fasta"
    consensus.parent.mkdir(parents=True, exist_ok=True)
    consensus.write_text("".join(lines), encoding="utf-8")
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    (run / "params_used.json").write_text(json.dumps({"k_anonymity": k, "pathogen": "lassa", "geo_level": "state", "min_depth": 10}))
    if with_screen and with_markers:
        isnv_path = None
        if with_isnv:
            from genosuv import amr as _amr
            isnv_rows = []
            readable = [sid for sid in sorted(samples) if truth[sid] in ("reference", "carrier")]
            for n, sid in enumerate(readable[:N_MINOR + N_MINOR_SHALLOW + N_MINOR_STRAND]):
                orf = _amr.extract_orf(samples[sid][SEGMENT], fx["protein"])
                if orf.get("state") != "found":
                    continue
                # the marker's own codon in this genome, found through the alignment rather than assumed
                index = _amr._ref_index_map(orf.get("aln_ref", ""), orf.get("aln_query", "")).get(MARKER_POS)
                if index is None:
                    continue
                pos = orf["nt_start"] + index * 3
                if n < N_MINOR:
                    depth, freq, status, reason = 500, round(MINOR_AF + 0.01 * n, 4), "PASS", ""
                elif n < N_MINOR + N_MINOR_SHALLOW:
                    depth, freq, status, reason = 20, 0.12, "PASS", ""          # too shallow to assess
                else:
                    depth, freq, status, reason = 400, 0.2, "FILTERED", "strand_bias"
                isnv_rows.append({"sample": sid, "chrom": SEGMENT, "pos": pos, "ref": "G", "alt": "A",
                                  "depth": depth, "alt_reads": int(depth * freq), "alt_freq": freq,
                                  "status": status, "reason": reason, "caller": "bcftools call -mv -A"})
            isnv_path = res / "16_isnv" / "isnv_calls.tsv"
            isnv_path.parent.mkdir(parents=True, exist_ok=True)
            metadata.write_tsv(isnv_rows, isnv_path)
        tree_path = None
        if with_tree:
            # Carriers of the planted marker sit in one clade and non-carriers in another, so the origin count
            # has a known answer: one origin, not one per carrier.
            carriers = [sid for sid in sorted(samples) if truth[sid] == "carrier"]
            others = [sid for sid in sorted(samples) if truth[sid] in ("reference", "ambig_same")]
            def clade(names):
                return "(" + ",".join(f"{n}|{SEGMENT}:0.01" for n in names) + ")" if len(names) > 1 else f"{names[0]}|{SEGMENT}:0.01"
            tree_path = res / "07_phylo" / f"{SEGMENT}.treefile"
            tree_path.parent.mkdir(parents=True, exist_ok=True)
            tree_path.write_text(f"({clade(carriers)}:0.05,{clade(others)}:0.05);" + chr(10), encoding="utf-8")
        args = ["amr", str(consensus), "--targets", str(fx["targets"]), "--markers", str(fx["markers"]),
                "--regions", str(fx["regions"]), "--outdir", str(res / "30_amr")]
        if tree_path:
            args += ["--tree", str(tree_path)]
        if isnv_path:
            args += ["--isnv", str(isnv_path), "--minor-min-depth", "100", "--minor-min-af", "0.03"]
        code = main(args)
        assert code == 0, f"the amr step failed with exit code {code}"
    return {"run": run, "results": res, "inputs": fx, "samples": samples, "truth": truth, "k": k}


def make_samples(protein, seed=3):
    """{sample_id: {segment: nucleotide sequence}} plus the planted truth per sample."""
    rng = random.Random(seed)
    base_cds = _cds(protein)
    pad_left, pad_right = "".join(rng.choice("ACGT") for _ in range(45)), "".join(rng.choice("ACGT") for _ in range(45))
    samples, truth = {}, {}
    codon_start = (MARKER_POS - 1) * 3
    kinds = (["carrier"] * N_CARRIERS + ["masked"] * N_MASKED + ["truncated"] * N_TRUNCATED + ["reverse"] * N_REVERSE +
             ["stop"] * N_STOP + ["ambig_same"] * N_AMBIG_SAME + ["ambig_diff"] * N_AMBIG_DIFF + ["deletion"] * N_DELETION +
             ["decoy"] * N_DECOY)
    kinds += ["reference"] * (N_SAMPLES - len(kinds))
    for i, kind in enumerate(kinds):
        sid = f"AM{100 + i}"
        cds = base_cds
        if kind == "carrier":
            cds = cds[:codon_start] + AA2CODON[ALT_AA] + cds[codon_start + 3:]
        elif kind == "masked":
            cds = cds[:codon_start] + "NNN" + cds[codon_start + 3:]
        elif kind == "truncated":
            cds = cds[:codon_start - 150]
        elif kind == "stop":
            cds = cds[:codon_start] + "TAA" + cds[codon_start + 3:]
        elif kind == "ambig_same":
            wt = AA2CODON[WILDTYPE]                                  # third base made ambiguous between two codons of the same residue
            cds = cds[:codon_start] + wt[:2] + "Y" + cds[codon_start + 3:]
        elif kind == "ambig_diff":
            cds = cds[:codon_start] + "RCA" + cds[codon_start + 3:]  # R = A or G: ACA (Thr) or GCA (Ala)
        elif kind == "deletion":
            cds = cds[:codon_start] + cds[codon_start + 3:]
        elif kind == "decoy":
            cds = "".join(rng.choice("ACGT") for _ in range(900))
        if kind in ("reference", "carrier") and i % 5 == 0:
            novel_start = (NOVEL_POS - 1) * 3                       # planted in every fifth readable sample
            cds = cds[:novel_start] + AA2CODON[NOVEL_AA] + cds[novel_start + 3:]
        seq = pad_left + cds + pad_right
        if kind == "reverse":
            seq = revcomp(seq)
        samples[sid] = {SEGMENT: seq}
        truth[sid] = kind
    return samples, truth
