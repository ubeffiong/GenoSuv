"""TEST FIXTURE (synthetic, not real data): genomes with planted coverage problems and planted relatedness.

Planted into REF_LEN positions of one reference:
    clean          calls every position, identical to the reference
    two_snp        two called differences from the reference  -> distance 2 to clean
    masked_mid     an N run of MASK_LEN in the middle         -> masked, never counted as agreement
    truncated      stops after TRUNC positions                -> absent beyond that, not a deletion
    deleted        a called deletion of DEL_LEN               -> gap_deletion
    ambiguous      IUPAC codes at AMBIG_N positions           -> ambiguous, not called
    half_masked    half the genome masked, two SNPs in the rest -> too little overlap to compare
    identical_pair two samples identical to each other        -> distance 0
Ct values are planted so that recovery falls as Ct rises.
"""
import random

REF_LEN = 4000
MASK_START, MASK_LEN = 1500, 600
TRUNC = 2500
DEL_START, DEL_LEN = 900, 30
AMBIG_N = 12
SNP_POS = (120, 3400)
CT_BANDS = ((22.0, 0.98), (27.0, 0.9), (32.0, 0.5), (36.0, 0.1))     # (Ct, share of positions called)


def reference(seed=17):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(REF_LEN))


def _swap(base):
    return {"A": "G", "G": "A", "C": "T", "T": "C"}[base]


def make_sequences(ref=None, seed=4):
    """{sample: sequence on the reference's coordinates} plus the planted kind of each sample."""
    ref = ref or reference()
    rng = random.Random(seed)
    seqs, kind = {}, {}

    def add(name, seq, what):
        seqs[name] = seq
        kind[name] = what

    add("clean", ref, "clean")
    two = list(ref)
    for p in SNP_POS:
        two[p] = _swap(ref[p])
    add("two_snp", "".join(two), "two_snp")
    masked = list(ref)
    masked[MASK_START:MASK_START + MASK_LEN] = ["N"] * MASK_LEN
    add("masked_mid", "".join(masked), "masked_mid")
    add("truncated", ref[:TRUNC] + "" .ljust(REF_LEN - TRUNC, "."), "truncated")
    deleted = list(ref)
    deleted[DEL_START:DEL_START + DEL_LEN] = ["-"] * DEL_LEN
    add("deleted", "".join(deleted), "deleted")
    amb = list(ref)
    for i in range(AMBIG_N):
        amb[200 + i * 7] = "R"
    add("iupac", "".join(amb), "ambiguous")
    half = list(ref)                                             # the FRONT half is masked, so it barely overlaps 'truncated'
    half[:REF_LEN // 2] = ["N"] * (REF_LEN // 2)
    for p in (REF_LEN - 50, REF_LEN - 80):
        half[p] = _swap(ref[p])
    add("half_masked", "".join(half), "half_masked")
    add("twin_a", ref, "identical_pair")
    add("twin_b", ref, "identical_pair")
    for i, (ct, share) in enumerate(CT_BANDS):
        for j in range(6):                                       # six samples per Ct band, recovery set by the band
            s = list(ref)
            keep = int(REF_LEN * share)
            s[keep:] = ["N"] * (REF_LEN - keep)
            name = f"ct{i}_{j}"
            add(name, "".join(s), f"ct_band_{i}")
    del rng
    return seqs, kind


def ct_of(sample):
    """The planted Ct for a sample from a Ct band, or None."""
    if not sample.startswith("ct"):
        return None
    return CT_BANDS[int(sample[2])][0]
