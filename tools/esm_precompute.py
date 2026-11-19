"""Score every substitution in a protein with a protein language model, once, offline.

    python tools/esm_precompute.py --pathogen lassa --target GPC --fasta GPC.faa \\
        --dest genosuv/data/amr/lassa --model esm2_t33_650M_UR50D

This is NOT part of the pipeline and nothing in `genosuv/` imports it. It needs PyTorch and the `fair-esm`
package, which the project deliberately does not depend on: a run must stay analysable with `numpy` alone,
on a laptop, with no GPU. So the model is run here by a maintainer, and what ships is the table it wrote.

What it writes is `variant_scores.tsv` under `--dest`, one row per substitution:

    target_id  position  wildtype  alt  score  model  model_version  computed  licence

`score` is the masked-marginal log-likelihood ratio, negated so that larger means more unusual:

    score = log P(wildtype | context) - log P(alt | context)

which is the standard zero-shot variant-effect score (Meier et al. 2021), with the scored position masked
so the model cannot read the answer off the input. A large score means the substitution is unlike what the
model expects for this protein family. It does not mean resistance, it does not mean harm, and the model
has no notion of any drug.

It also writes `SCORES.md`, the provenance note: which model, which checkpoint, when, under what licence,
and the sentence saying what the numbers are not. `genosuv/variantscore.py` refuses every row of a table
whose provenance is incomplete, so writing that file is not optional.

Before the scores are shown anywhere, `variantscore.separation` asks whether the positions the catalogue
already calls drug-associated score above the rest of this protein. A model that cannot do that on a protein
is not informative about that protein, and the dashboard withholds the ranking rather than printing it.

ESM-2 is released by Meta under the MIT licence; record the checkpoint you actually used.
"""
import argparse
import sys
from datetime import date
from pathlib import Path

AMINO = "ACDEFGHIKLMNPQRSTVWY"
COLUMNS = ("target_id", "position", "wildtype", "alt", "score",
           "model", "model_version", "computed", "licence")


def read_fasta_one(path):
    """The first record of a FASTA file: (name, sequence). One protein per call, on purpose."""
    name, parts = "", []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                break
            name = line[1:].strip()
        elif name:
            parts.append(line.strip())
    seq = "".join(parts).upper()
    if not seq:
        raise SystemExit(f"{path}: no sequence found")
    bad = sorted(set(seq) - set(AMINO))
    if bad:
        raise SystemExit(f"{path}: not a protein sequence (unexpected residues: {', '.join(bad)})")
    return name, seq


def masked_marginals(sequence, model_name, batch=8):
    """log P(residue | context) at every position, with that position masked. Needs torch and fair-esm."""
    try:
        import esm
        import torch
    except ImportError as e:                                       # noqa: PERF203 - the message is the point
        raise SystemExit(
            "this tool needs PyTorch and fair-esm, which GenoSuv deliberately does not depend on:\n"
            "    pip install torch fair-esm\n"
            f"({e})")
    model, alphabet = esm.pretrained.load_model_and_alphabet(model_name)
    model.eval()
    converter = alphabet.get_batch_converter()
    _, _, tokens = converter([("protein", sequence)])
    out = []
    with torch.no_grad():
        for start in range(0, len(sequence), batch):
            stop = min(start + batch, len(sequence))
            rows = tokens.repeat(stop - start, 1)
            for i, pos in enumerate(range(start, stop)):
                rows[i, pos + 1] = alphabet.mask_idx                # +1: the batch converter prepends BOS
            logits = model(rows)["logits"]
            probs = torch.log_softmax(logits, dim=-1)
            for i, pos in enumerate(range(start, stop)):
                out.append(probs[i, pos + 1])
    return out, alphabet


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pathogen", required=True, help="pathogen id, e.g. lassa")
    ap.add_argument("--target", required=True, help="target_id as the catalogue names it, e.g. GPC")
    ap.add_argument("--fasta", required=True, help="the protein, one record")
    ap.add_argument("--dest", required=True, help="directory to write variant_scores.tsv and SCORES.md into")
    ap.add_argument("--model", default="esm2_t33_650M_UR50D", help="fair-esm checkpoint name")
    ap.add_argument("--licence", default="ESM-2 model weights: MIT (Meta AI). Cite Lin et al. 2023.")
    ap.add_argument("--batch", type=int, default=8)
    a = ap.parse_args(argv)

    name, sequence = read_fasta_one(a.fasta)
    print(f"{a.target}: {len(sequence)} residues from {name or a.fasta}", file=sys.stderr)
    marginals, alphabet = masked_marginals(sequence, a.model, batch=a.batch)

    dest = Path(a.dest)
    dest.mkdir(parents=True, exist_ok=True)
    today = date.today().isoformat()
    lines = ["\t".join(COLUMNS)]
    for pos, (wild, logp) in enumerate(zip(sequence, marginals), start=1):
        for alt in AMINO:
            if alt == wild:
                continue
            score = float(logp[alphabet.get_idx(wild)] - logp[alphabet.get_idx(alt)])
            lines.append("\t".join([a.target, str(pos), wild, alt, f"{score:.4f}",
                                    a.model, a.model, today, a.licence]))
    (dest / "variant_scores.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    (dest / "SCORES.md").write_text(
        f"# Variant scores for {a.pathogen}\n\n"
        f"- Target: `{a.target}` ({len(sequence)} residues, from {name or a.fasta})\n"
        f"- Model: `{a.model}`\n"
        f"- Computed: {today} by `tools/esm_precompute.py`\n"
        f"- Licence: {a.licence}\n\n"
        "Each row is the masked-marginal log-likelihood ratio "
        "`log P(wildtype | context) - log P(alt | context)`, so a larger score means the substitution is "
        "more unlike what the model expects for this protein family.\n\n"
        "**What these numbers are not.** They are not evidence of resistance, they are not a phenotype, and "
        "the model has no notion of any drug: a substitution at a position no drug touches can score as "
        "high as one in a binding pocket. They are the weakest tier the catalogue has, and they exist to "
        "put observed variants in an order for a closer look. Before they are shown anywhere, "
        "`genosuv/variantscore.py` checks whether the positions the catalogue already calls "
        "drug-associated score above the rest of this protein; where they do not, the ranking is withheld.\n",
        encoding="utf-8")
    print(f"wrote {dest / 'variant_scores.tsv'} ({len(lines) - 1} rows) and {dest / 'SCORES.md'}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
