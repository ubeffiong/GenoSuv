# Placing new sequences on an existing tree

`genosuv place TREE ALIGNMENT NEW.fasta --outdir placement` adds new sequences to a tree you already have, without rebuilding it.
In the workflow it is the optional step `place` (off by default): `--run_place --place_tree T.nwk --place_alignment A.fasta --place_new N.fasta`;
results go to `22_placement/`, and the dashboard's lineage pack has a counts-only panel on them.

## What it does

* Reads the tree (Newick with branch lengths), the alignment its tips came from, and new sequences aligned to the same columns.
* Works out, by Fitch parsimony, the set of states compatible with an optimal reconstruction at every edge (a polytomy takes the states held by most children).
* Attaches each new sequence where it adds the fewest substitutions. N, gaps and IUPAC codes are compatible with the states they stand for and are never counted as differences.
* Per sequence it reports the attachment (an edge, a polytomy, or the root edge), the pendant length (substitutions, and substitutions divided by the number of columns), how many positions tie for fewest substitutions, a margin to the next-best position, a confidence label (high: one best position and a margin of 2 or more; medium: one best position, margin 1; low: tied), the substitutions as `site:from>to` (1-based; `from` is the first state, A<C<G<T, of the set at the attachment point), and flags.
* Flags: `identical` (equal to an existing tip; placed as a zero-length sibling), `insufficient` (more than `--max-ambiguous` of sites are not A/C/G/T; reported, not placed), `name_in_tree` (the name is already a tip; skipped), `under_new_sequence` (attached to a sequence placed earlier in this run).
* Handles polytomies, a root edge, and a binary root (its two edges are one unrooted edge and are counted once).
* Writes `placements.tsv`, `placed.nwk` (the extended tree) and `placement_summary.json` (settings, counts, order used, advisory).

## What it does not do

* It is parsimony, not likelihood. It is not UShER (no mutation-annotated tree, no claim of equivalence), and it does not replace a full tree such as IQ-TREE.
* The topology and existing branch lengths are fixed. A new sequence never changes how the old ones relate. The attachment point on an edge is its midpoint (not estimated); a new tip's branch length is the pendant substitution count divided by the alignment length.
* Order matters. Sequences are placed one at a time and each joins the tree before the next, so a later sequence can attach to an earlier one and a different order can give a different tree. `--order input` (default), `name` or `informative` (fewest ambiguous sites first); the order used is recorded.
* New sequences must already be aligned to the same columns as the tree's alignment. It does not align them.
* One tree per run (for a two-segment pathogen, run it once per segment).

## Advisory: when to rebuild

A periodic full rebuild is still advised. `--rebuild-pct` (workflow: `place_rebuild_pct`) sets an advisory: rebuild when more than this percentage of the tips were placed incrementally. The default is 20. That is a rule of thumb chosen as a default, not a validated cutoff. If the tree you give already contains tips placed by an earlier run, pass `--already-placed N` so they count.

## Checks

`tests/test_placement.py` checks exact placements on a 6-tip tree, ties, identical sequences, ambiguity, polytomies and the order; it compares the result with an independent Sankoff parsimony calculation on random trees; places held-out tips from simulated trees (on a simulation, the true sibling edge was the chosen one for about 0.9 of tips and among the tied best for about 0.93, so on simulated clean data only; this says nothing about real data); and times 200 sequences on a 500-tip tree (a few seconds on the development machine).
