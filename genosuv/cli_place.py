"""`genosuv place`: add new sequences to an existing tree without rebuilding it (maximum parsimony, fixed topology).

See genosuv/placement.py for what this is and what it is not: it is not UShER, it does not replace a full tree, the order of the
sequences matters, and a periodic full rebuild is still advised (--rebuild-pct sets the advisory; the default is a rule of thumb).
"""
from __future__ import annotations

import sys

from . import placement as P


def _run(a):
    try:
        res, paths = P.place_files(a.tree, a.alignment, a.new, a.outdir, prefix=a.prefix, max_ambiguous=a.max_ambiguous, order=a.order,
                                   rebuild_pct=a.rebuild_pct, already_placed=a.already_placed)
    except (ValueError, OSError) as e:
        print(f"place: {e}", file=sys.stderr)
        return 2
    c, adv = res.summary["counts"], res.summary["advisory"]
    print(f"Placed {c['placed']} of {c['new_sequences']} new sequences on a tree of {c['tree_tips']} tips "
          f"({c['unique_placement']} with one best placement, {c['tied_placement']} tied, {c['identical']} identical to a tip, "
          f"{c['insufficient']} too ambiguous, {c['name_in_tree']} name already in the tree).")
    print("Parsimony placement on a fixed topology; not UShER and not a replacement for a full tree. Order matters: "
          f"placed in the order {a.order}.")
    print(adv["text"])
    for k, v in paths.items():
        print(f"  {k}: {v}")
    return 0


def register(sp):
    s = sp.add_parser("place", help="place new sequences on an existing tree (parsimony, fixed topology) without rebuilding it")
    s.set_defaults(f=_run)
    s.add_argument("tree", help="existing tree, Newick with branch lengths")
    s.add_argument("alignment", help="the alignment the tree's tips came from (FASTA)")
    s.add_argument("new", help="new sequences, FASTA, aligned to the same columns")
    s.add_argument("--outdir", default="placement", help="output folder (default placement)")
    s.add_argument("--prefix", default="", help="file name prefix")
    s.add_argument("--max-ambiguous", dest="max_ambiguous", type=float, default=P.DEFAULT_MAX_AMBIGUOUS,
                   help="fraction of non-ACGT sites above which a sequence is not placed (default %(default)s, a default not a validated cutoff)")
    s.add_argument("--order", choices=list(P.ORDERS), default="input",
                   help="order of placement: input (file order), name, or informative (fewest ambiguous sites first); order matters")
    s.add_argument("--rebuild-pct", dest="rebuild_pct", type=float, default=P.DEFAULT_REBUILD_PCT,
                   help="advise a full rebuild when more than this percentage of tips were placed incrementally (default %(default)s, a rule of thumb)")
    s.add_argument("--already-placed", dest="already_placed", type=int, default=0,
                   help="tips of the input tree that were themselves placed by an earlier run (counts toward the advisory)")
