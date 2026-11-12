#!/usr/bin/env python3
"""Build a diverse LASV reference panel from a GenBank download (lasv_all.fasta + titles tsv).

Alignment-free: 13-mer containment -> distance estimate d = 1 - c^(1/13).
  1. leader clustering at --rep-d (default 0.03) picks representatives (the panel; keeps diversity, drops near-duplicates)
  2. representatives are single-linkage grouped at --group-d (default 0.12) -> lineage-scale groups G1..Gn per segment
Groups are DATA-DRIVEN, not curated lineage calls. The table lists each group's countries/states so a person can name it
(I-VII); confirm with Nextclade/CLASV before using the names. Output headers: accession|<group>|<segment>.
"""
import argparse, collections, re, sys
from pathlib import Path

K = 13


def read_fa(p):
    d, k = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"):
            k = l[1:].split()[0]; d[k] = []
        elif k:
            d[k].append(l)
    return {a: "".join(b).upper() for a, b in d.items()}


def kmers(s):
    return {s[i:i + K] for i in range(len(s) - K + 1) if "N" not in s[i:i + K]}


def dist(a, b):
    c = len(a & b) / max(1, min(len(a), len(b)))
    return 1 - c ** (1 / K)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True); ap.add_argument("--titles", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--rep-d", type=float, default=0.03); ap.add_argument("--group-d", type=float, default=0.12)
    ap.add_argument("--min-len", type=int, default=3000)
    a = ap.parse_args()
    seqs = read_fa(a.fasta)
    info = {}
    for l in open(a.titles, encoding="utf-8"):
        p = l.rstrip("\n").split("\t")
        info[p[0]] = (p[1], p[2], p[3] if len(p) > 3 else "")
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    fa, tab = open(out / "lasv_refs.fasta", "w"), open(out / "lasv_panel_groups.tsv", "w")
    tab.write("group\tsegment\tn_members\tn_reps\tcountries\tnigeria_states\trepresentative\n")
    for seg, lo in (("S", a.min_len), ("L", 6500)):
        ids = [i for i in seqs if info.get(i, ("",))[0] == seg and len(seqs[i]) >= lo and seqs[i].count("N") / len(seqs[i]) < 0.01]
        ids.sort(key=lambda i: -len(seqs[i]))
        km = {i: kmers(seqs[i]) for i in ids}
        reps, member_of = [], {}
        for i in ids:
            best = min(((dist(km[i], km[r]), r) for r in reps), default=(9, None))
            if best[0] <= a.rep_d:
                member_of[i] = best[1]
            else:
                reps.append(i); member_of[i] = i
        # single-linkage grouping of representatives
        parent = {r: r for r in reps}
        def f(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]; x = parent[x]
            return x
        for x in range(len(reps)):
            for y in range(x + 1, len(reps)):
                if dist(km[reps[x]], km[reps[y]]) <= a.group_d:
                    parent[f(reps[x])] = f(reps[y])
        roots = collections.Counter(f(r) for r in reps)
        order = {r: n for n, (r, _) in enumerate(sorted(roots.items(), key=lambda kv: -sum(1 for i in ids if f(member_of[i]) == kv[0])), 1)}
        for r in reps:
            g = f"{seg}G{order[f(r)]}"
            fa.write(f">{r}|{g}|{seg}\n{seqs[r]}\n")
        for root, gi in sorted(order.items(), key=lambda kv: kv[1]):
            mem = [i for i in ids if f(member_of[i]) == root]
            cty, st = collections.Counter(), collections.Counter()
            for i in mem:
                m = re.search(r"\|(?:Homo sapiens|H\.sapiens|Mastomys[^|]*|[^|]*)\|([^|:]*)(?::\s*([^|]*))?\|", info[i][2])
                src = info[i][2].split("|")
                geo = next((x for x in src if re.match(r"^[A-Z][a-z]+(:|$)", x) and "|" and x not in ("Vero 76 +1",)), "")
                c, _, s_ = geo.partition(":")
                cty[c.strip() or "NA"] += 1
                if c.strip() == "Nigeria" and s_.strip():
                    st[s_.strip()] += 1
            tab.write(f"{seg}G{gi}\t{seg}\t{len(mem)}\t{sum(1 for r in reps if f(r) == root)}\t"
                      f"{';'.join(f'{k}:{v}' for k, v in cty.most_common(5))}\t{';'.join(f'{k}:{v}' for k, v in st.most_common(6))}\t{root}\n")
        print(f"{seg}: {len(ids)} usable sequences -> {len(reps)} representatives in {len(roots)} groups", file=sys.stderr)


if __name__ == "__main__":
    main()
