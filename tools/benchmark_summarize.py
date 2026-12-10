#!/usr/bin/env python3
"""Print the headline numbers of a pipeline_comparison.json (made by `genosuv benchmark-plan --collect`) as a markdown table.

    benchmark_summarize.py RESULTS_DIR/21_benchmark/pipeline_comparison.json

Per sample and segment: positions both call A/C/G/T, mismatches, identity, positions one side calls and the other has as N. Then the
pooled variant overlap and the runtimes. Concordance between two pipelines, never accuracy.
"""
import json
import sys


def main(path):
    d = json.load(open(path, encoding="utf-8"))
    for name, res in d["comparisons"].items():
        print(f"### vs {name}\n")
        c = res.get("consensus", {})
        if "samples" in c:
            print("| sample|segment | status | length ours/theirs | positions both A/C/G/T | mismatches | identity | ours base, theirs N | theirs base, ours N | IUPAC vs base |")
            print("|---|---|---|---|---|---|---|---|---|")
            tot_b = tot_m = 0
            for s in c["samples"]:
                if s["status"] != "compared":
                    print(f"| {s['sample']} | {s['status']} | {s.get('ours_length')}/{s.get('theirs_length')} | | | | | | |")
                    continue
                tot_b += s["positions_both_acgt"]
                tot_m += s["mismatches"]
                idn = "" if s["identity"] is None else f"{s['identity']:.5f}"
                print(f"| {s['sample']} | compared | {s['length']} | {s['positions_both_acgt']} | {s['mismatches']} | {idn} | "
                      f"{s['called_ours_n_theirs']} | {s['called_theirs_n_ours']} | {s['iupac_vs_base']} |")
            n_cmp = sum(1 for s in c["samples"] if s["status"] == "compared")
            print(f"\ncompared {n_cmp} of {len(c['samples'])} records; pooled positions {tot_b}, mismatches {tot_m}"
                  + (f", pooled identity {(tot_b - tot_m) / tot_b:.5f}" if tot_b else "") + "\n")
            print(f"records only in ours: {len(c['only_ours'])}; only in theirs: {len(c['only_theirs'])}\n")
        v = res.get("variants", {})
        if "n_ours" in v:
            print(f"variants: ours {v['n_ours']}, theirs {v['n_theirs']}, shared {v['shared']}, only ours {v['only_ours']}, only theirs {v['only_theirs']}, "
                  f"jaccard {v['jaccard']}\n")
        li = res.get("lineage", {})
        if "n" in li:
            print(f"lineage: {li['agree']} of {li['n']} agree\n")
        print("runtime:", res.get("runtime"))


if __name__ == "__main__":
    main(sys.argv[1])
