#!/usr/bin/env python
"""Stub: validate `genosuv bdsky` against a simulated truth. NOT RUN; BEAST2 has not been run on the generated XML.

A human with BEAST2 (and the BDSKY package) does this once per BEAST2 version:
  1. Simulate sequences and dates under a KNOWN birth-death process (for example with BEAST2's own simulator or any tool you trust), so
     the true reproduction number and becoming-uninfectious rate are known. genosuv/simulate.py makes read- and genome-level fixtures
     with planted lineages but not a birth-death truth, so use it only for the plumbing (table, alignment, dates).
  2. Write alignment.fasta and a sample table (sample_id, collection_date) and run:
         genosuv bdsky alignment.fasta --table samples.tsv --outdir out        (check `genosuv bdsky --help` for exact flags)
  3. Run this script on the outdir to print the posterior against the truth you pass in.
Pass criteria are yours to state in advance (for example: the 95% HPD of Re contains the truth in at least 18 of 20 simulated datasets, and
ESS > 200). Record the outcome by hand in docs/MODEL_VALIDATION.md; bdsky_status.json keeps saying 'xml_validation: NOT VALIDATED' until
the code (genosuv/bdsky.py: XML_VALIDATION) is changed by a person.
"""
import json
import sys
from pathlib import Path


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    out, truth_re = Path(argv[1]), float(argv[2])
    st = json.loads((out / "bdsky_status.json").read_text())
    print("status:", st.get("status"), "|", st.get("xml_validation", ""))
    rows = (out / "bdsky_summary.tsv").read_text().splitlines() if (out / "bdsky_summary.tsv").exists() else []
    print("\n".join(rows) or "no bdsky_summary.tsv: BEAST2 did not run or the log was not usable")
    print(f"compare the reproductiveNumber row's HPD with the planted value {truth_re} by hand; this stub does not decide.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
