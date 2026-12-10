# DAVT mock dashboards

Standalone HTML pages for the DAVT team. Open `index.html` in a browser; no server, no network, no build step to view.
Every number is synthetic and drawn from one seeded world, so totals agree across pages (change the seed in Setup).

| Page | Shows | Tier |
|---|---|---|
| situation | coverage, lineage share, share trend, sample-based growth index, signals | public |
| where | map, place by lineage grid, first seen, movement | public |
| quality | funnel, QC reasons, laboratories, turnaround, Ct band, completeness, provenance | public |
| clusters | cluster list, SNP distance histogram, rule summary | public |
| links | EPID / lab number match rate, the gate, reasons for no match | public |
| clinical (Outcomes) | fatality by lineage, adjusted odds ratios, who is sequenced | public + SORMAS |
| countermeasures | variants by lineage, resistance markers, assay mismatches | public |
| planning | where to sequence next, with weights you set | public + SORMAS |
| casepairs | close pairs and contact concordance (case codes only) | restricted |
| operations | payload history, freshness, suppression, checks | public |
| methods | what each result can and cannot say, disclosure demo, glossary | public |

Genomic charts (each page carries two or three): collapsed and full phylogenetic trees with metadata strips, root-to-tip clock plot,
skyline with interval, arc diagram of movement, ridgeline by zone, genome coverage track, Ct against completeness, SNP distance matrix and
minimum spanning network, close-pair rule plot and network, GPC lollipop, assay oligo map, per-genome mutation highlighter, Ct strip plot by
outcome, sampling (rarefaction) curve, run depth box plots, lineage dendrogram. Panels that need a table the contract does not have yet are
marked "planned" in the mapping table: `GenomicTreeTips` (restricted), `GenomicCladeSummary` and `GenomicCoverageTrack` (public).

Each page has: a Setup panel (k-anonymity, window, seed, provisional months, thresholds, a check of a real payload file read
only in the browser), a cross filter (click a state, lineage or laboratory), Rows / CSV / Info on every panel, click-through
detail drawers, and a table mapping each panel to the real contract table.

Edit the sources in `src/`, then run `python tools/build_davt_mocks.py` (`--check` to test freshness).
`tests/test_davt_mocks.py` checks the pages are fresh, self-contained, and name only real contract tables.
