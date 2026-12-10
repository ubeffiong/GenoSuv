# GenoSuv to DAVT: update note, schema 1.5.0 (reply to "data for the next analyses")

Written for the DAVT team. Schema **1.5.0** is additive (section 5 adds **1.6.0**, the coverage track): new tables, new nullable columns, nothing renamed. A 1.4.x receiver that ignores unknown tables and columns keeps working.

## 1. Answers to your three questions
1. **Which of items 1 to 4, from which version.** Items 1, 2 and 3 and the public half of item 4 are in 1.5.0. The restricted per-sample One Health rows are not built: they wait for the ethics approval you named.
2. **Tool and clock rate.** TMRCA comes from TreeTime on the IQ-TREE tree, with the clock rate **estimated from the sampling dates** (not fixed); the rate, the temporal-signal verdict and the method string are in every row. Introductions come from an equal-rates ancestral place reconstruction on the same tree; a branch counts only when both ends have posterior 0.8 or more. The origin is an inferred state, not a travel record. There is no per-lineage BEAST interval yet: the 95 percent interval is TreeTime's.
3. **Restricted tip-to-case mapping.** It is carried as one nullable column, `TreeTipId`, on the existing restricted `GenomicCaseResults`. No third restricted table exists. It is sent only in a restricted payload with the token and your approval. If you do not approve it, leave the column unloaded: the public tree stands alone.

## 2. What is new
| Your item | Table / column | Rule |
|---|---|---|
| 1 Lab | restricted `GenomicCaseResults`: `SequencingLab`, `ReferralLab`, `ExtractionBatch`, `SequencingRun` | batch and run are opaque hashes |
| 1 Lab | public `GenomicLabPerformance` (month x laboratory) | laboratories under k pooled as "Other laboratories"; counts 1 to k-1 null; median turnaround in whole months, only with k values |
| 2 Dating | public `GenomicLineageTmrca` | month, 95 percent interval, clock rate, genomes, method, temporal signal; lineages under k genomes not listed; needs the TreeTime stage |
| 2 Introductions | public `GenomicIntroductionsByLineage` | from place, to place, counts and singletons; 1 to k-1 withheld with complementary suppression; "All places" rows |
| 3 Tree | public `GenomicTreeNodes`, `GenomicTreeInfo` | opaque node ids, branch length in substitutions per site, tips of places under k collapsed into their parent, month withheld when place x month under k, method stated |
| 3 Mapping | restricted `GenomicCaseResults.TreeTipId` | see answer 3 |
| 4 One Health | public `GenomicOneHealthSamples`, `GenomicOneHealthLineage` | host groups under k pooled or withheld; no per-sample animal rows |

Non-human samples no longer count in any human table.

## 3. Limits you should know
- Tip ids are made per payload; do not join tips across payloads.
- The month rule is stricter than you asked: a tip loses its month when fewer than k genomes share its place and month.
- A count of collapsed tips of 1 to k-1 is null.
- TMRCA needs the TreeTime stage switched on; otherwise the table is skipped with the reason in `GenomicSuppressionReport`.
- Laboratory columns come from the sample sheet (`sequencing_lab`, `referral_lab`, `sequencing_run`, `batch`, `host_species`). A missing laboratory name raises an alert and never stops the run.
- Introduction counts depend on who was sampled; a singleton is also what a sampling gap looks like.

## 4. What DAVT must do to load 1.5.0
Re-apply `02_payload_tables.sql` (new public tables), `03_restricted_tables.sql` (five new nullable columns on `GenomicCaseResults`), then `04_load_procedure.sql` and `05_load_restricted_procedure.sql`. The T-SQL is generated and has not been run on SQL Server by GenoSuv.
Please tell us whether your loader ignores unknown columns, and whether you approve the `TreeTipId` mapping.

## 5. Your "planned only" list: what 1.5.0 changes
The mock names `GenomicTreeTips` and `GenomicCladeSummary` as planned tables. Neither exists under that name; `GenomicTreeNodes` replaces both.

| Not drawn yet | Status after 1.5.0 | How |
|---|---|---|
| Root-to-tip clock plot (one value per genome by month) | **Possible** | Add `BranchLength` down from the root to each tip in `GenomicTreeNodes` (substitutions per site) and plot it against the tip `Month`. Tips whose month is withheld (`Suppressed = true`, place x month under k) are left out of the plot. The fitted rate is in `GenomicLineageTmrca.ClockRate` |
| Collapsed tree | **Possible** | Group `GenomicTreeNodes` tips by `Label` (check `LabelIsLineage`), or by `Place`. `TipsBelow` gives the listed tips under each node. No separate clade table is needed |
| Tree coloured by place | **Possible** | `GenomicTreeNodes.Place` on tips. Tips of places under k are collapsed into their parent and are not coloured; `NCollapsedTips` is null when that count is 1 to k-1 |
| Tree with outcome | **Possible only with the restricted mapping** | Join restricted `GenomicCaseResults.TreeTipId` to `GenomicTreeNodes.NodeId`, then `CaseKey` (EPID number) to the SORMAS outcome, on the secure side. Needs your approval of `TreeTipId` (section 1, answer 3). Without it, use the public `GenomicOutcomeByLineage` |
| Tree with link status | **Possible only with the restricted mapping** | Same join; use `Joinable` and `CaseKeyKind` from `GenomicCaseResults` |
| Genome coverage track | **Added in schema 1.6.0** | Public `GenomicCoverageTrack`: segment x 100 bp bin on one named reference, `NGenomes`, `NCovered10x` (genomes with mean depth of at least 10), `MedianDepth`. Positions are on `Reference`; genomes mapped to another reference of the segment are not counted. A segment with fewer than k genomes is not listed; `NCovered10x` is null when it or its complement is 1 to k-1. There is no Ct-band split. Needs runs made with the updated mapping step (it writes `04_consensus/<sample>.coverage_windows.bed.gz`) |
| Per-laboratory panels | **Possible** | `GenomicLabPerformance` (month x laboratory) is the laboratory column you lacked. It has no place column, so it is national only |
| State-scoped users: cluster, quality and link panels are national-only | **Not changed** | 1.5.0 adds no state column to `GenomicClusterSummary`, the quality tables or any link table. `GenomicTreeNodes.Place` is state level, so tree panels can be scoped by state. Tell us which tables need a state column; each is a new nullable column (minor version) and each adds small cells that must be pooled |

Tree panels are drawn from the sampled genomes only. Closeness on a tree is not a transmission link.
