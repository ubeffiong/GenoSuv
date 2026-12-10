# What linking cases to genomes can do beyond surveillance: plan for the DAVT team

For the DAVT team (and the programme owner who approves each phase). It follows `10_epid_lab_number_linking.md` and builds on what DAVT has already confirmed: the restricted tier is live for named users, `CaseKey` (EPID number) links first and `LabNumber` links to `FieldSampleNumber` second, and DAVT analyses person-to-person transmission from `GenomicContactLinkConcordance`.

## 1. Principle
Linking a genome to a case record is what turns genomic results from "what circulates" into "what it means for patients, labs and the response". The link is only as good as the numbers the laboratory writes on the sheet, so the **first deliverable is the link rate**, reported every month. Everything below is gated on it.

## 2. What exists today
| Piece | Where | Status |
|---|---|---|
| EPID number and lab number columns on the laboratory sheet, validated, alert-only if missing | GenoSuv `prepare` | built, tested |
| Link coverage by month and place | `GenomicLinkCoverage` (public, 1.4.0) | built, tested |
| Case results with EPID key, lab number, Ct, repeat-library flag, sequencing month | `GenomicCaseResults` (restricted) | built, tested |
| Plausibly close genome pairs (at most 10 SNPs, 180 days; settings) | `GenomicContactLinkConcordance` (restricted) | built, tested; `ContactLinked` null until contact data exists |
| Chain rule counts (supported, ruled out, uninformative) | `GenomicClusterRuleSummary` (public) | built, tested; needs a `link_rate` setting |
| Link match, exceptions, adjusted outcome, sequenced-versus-all | `sql/tsql/restricted/` (4 recipes plus a linking view) | executed on SQL Server LocalDB against planted truth; DAVT to run on its own data |
| Lineage-to-lineage distances (collapsed tree) | `GenomicLineageDistance` (public) | built, tested |

## 3. What the link enables
| Area | Question | Genomic side (GenoSuv) | Case side (DAVT, SORMAS) | Caution |
|---|---|---|---|---|
| Data quality | Do genome results sit on the right case? Duplicates, wrong disease, negative case with a genome, mismatched collection month | `CaseKey`, `LabNumber`, `CollectionMonth`, `GenomeStatus` | Case file, test result, sample date | Prompts to check the record, never to edit the genome |
| Laboratory | Which numbers are mistyped; turnaround from sample to sequence; Ct against genome quality; assays against what circulates | `SequencingMonth`, `CtGpc`, `CtL`, completeness, assay mismatch (public) | Sample and report dates, facility | Feedback to the lab privately first |
| Outbreak response | Are these cases one chain? Missed links? Hospital-acquired? | Close pairs, chain rule counts, clusters | Contacts, facility, health-care-worker flag | Close is a prompt, never proof. Contact data is not available yet |
| Clinical | Is outcome associated with a lineage after age and sex? Does Ct (viral load) track outcome? | `Lineage`, variants, `CtGpc` | Outcome, age group, sex, treatment, dates | Association only; no adjustment for treatment or delay yet; needs a clinician and a biostatistician |
| Representativeness | Who gets sequenced? Is it biased toward survivors, one state, one facility? | `GenomicLinkCoverage`, case results | All confirmed cases, outcome, place | Bias in who is sequenced biases every lineage result |
| Health-system planning | Where should capacity go; is coverage equitable? | Sampling plan (GenoSuv command), coverage | Reported cases, facility, population | A recommendation for a person |
| Countermeasures | Do circulating variants hit target regions? Do drug-target markers track response? | `GpcVariants`, drug-target marker table | Treatment, response | "Variation is not resistance"; only the lab confirms |
| Research and sharing | Publications, repository submission, regional reporting | Pseudonymised public release | Consent and ethics register | Only within the consent scope of each sample |

## 4. Phases
Each phase has a gate. DAVT owns the SORMAS-side work; GenoSuv owns the genome-side tables.

**Phase 1: make the link reliable (months 1 to 2).**
- The laboratory fills EPID number and lab number on every sheet; GenoSuv alerts, never blocks.
- DAVT runs `sql/tsql/restricted/00_linked_cases.sql` and `01_link_match_rate.sql` monthly and reports match rate by state and lab.
- DAVT sends the unmatched list (`02_reconciliation_exceptions.sql`) to the named laboratory contact.
- **Gate:** share of sequenced cases linked above an agreed target (proposed 90 percent) for two consecutive months. Until then phases 3 and 4 produce exploratory numbers only.

**Phase 2: data quality and laboratory value (months 2 to 4).**
- Exceptions list as a standing report; duplicates and wrong-disease cases corrected in SORMAS by the case owner.
- Turnaround and Ct-versus-quality views for the laboratory; assay mismatch next to missed-case risk.
- No new schema needed.

**Phase 3: outbreak response (months 3 to 6).**
- DAVT shows `GenomicContactLinkConcordance` pairs next to contact data when SORMAS supplies it; until then "contact unknown".
- DAVT's own thresholds (default 3 SNPs, 42 days) sit inside what GenoSuv sends (10 SNPs, 180 days); the laboratory proposes a Lassa-specific threshold, and `GenomicClusterRuleSummary` gives the clock-based counts to compare.
- **Gate:** DAVT confirms the contact extract and its field names (they are placeholders today).

**Phase 4: clinical and countermeasure questions (months 4 to 8).**
- `03_outcome_by_lineage_adjusted.sql` (stratified odds ratio, age group x sex) and `04_sequenced_vs_all_cases.sql` are the starting point; a biostatistician extends them (treatment timing, delay to presentation).
- Secure side only; output is aggregate; a named clinician signs the wording; `Publishable = 0` rows are never shown.
- **Gate:** the ethics approval covers outcome analysis, and the link-rate gate from phase 1 is met.

**Phase 5: research and sharing (ongoing).**
- Consent and approval register keyed to PayloadId; pseudonymised release; regional and WHO reporting.

## 5. DAVT-side work list
1. Create the restricted client and token (always required); confirm `/v1/health` lists `RestrictedCaseLevel` for it.
2. Apply the upgrade for 1.4.0 (`12_schema_1_4_update.md`): new nullable columns on the restricted case table, two new public tables.
3. Deploy `00_linked_cases.sql` to `genomics_restricted` and grant it only to `genomics_restricted_reader`.
4. Run recipes 01 to 04 on real data and compare with the shape in `tests/test_restricted_recipes_tsql.py`; adjust the outcome and classification value lists in the scripts to your SORMAS values.
5. Name the laboratory contact for the unmatched list; give the EPID format if fixed; confirm `FieldSampleNumber` is where the laboratory number is entered.
6. Send the approval reference to the DAVT administrator after the first restricted payload (retention 365 days from approval).

## 6. Rules that apply to every phase
- Joins and case-level work stay on the secure side and are aggregated immediately; named users; every read is in the audit trail; state users see their own state.
- Wording: association is not cause; a lineage share is a share of what was sequenced; closeness of genomes does not prove transmission.
- Each analysis has an owner and a written limit; a result with fewer than k in a cell is not shown.

## 7. Measures of success
Link rate by state and lab; time from sample to linked genome; share of exceptions closed within a month; share of confirmed cases sequenced and whether it is balanced by outcome and state; number of outbreak investigations in which genomic evidence was used; share of analyses with a named owner and written limit.

## 8. Decisions needed
1. The link-rate gate (proposed 90 percent).
2. Whether the ethics approval covers clinical outcome analysis (phase 4).
3. Who owns each phase on the DAVT side.
