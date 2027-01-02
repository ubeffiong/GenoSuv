# GenoSuv: validated, local-first genomic surveillance for Lassa fever and other high-consequence viruses

**Concept note (2 pages)** | Applicant: [PI name, institution] | Target: [NIAID / Fogarty, mechanism to be confirmed with the program officer] | Requested: [amount, years]

## 1. The problem

Lassa fever is endemic in Nigeria and kills between one in five and one in four confirmed patients. By epidemiological week 27 of 2026 the Nigeria Centre for Disease Control and Prevention (NCDC) had recorded 936 confirmed cases and 224 deaths in 23 states, a case fatality rate of 23.9%, against 18.9% over the same weeks of 2025 (NCDC Lassa Fever Situation Report, Epi Week 27, 2026) [update to the latest available week at submission]. A Lassa vaccine is now in phase 2 trials in West Africa, and the first antiviral trials are being planned. Both make genetic variation time-critical: an antigen and assay baseline must exist before rollout, and a drug-target catalogue before a drug is used.

Nigerian laboratories can now sequence, but turning reads into a defensible, shareable result still depends on outside help. Three obstacles recur:

1. **Tools are built for one pathogen or one lab**, and their accuracy on real data is rarely stated.
2. **Data leave the country before the local team can use them**, because the rules for sharing are unsettled and tools do not make them explicit.
3. **Small, tightly linked case counts can identify patients** when results are published as maps and tables.

## 2. What GenoSuv is

GenoSuv is an open, offline-capable toolkit (Python and Nextflow, about 2,900 automated tests) that turns a sequencing run and clinical metadata into consensus genomes, quality calls, lineages, phylogenies, surveillance tables and a privacy-safe dashboard. It was built on the IHVN/ATBU Lassa runs and now serves 29 virus profiles through one engine.

Design rules that distinguish it:

- **Every claim carries its evidence level.** A validation ledger states, per pathogen and analysis, whether it was tested on simulated data only, or on real reads. Labels are computed from recorded results by fixed rules, never typed by hand.
- **Small counts are never shown.** One disclosure floor applies to every public page, and a hidden cell cannot be recovered from a total.
- **Sharing policy is a setting.** Per-field tiers (national only, aggregate, open), a tamper-evident release ledger, and exporters that do not assume one repository.
- **Variation, not resistance.** Drug-target findings come only from a catalogue where each row has a quoted, open-access source and an evidence grade.
- **Honest failure.** When data are too thin, the tool says so and why (for example, a run-yield report) instead of forcing a result. Failed validations are kept in the record.

## 3. Link to Nigeria's surveillance system: DAVT and SORMAS

GenoSuv is built to plug into the platform that IHVN's International Research Center of Excellence has strengthened with NCDC and US CDC (SecureNigeria: irce-secure-nigeria.vercel.app). IHVN upgraded SORMAS, the national case reporting system, to the current global version (a 19-version gap), with 16 disease-specific forms, automatic data checks and downloads of 500+ records cut from over 15 minutes to under 3. The Data Analytics and Visualisation Tool (DAVT) is NCDC's platform for analysing those data: it produces the weekly outbreak report, raises alerts and compares several reporting systems, and it has run nationwide since January 2024. Genomic results have no route into either. GenoSuv adds one, a versioned data contract (schema 1.9) that DAVT joins to SORMAS in SQL:

- **Expands surveillance.** Sequenced cases gain lineage, cluster, introduction-versus-local-spread and lab-performance fields beside their epidemiological record. The public tier holds aggregates only (no cell under 3); a restricted tier links cases by EPID or lab number. Place and disease names are checked against SORMAS lists (37 states, 796 LGAs, 9,283 wards).
- **Triangulates data.** Genomic clusters are tested against SORMAS contact links, with concordance reported per pair, so a reporting gap appears as a disagreement.
- **Improves inference.** Incidence comes from SORMAS and genomes describe only sequenced samples, so every table states its denominator. That supports weighted estimates of lineage share and of imported versus local transmission, not raw sequenced counts.

Status: built and tested against a reference receiver. The live DAVT receiver stores fewer rows than sent for suppressed tables and does not yet store the two newest; closing this with NCDC is part of Aim 3.

## 4. Current status (stated plainly)

Built and tested on simulated truth, and on public real reads for a subset:

- Whole genomes were recovered from real public reads for 9 of 29 profiles, including Lassa and SARS-CoV-2. **No profile has yet met the full "validated" standard** (whole genome, at least 90% lineage agreement with an external tool on at least 5 samples, and a clean same-run negative control).
- On 4 public SARS-CoV-2 runs, GenoSuv and nf-core/viralrecon consensus sequences matched at 0.9999 identity. This shows agreement, not accuracy, as no truth set was used.
- A Lassa run of 193 samples gave almost no usable genomes (median 8,400 reads, under 5% of samples with meaningful virus). The pipeline correctly reported a data problem, which motivates Aim 1.
- Wastewater deconvolution passed simulation criteria on a hold-out seed only after earlier revisions failed; it has not seen real wastewater data. Not yet run: cloud profiles, CI container builds, nanopore.

## 5. Aims

**Aim 1. Validate on real Nigerian Lassa data.** Sequence [N] samples with matched no-template controls and a reference-pipeline comparison, using an enrichment protocol (amplicon or capture) to fix the low-yield problem. Measure genome recovery, lineage agreement, and consensus accuracy against an independent truth set. *Output: the first profile to meet the full validated standard, with the records published.*

**Aim 2. Build the countermeasure baseline.** Freeze a pre-vaccine baseline of glycoprotein variation and antibody-contact sites. Build a sourced, graded Lassa antiviral-target catalogue with a curator review step. Monitor vaccine-insert and diagnostic-assay mismatch. *Output: a versioned baseline and catalogue that trial and public-health teams can cite.*

**Aim 3. Make local ownership real.** Complete the sharing-policy layer with a national laboratory partner and connect GenoSuv to the live DAVT and SORMAS with NCDC, so genomic results reach the weekly report. Run readiness drills on a synthetic outbreak, train [N] analysts at [partner sites], and test end to end on containers in CI. *Output: a tool a national reference laboratory can run, audit and maintain without the original developers.*

## 6. Innovation and significance

The novelty is the combination, not any single model: evidence-labelled outputs, a disclosure rule enforced by tests, sharing policy as code, and a validation harness that refuses unsupported claims. It answers the criticism that outbreak software is unvalidated, unmaintained after the project ends, or tied to one platform, and it is pathogen-agnostic.

## 7. Approach to rigor

Pre-specified validation criteria. Development and hold-out seeds or samples kept separate. Failed results recorded, not removed. Patient-derived data stay local; reports use coded identifiers only. All code, catalogues and validation records open under [licence].

## 8. Team, partners and resources

[PI and co-investigators; IHVN and ATBU as sequencing and clinical partners; a named national laboratory or Africa CDC contact to advise on sharing policy; a bioinformatics lead; a biostatistician.] The codebase and test suite exist, so funding goes to real data, people and validation.

## 9. Request and timeline

[Year 1: Aim 1 sequencing, controls and comparison. Year 2: Aims 2 and 3, catalogue and baseline, training. Year 3: second-country validation and maintenance handover.] Budget lines: sequencing, enrichment panels, personnel, training, computing, publication. [Insert figures.]

## 10. Risks and mitigation

| Risk | Mitigation |
|---|---|
| Too few samples with enough virus | Enrichment protocol; yield threshold agreed before sequencing |
| No public truth set for Lassa | Reference-pipeline comparison plus Sanger or assay confirmation on a subset |
| Sharing rules remain unsettled | Policy is a setting; the tool records what was shared under which terms |
| Maintenance after the grant | Tested documentation, named national maintainer, training |
