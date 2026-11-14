# Analytics catalog (version 1.2.0, schema 1.0.0)

Generated from `genosuv/data/davt/catalog.json` by `genosuv davt-catalog --markdown`. Do not edit by hand.

The catalog is the honest map of what can be shown from GenoSuv output. Nothing is marked *available* unless a GenoSuv output supports it today.

## Statuses

- **available** (53): Computed from GenoSuv outputs today.
- **needs_sormas** (29): Needs SORMAS fields joined to the sequenced samples.
- **needs_input** (25): Needs a setting or file the user supplies.
- **future_support** (8): Blocked only by data that are being added to SORMAS (contact tracing). See FutureSupportNeeds.
- **not_possible** (17): Needs data that nobody collects here, or is a judgement and not an output.

Tiers: **public** = aggregates safe for a public visualisation; **restricted** = case level, DAVT's secure side only; **internal** = a GenoSuv page or file, not sent.

**Contact tracing (future_support).** SORMAS is being extended with contact tracing. The contact field names listed under *Future support needs* are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema. The reserved tables `GenomicClusterConcordanceSummary` (public) and `GenomicContactLinkConcordance` (restricted) exist in the contract from version 1.0.0 and carry no rows until a contact extract is supplied, so filling them later is an additive change.

## Cross-border

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| xb-context | Regional phylogenetic context | internal | needs_input | A reference panel of public sequences labelled by country (fetch-refs can download accessions); other countries' unpublished data are not available. |  |  | per run |
| xb-importation | Importation candidate cases | restricted | not_possible | Needs travel destinations and other countries' genomes; SORMAS holds only a yes or no for travel. | Travelled |  | per run |
| xb-incidence | Regional incidence context | public | not_possible | Other countries' case data are not collected here. |  |  | per run |

## Environment

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| env-wastewater | Wastewater against clinical detections | public | not_possible | No environmental or wastewater sequencing is collected. |  |  | per run |
| env-coverage | Environmental sampling coverage | public | not_possible | No environmental sampling programme feeds GenoSuv. |  |  | per run |
| env-leadtime | Environmental lead-time record | public | not_possible | No environmental data. |  |  | per run |

## Epidemic dynamics

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| rt-sequenced | Reproduction number from sequenced samples | public | available | Not incidence-based Rt. |  | GenomicRtEstimates | per run |
| rt-incidence | Reproduction number from reported incidence | public | needs_sormas | Case counts by onset date from SORMAS supplied as the case_counts file (--case_counts). | DateOfOnset; DateOfReport; ResponsibleRegion; CaseClassification; IsDeleted | GenomicRtEstimates | per run |
| rt-by-lineage | Reproduction number by lineage | public | not_possible | Lineage-specific Rt needs lineage on most cases; only sequenced samples carry it, so the result would describe sampling. Not offered. |  |  | per run |
| phase-by-lga | Epidemic phase indicator by place | public | needs_sormas | Incidence by place from SORMAS (case_counts). | DateOfOnset; ResponsibleDistrict; CaseClassification |  | per run |
| rt-table | Reproduction number table with interpretation | public | available | Interpretation wording is the user's; GenoSuv gives intervals. |  | GenomicRtEstimates | per run |
| ews-aberration | Genomic aberration signal | public | available | A signal is a prompt to look. |  | GenomicEarlyWarningSignals | per run |
| ews-active | Active early-warning events | public | available |  |  | GenomicEarlyWarningSignals | per run |
| ews-lead-time | Lead time of genomic against epidemiological detection | public | needs_sormas | SORMAS report dates and at least several payloads over time. | DateOfReport; DateOfOnset |  | per run |
| ews-history | Signal history | internal | available | Accumulates as payloads are archived. |  |  | per run |
| own-outcomes | Outcome associations among sequenced test-positives | public | available | Association, not causation; small numbers. |  | GenomicOutcomeByLineage | per run |
| own-sormas-outcome | Outcome and classification from SORMAS for every sequenced case | restricted | needs_sormas | SORMAS extract joined to the sequenced sample. | CaseOutcome; CaseOutcomeDate; CaseClassification; PresentCondition |  | per run |
| own-rodent-exposure | Rodent exposure of sequenced cases | public | needs_sormas | SORMAS exposure fields, k-suppressed, joined to sequenced cases. Exposure is self-reported. | RodentsAroundHouse; TouchedRodents; HuntedRodents; AteRodents |  | per run |
| time-reporting-completeness | Nowcast of recent cases not yet reported | public | needs_sormas | SORMAS case counts with onset and report dates (case_counts file) for the epi-model nowcast; the model is built (29_epi_models). | DateOfOnset; DateOfReport; ResponsibleRegion; CaseClassification; IsDeleted |  | per run |
| rt-nowcast-incidence | Reproduction number with delay-corrected recent cases | public | needs_sormas | SORMAS counts as the case_counts file for the epi models. | DateOfOnset; DateOfReport; ResponsibleRegion; CaseClassification; IsDeleted | GenomicRtEstimates | per run |
| ews-weekly-rules | Weekly early-warning rules on reported incidence | public | needs_sormas | SORMAS weekly counts; the Farrington-style and EARS rules are implemented (29_epi_models). | DateOfReport; DateOfOnset; ResponsibleRegion; CaseClassification | GenomicEarlyWarningSignals | per run |
| clin-symptoms-by-label | Symptom profile by lineage (descriptive) | public | needs_sormas | SORMAS symptom fields joined to lineage; descriptive only. Clinical features differ by presentation time and by who is sequenced; no causal reading. | Fever; Headache; Bleeding; Vomiting; Diarrhea; SoreThroat; CaseId | GenomicLineageByPeriod | per run |
| gen-skygrid-vs-cases | Skygrid population size against reported cases over time | public | needs_input | BEAST run plus SORMAS case counts; Ne is not the number of cases. | DateOfOnset; CaseId | GenomicTmrcaSkygrid | per run |

## Equity

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| spread-share-of-cases | Share of reported cases that were sequenced, by place and month | public | needs_sormas | Reported case counts from SORMAS for CasesReported. | CaseId; DateOfReport; ResponsibleRegion; ResponsibleDistrict; Disease; CaseClassification; IsDeleted | GenomicSequencingByPeriodPlace | per run |
| equity-vaccination | Vaccination coverage by place | public | not_possible | There is no licensed Lassa vaccine to record; the SORMAS immunisation table holds other diseases' vaccines. | VaccinationStatus |  | per run |
| equity-age | Age distribution of sequenced cases | public | available |  |  | GenomicSequencedDemographics; GenomicAgeSexBandByLineage | per run |
| equity-sequencing | Sequencing equity: sequenced share by place, age and sex | public | needs_sormas | Reported cases by place, age and sex as denominators. | ResponsibleDistrict; Sex; AgeGroup; CaseId |  | per run |
| cov-by-outcome-class | Sequencing coverage by case classification and outcome | public | needs_sormas | Reported cases by classification and outcome from SORMAS as denominators. | CaseClassification; CaseOutcome; CaseId; ResponsibleRegion; DateOfReport; IsDeleted | GenomicSequencingByPeriodPlace; GenomicOutcomeByLineage | per run |
| cov-by-onset-delay | Does sequencing favour early or late presentation? Sequenced share by days from onset to sample | public | needs_sormas | SORMAS onset and sample dates for all cases. | DateOfOnset; DateSampleCollected; CaseId | GenomicTurnaroundStages | per run |
| cov-representativeness | Representativeness of sequenced cases against all cases (age, sex, place, outcome) | public | needs_sormas | Distribution of the same fields among all reported cases from SORMAS. | AgeGroup; Sex; ResponsibleRegion; CaseOutcome; CaseId | GenomicSequencedDemographics; GenomicSequencingByPeriodPlace | per run |
| desc-sequenced-vs-unsequenced | Clinical and epidemiological description: sequenced against unsequenced cases | public | needs_sormas | The same description for all cases from SORMAS. | AgeGroup; Sex; CaseOutcome; CaseClassification; ResponsibleRegion; DateOfOnset; RodentsAroundHouse | GenomicSequencedDemographics | per run |

## Ethics and sharing

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| dep-status | Deposition status in ENA, GenBank, Pathoplexus | internal | needs_input | GenoSuv builds submission packages but does not upload; accession numbers returned by a repository must be recorded in a file for status to be shown. Pathoplexus has no Lassa organism (checked 2026-11-13). |  |  | per run |
| dep-accession-latency | Time from package to accession | internal | needs_input | Accession dates recorded by the user. |  |  | per run |
| dep-ethics | Ethics and access-and-benefit-sharing status | internal | needs_input | Only the consent statement (confirm_release) is recorded; ethics approvals and ABS agreements need a register. |  |  | per run |
| dep-detail | Deposit detail per sequence | restricted | needs_input | As for deposition status; the submission package's validation report lists what was blocked. |  |  | per run |
| ops-dhis2 | DHIS2 reporting status | internal | needs_input | GenoSuv writes DHIS2 line-list files (13_exports) but does not receive confirmation from DHIS2. |  |  | per run |
| ethics-gates | Sequence status across consent, ethics and data-use gates | internal | needs_input | Only the consent statement is recorded (confirm_release); ethics and data-use decisions need a register. |  |  | per run |
| ethics-blocked | Sequences blocked from release and why | restricted | available | Present when the submission package was built. |  |  | per run |
| ethics-latency | Time from sequence to deposition | internal | needs_input | Deposition dates recorded by the user. |  |  | per run |
| dq-suppression-transparency | What was pooled or withheld, and how much | public | available |  |  | GenomicSuppressionReport | per run |
| gov-payload-provenance | Provenance of every number: payload, batch, settings hash, versions | public | available |  |  | GenomicPipelineVersions | per run |
| gov-consent-register | Consent and data-use status of the data shared | internal | needs_input | A register of consent scope and data-use terms; GenoSuv records only the release confirmation. |  |  | per run |

## Laboratory network

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| life-latency | Sample turnaround: collection to received to sequenced to result | restricted | needs_sormas | SORMAS sample dates joined to the sequenced sample by EpidNumber or CaseId. | DateSampleCollected; DateSentToLaboratory; DateReceivedInTheLaboratory; PathogenTestDateResultReleased | GenomicTurnaroundStages | per run |
| lab-performance | Per-laboratory performance | public | needs_sormas | SORMAS test results joined to sequencing outcome by sample. | LabFacility; Result; SampleDate; ReceivedDate |  | per run |
| lab-turnaround | Turnaround by laboratory | public | needs_sormas |  | LabFacility; SampleDate; ReceivedDate; DateSentToLaboratory; DateReceivedInTheLaboratory |  | per run |
| lab-rejection | Sample rejection reasons | public | not_possible | The SORMAS schema given has no rejection reason field (Result and Received only). |  |  | per run |
| own-assay-mismatch | Assay primer and probe mismatch against circulating genomes | public | needs_input | The assay table (setting assays); GenoSuv bundles no primer sequences. |  | GenomicAssayMismatchSummary; GenomicDimAssay | per run |
| cov-by-lab | Sequencing coverage by submitting laboratory | public | needs_sormas | SORMAS test results with LabFacility joined to the sequenced samples. | LabFacility; SampleDate; Result; CaseId | GenomicDimLab | per run |
| assay-3prime-share | Share of circulating genomes with a 3-prime primer mismatch, per oligo | public | needs_input | The assay table (setting assays): GenoSuv bundles no primer or probe sequences. |  | GenomicAssayMismatchSummary; GenomicDimAssay | per run |
| assay-ct-vs-mismatch | Does mismatch burden shift Ct? (effect per 3-prime mismatch with interval) | internal | needs_input | The assay table and Ct values for both targets. Confounded by viral load and lineage. |  |  | per run |
| assay-gpc-l-discordance | GPC against L Ct discordance and probable mismatch cases | internal | needs_input | The assay table and both targets' Ct. |  |  | per run |
| assay-negatives-with-reads | Candidate false negatives: PCR-negative samples with sequencing evidence | public | needs_input | PCR result in the metadata; a negative-template control for any call. |  | GenomicNegativesAuditSummary | per run |
| lab-sequencing-capacity | Sequencing throughput of the laboratory per month | public | available |  |  | GenomicSampleFunnel; GenomicDimLab | per run |
| lab-positive-rate | Share of laboratory results that are positive, by laboratory and month | public | needs_sormas | SORMAS test results only. | LabFacility; Result; SampleDate; ReceivedDate |  | per run |
| lab-concordance-pcr-seq | Agreement between PCR result and sequencing outcome, by Ct band | public | needs_sormas | SORMAS PCR results joined to genome status. | PathogenTestResult; PathogenTestType; CaseId | GenomicCtBandByLineage; GenomicRunSummary | per run |

## Lineage and diversity

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| spread-cases-lineage | Sequenced cases over time by lineage | public | available | Sequenced samples only. |  | GenomicLineageByPeriod; GenomicLineageByWeekPlace | per run |
| turnover-frequency | Lineage frequency over time | public | available |  |  | GenomicLineageByPeriod | per run |
| turnover-growth | Growth rate per lineage | public | available | Exploratory; needs enough samples per month; a share among sequenced samples. |  | GenomicGrowthRates | per run |
| turnover-verdict | Turnover verdict | internal | not_possible | A verdict is a judgement; rates with intervals are shown instead. |  |  | per run |
| own-diversity | Nucleotide diversity by group | public | available |  |  | GenomicDiversityByGroup; GenomicDivergenceFromReference | per run |
| own-lineage-place | Lineage by place and month | public | available | State level by default. | ResponsibleRegion; ResponsibleDistrict | GenomicLineageByPeriod; GenomicLineageByWeekPlace; GenomicDimPlace; GenomicDimLineage; GenomicDimDate | per run |
| own-case-results | Case-level genomic results for the SORMAS record | restricted | needs_sormas | A join key in the sample table (sormas_key) built from the SORMAS extract; without it rows are keyed to anonymous sample labels and cannot be joined. | EpidNumber; CaseId; FieldSampleNumber; SampleUuid | GenomicCaseResults | per run |
| own-negatives | PCR-negative cohort analysis | public | available | Candidates only; needs a negative control for calls. |  | GenomicNegativesAuditSummary | per run |
| gen-divergence | How divergent sequenced genomes are from their nearest reference, by label | public | available |  |  | GenomicDivergenceFromReference | per run |
| gen-ct-by-lineage | Ct distribution by lineage | public | available | Ct is not comparable across assays and laboratories. |  | GenomicCtBandByLineage | per run |
| gen-age-sex-lineage | Lineage by age band and sex | public | available |  |  | GenomicAgeSexBandByLineage | per run |
| gen-evolution-screens | Reassortment and recombination screens (counts) | public | available | Screen hits are not confirmed. |  | GenomicEvolutionScreenSummary | per run |
| gen-tmrca | Root date and clock rate with intervals | public | needs_input | BEAST run (--run_beast) with enough dated samples. |  | GenomicTmrcaSkygrid | per run |
| gen-first-detection | First month each lineage was sequenced, by place | public | available | First sequenced is not first present: sampling decides. |  | GenomicLineageByPeriod | per run |

## Molecular and antigen

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| escape-post-rollout | Escape substitutions detected after rollout | public | not_possible | There is no vaccine rollout to compare with yet. |  |  | per run |
| escape-baseline | Pre-rollout baseline of antigen substitution frequency | public | available | A frequency among sequenced samples, not a measure of escape. |  | GenomicVariantFrequencyByPeriod | per run |
| escape-log | Full log of antigen substitutions | public | available | Variants carried by fewer than k genomes are not listed. |  | GenomicVariantFrequencyByPeriod | per run |

## Pipeline and operations

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| pipe-dag | Pipeline stages and what each produced (DAG) | internal | available |  |  |  | per run |
| pipe-versions | Software and container version pins | public | available |  |  | GenomicPipelineVersions | per run |
| pipe-reproducibility | Reproducibility check (same input, same output) | internal | needs_input | Two runs of the same input to compare; GenoSuv records settings and versions (ParamsHash) but does not repeat runs. |  |  | per run |
| pipe-stage-latency | Pipeline stage duration (median, 95th percentile) | internal | available | Compute time of tasks, not turnaround of a sample. |  |  | per run |
| life-inflight | Samples currently in flight | internal | not_possible | GenoSuv sees finished runs only; in-flight tracking needs a laboratory information system that nobody feeds into GenoSuv. |  |  | per run |
| ns-build-freshness | Nextstrain build freshness over time | internal | needs_input | GenoSuv writes an Auspice file (18_auspice) but does not run or track Nextstrain builds; a build log would have to be supplied. |  |  | per run |
| ns-auspice-export | Auspice export produced for this run | internal | available |  |  |  | per run |
| payload-freshness | Data export history (when each payload was built, what it replaced) | internal | available |  |  |  | per run |
| sormas-schema-map | Schema integration map: genomic fields and SORMAS fields | public | available |  |  | GenomicCatalog | per run |
| sormas-lineage-latency | Time from genome result to lineage appearing in SORMAS | internal | needs_input | GenoSuv does not write back to SORMAS; the latency can only be measured once a write-back (for example into VirusStrain) exists and its timestamps are logged. | VirusStrain; LabChangedAt |  | per run |
| sormas-field-mapping | Sample field-mapping detail (sample table to SORMAS) | internal | available |  |  |  | per run |
| ops-ccp | Critical control point status | internal | not_possible | An operations monitoring system; not part of the genomic outputs. |  |  | per run |
| ops-alerts | Alert log, last 30 days | internal | not_possible | Alert history from a monitoring system; GenoSuv writes run logs, not alerts. |  |  | per run |
| ops-backup | Backup and archive status | internal | not_possible | Storage operations; not part of the genomic outputs. Payload archives are hash-checked (MANIFEST.json). |  |  | per run |
| dec-top8 | Top decisions this week | internal | not_possible | A decision list is a human judgement; GenoSuv supplies the evidence panels, not the recommendations. |  |  | per run |
| dec-coverage | Surveillance coverage across domains | public | available | Counted from this catalog by status. |  | GenomicCatalog | per run |
| dec-changes | What changed since the last payload | internal | available | Needs at least two payloads of the same run. |  |  | per run |
| dec-gap-closure | Gap closure status | internal | available |  |  | GenomicCatalog | per run |
| wf-cycle | Weekly cycle, refresh cadence, escalation triggers | internal | not_possible | An organisational process, not an analytic; the refresh cadence of each analytic is in this catalog. |  |  | per run |
| wf-roles | Role to page mapping | internal | not_possible | An organisational decision for DAVT. |  |  | per run |

## Place and time

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| tx-lga-timeline | Introduction timeline by place | public | needs_input | BEAST discrete-trait run (--run_beast with a place trait) for dated introductions; the parsimony transitions are available now. |  | GenomicPhylogeographyTransitions; GenomicTmrcaSkygrid | per run |
| tx-migration | Migration routes between places | public | available | Describes the sequences sampled, not the route or direction of spread. |  | GenomicPhylogeographyTransitions | per run |
| tx-route-bf | Route support (Bayes factors) | public | needs_input | BEAST discrete-trait run with BSSVS (--run_beast, trait setting). |  |  | per run |
| tx-first-detection | First detection against inferred introduction by place | public | needs_input | BEAST discrete-trait dating plus the first sequenced collection month (available). |  |  | per run |

## Seasonality

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| season-sequenced-by-month | Seasonality of sequenced samples (calendar month across years) | public | available | Seasonality of sampling effort and of disease are mixed. |  | GenomicSequencingByPeriodPlace; GenomicDimDate | per run |
| season-incidence-overlay | Seasonal incidence of reported cases with sequencing overlay | public | needs_sormas | SORMAS case counts by month. | DateOfOnset; DateOfReport; CaseClassification; IsDeleted | GenomicDimDate; GenomicSequencingByPeriodPlace | per run |
| season-lineage | Lineage mix in the assumed high-transmission season against the rest of the year | public | available | The season months are an assumption (dashboard_season_months). |  | GenomicLineageByPeriod; GenomicDimDate | per run |

## Sequencing quality

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| pipe-funnel | Funnel: samples, sequenced, genome passing QC | public | available | Counts describe the run, not incidence. |  | GenomicRunSummary; GenomicSampleFunnel | per run |
| life-throughput | Samples sequenced over time | public | available |  |  | GenomicSequencingByPeriodPlace; GenomicSampleFunnel | monthly |
| qc-gates | Pass and fail counts per QC gate | public | available |  |  | GenomicSegmentSummary; GenomicQcFailureReasons | per run |
| qc-failure-reasons | Why samples did not give a genome | public | available |  |  | GenomicQcFailureReasons | per run |
| qc-failed-log | Failed sample log | restricted | available | Case level: restricted tier only. |  | GenomicCaseResults | per run |
| sormas-field-coverage | Coverage of genomic fields in the sample table | public | available |  |  | GenomicMetadataCompleteness | per run |
| qa-accuracy | Lineage-call accuracy over time | internal | needs_input | A second lineage caller's results (CLASV) or reference calls to compare with; Nextclade calls alone cannot measure accuracy. |  |  | per run |
| qa-disagreement | Types of disagreement between lineage tools | internal | needs_input | As above; GenoSuv has the lineage-concordance command when both result sets exist. |  |  | per run |
| qa-version-history | Nextclade and CLASV version history | public | available | One version per payload; the history builds up across payloads. |  | GenomicPipelineVersions | per run |
| own-run-summary | Run summary | public | available |  |  | GenomicRunSummary | per run |
| own-segment-quality | Genome quality by segment (never collapsed) | public | available |  |  | GenomicSegmentSummary; GenomicCompletenessByPeriod; GenomicDepthBands | per run |
| dq-reconciliation | Reconciliation checks run on every payload | public | available |  |  | GenomicDataQualityChecks | per run |
| dq-completeness-trend | Metadata completeness over time (payload to payload) | internal | available | The trend builds up as payloads accumulate. |  | GenomicMetadataCompleteness | per run |
| dq-sormas-id-match | Share of sequenced samples matched to a SORMAS case | internal | needs_sormas | SORMAS keys and GenoSuv's restricted GenomicCaseResults (or the sormas_key column). | EpidNumber; CaseId; FieldSampleNumber; SampleUuid |  | per run |
| dq-date-consistency | Date logic across SORMAS and GenoSuv (collection after onset, result after collection ...) | internal | needs_sormas | SORMAS dates joined to sequenced samples. | DateOfOnset; DateSampleCollected; DateReceivedInTheLaboratory; PathogenTestDateResultReleased |  | per run |
| gen-depth-quality | Depth and breadth quality of genomes by segment | public | available |  |  | GenomicDepthBands | per run |
| gen-metadata-completeness | Completeness of the clinical and epidemiological fields in the sample table | public | available |  |  | GenomicMetadataCompleteness | per run |

## Timeliness

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| time-onset-to-sample | Delay from symptom onset to sample collection | public | needs_sormas | All cases' dates are in SORMAS; GenoSuv has them only for sequenced samples (onset_to_collection). GenoSuv's own table covers sequenced samples only. | DateOfOnset; DateSampleCollected; CaseId; ResponsibleRegion | GenomicTurnaroundStages | per run |
| time-sample-to-result | Delay from sample collection to laboratory result | public | needs_sormas | SORMAS sample and result dates. | DateSampleCollected; DateReceivedInTheLaboratory; PathogenTestDateResultReleased; LabFacility |  | per run |
| time-result-to-sequence | Delay from laboratory result to sequencing | public | needs_sormas | SORMAS result date joined to GenoSuv's sequencing date by sample. | PathogenTestDateResultReleased; DateReceivedInTheLaboratory | GenomicTurnaroundStages | per run |
| time-notification-delay | Delay from onset to notification (report) in SORMAS | public | needs_sormas | SORMAS only: GenoSuv adds nothing; it is listed because the nowcast and Rt analytics depend on it. | DateOfOnset; DateOfReport; DateOfNotification; ResponsibleRegion |  | per run |
| time-end-to-end | End-to-end delay from onset to a sequenced genome | public | available | Sequenced samples only; recent months are right-truncated. |  | GenomicTurnaroundStages | per run |

## Transmission

| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |
|---|---|---|---|---|---|---|---|
| tx-network | Transmission network: genomic distance with contact-tracing links | restricted | future_support | Contact tracing data are being added to SORMAS. Genomic closeness is not proof of transmission. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus | EpidNumber; CaseId | GenomicContactLinkConcordance | per run |
| tx-concordance | Cluster concordance: genomic clusters against recorded contact links | public | future_support | Contact tracing data are being added to SORMAS. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |  | GenomicClusterConcordanceSummary | per run |
| tx-snp-distribution | Pairwise SNP distance distribution | public | available |  |  | GenomicSnpDistanceDistribution | per run |
| tx-clusters | Cluster sizes (no membership) | public | available | A cluster is a SNP-distance group. |  | GenomicClusterSummary | per run |
| tx-pairs | Candidate transmission pairs | restricted | future_support | Contact tracing data are being added to SORMAS. Pair-level data are restricted tier only. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus | DateOfOnset; ResponsibleDistrict | GenomicContactLinkConcordance | per run |
| tx-serial-interval | Serial interval estimated from linked contact pairs | restricted | future_support | Contact tracing data are being added to SORMAS. Needs the contact link to know who infected whom. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus | DateOfOnset |  | per run |
| tx-trees | Transmission trees (TransPhylo, outbreaker2) | restricted | needs_input | Switch on --run_transmission with a dated tree; hypothesis-generating only (Lassa is mostly rodent-to-human). Contact data would let the result be checked against recorded links. |  |  | per run |
| contact-superspreading | Distribution of secondary cases per source case (superspreading) | restricted | future_support | Contact tracing data are being added to SORMAS. Needs recorded contacts; with Lassa most cases are spillover, so offspring counts are mostly zero. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus | CaseId | GenomicContactLinkConcordance | per run |
| contact-linked-share | Share of genomic clusters with at least one recorded contact link | public | future_support | Contact tracing data are being added to SORMAS. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |  | GenomicClusterConcordanceSummary | per run |
| contact-chain-vs-cluster | Does the size of a contact chain match the genomic cluster size? | restricted | future_support | Contact tracing data are being added to SORMAS. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |  | GenomicContactLinkConcordance | per run |
| contact-followup-completeness | Contact follow-up completeness and its effect on cluster detection | public | future_support | SORMAS contact follow-up data only; listed because it limits every contact-linked analytic. Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus |  |  | per run |

## Details

One block per analytic: the question it answers, how it is defined and read, what it needs, and how it can mislead.

### pipe-dag - Pipeline stages and what each produced (DAG)

- Status: **available**; tier: internal; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which steps ran and what did each produce?
- Definition: Ordered steps of the run with their output folders.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: flow diagram
- QA checks: Run files present.
- Cookbook: `internal_pipeline_dag` (sql/ansi/analytics/internal_pipeline_dag.sql, sql/tsql/analytics/internal_pipeline_dag.sql) in docs/davt/03_analytics_cookbook.md#internal_pipeline_dag

### pipe-versions - Software and container version pins

- Status: **available**; tier: public; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which software versions produced these numbers?
- Definition: Package, GenoSuv and setting values recorded for the run (GenomicPipelineVersions).
- Grain: GenomicPipelineVersions: run x component
- Required tables: GenomicPipelineVersions
- Required columns: GenomicPipelineVersions.Component, GenomicPipelineVersions.Version, GenomicPipelineVersions.Kind
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Run files present.
- Cookbook: `pipeline_versions` (sql/ansi/analytics/pipeline_versions.sql, sql/tsql/analytics/pipeline_versions.sql) in docs/davt/03_analytics_cookbook.md#pipeline_versions

### pipe-reproducibility - Reproducibility check (same input, same output)

- Status: **needs_input**; tier: internal; family: ops; owner: Data engineer; refresh: per run
- Question: Does the same input give the same output?
- Definition: Compare ParamsHash and outputs of two runs of the same input.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Run files present.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Two runs of the same input to compare; GenoSuv records settings and versions (ParamsHash) but does not repeat runs.

### pipe-funnel - Funnel: samples, sequenced, genome passing QC

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How many samples reached each stage?
- Definition: Count of samples at received, sequenced, genome_pass, lineage_assigned, per collection month.
- Grain: GenomicRunSummary: one row per run; GenomicSampleFunnel: month x stage
- Required tables: GenomicRunSummary, GenomicSampleFunnel
- Required columns: GenomicRunSummary.Pathogen, GenomicRunSummary.NSamples, GenomicRunSummary.NSequenced, GenomicRunSummary.NNotSequenced, GenomicRunSummary.NPass, GenomicRunSummary.NPartial, GenomicRunSummary.NFail, GenomicRunSummary.DepthGate, GenomicRunSummary.DataCutoff, GenomicSampleFunnel.Period, GenomicSampleFunnel.Stage, GenomicSampleFunnel.NSamples
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: funnel by month
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `funnel_by_month` (sql/ansi/analytics/funnel_by_month.sql, sql/tsql/analytics/funnel_by_month.sql) in docs/davt/03_analytics_cookbook.md#funnel_by_month

### pipe-stage-latency - Pipeline stage duration (median, 95th percentile)

- Status: **available**; tier: internal; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which pipeline stage is slow?
- Definition: Median and P90 task duration per process from trace.txt.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: bar of durations
- QA checks: Run files present.
- Cookbook: `internal_stage_latency` (sql/ansi/analytics/internal_stage_latency.sql, sql/tsql/analytics/internal_stage_latency.sql) in docs/davt/03_analytics_cookbook.md#internal_stage_latency

### life-latency - Sample turnaround: collection to received to sequenced to result

- Status: **needs_sormas**; tier: restricted; family: timeliness; owner: Surveillance epidemiologist; refresh: per run
- Question: How long does a sample take from collection to result?
- Definition: Median and P90 of (result date - collection date) per month and laboratory; SORMAS dates joined on sample.
- Grain: GenomicTurnaroundStages: month x interval
- Required tables: GenomicTurnaroundStages
- Required columns: GenomicTurnaroundStages.Period, GenomicTurnaroundStages.Stage, GenomicTurnaroundStages.NSamples, GenomicTurnaroundStages.MedianDays, GenomicTurnaroundStages.P90Days
- Required SORMAS fields: DateSampleCollected, DateSentToLaboratory, DateReceivedInTheLaboratory, PathogenTestDateResultReleased
- Minimum n: k samples per month and interval.
- Method: Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit.
- Assumptions: Dates are correct and in one time zone; a missing date is missing at random.
- Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.
- Disclosure rules: Statistics only for at least k samples; no individual date or interval is shown.
- Recommended visual: box by month
- QA checks: No negative intervals; intervals above 365 days dropped and counted. | Recent months flagged as right-truncated.
- Pitfalls: Do not compare months without noting right truncation. | A median hides a long tail: show P90.
- Cookbook: `time_end_to_end_side_by_side` (sql/ansi/analytics/time_end_to_end_side_by_side.sql, sql/tsql/analytics/time_end_to_end_side_by_side.sql) in docs/davt/03_analytics_cookbook.md#time_end_to_end_side_by_side
- Needs: SORMAS sample dates joined to the sequenced sample by EpidNumber or CaseId.

### life-throughput - Samples sequenced over time

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: monthly; since schema 1.0.0
- Question: How many samples were sequenced each month?
- Definition: Count of sequenced samples by collection month and place.
- Grain: GenomicSequencingByPeriodPlace: month x place; GenomicSampleFunnel: month x stage
- Required tables: GenomicSequencingByPeriodPlace, GenomicSampleFunnel
- Required columns: GenomicSequencingByPeriodPlace.Period, GenomicSequencingByPeriodPlace.Place, GenomicSequencingByPeriodPlace.NSequenced, GenomicSequencingByPeriodPlace.NPassQc, GenomicSequencingByPeriodPlace.CasesReported, GenomicSampleFunnel.Period, GenomicSampleFunnel.Stage, GenomicSampleFunnel.NSamples
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: bars by month
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `funnel_by_month` (sql/ansi/analytics/funnel_by_month.sql, sql/tsql/analytics/funnel_by_month.sql) in docs/davt/03_analytics_cookbook.md#funnel_by_month

### life-inflight - Samples currently in flight

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: Which samples are still in progress?
- Definition: Samples received but not yet sequenced.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: not applicable
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: GenoSuv sees finished runs only; in-flight tracking needs a laboratory information system that nobody feeds into GenoSuv.

### qc-gates - Pass and fail counts per QC gate

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How many genomes pass each quality gate?
- Definition: Counts of PASS / PARTIAL / FAIL per segment.
- Grain: GenomicSegmentSummary: run x segment; GenomicQcFailureReasons: run x reason
- Required tables: GenomicSegmentSummary, GenomicQcFailureReasons
- Required columns: GenomicSegmentSummary.Segment, GenomicSegmentSummary.NGenomes, GenomicSegmentSummary.NPass, GenomicSegmentSummary.NPartial, GenomicSegmentSummary.NFail, GenomicSegmentSummary.MedianCompleteness, GenomicQcFailureReasons.Reason, GenomicQcFailureReasons.NSamples
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: stacked bars per segment
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `segment_quality` (sql/ansi/analytics/segment_quality.sql, sql/tsql/analytics/segment_quality.sql) in docs/davt/03_analytics_cookbook.md#segment_quality

### qc-failure-reasons - Why samples did not give a genome

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Why do samples fail?
- Definition: Count of sequenced samples without a passing genome by reason.
- Grain: GenomicQcFailureReasons: run x reason
- Required tables: GenomicQcFailureReasons
- Required columns: GenomicQcFailureReasons.Reason, GenomicQcFailureReasons.NSamples
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: horizontal bars
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `qc_failure_reasons` (sql/ansi/analytics/qc_failure_reasons.sql, sql/tsql/analytics/qc_failure_reasons.sql) in docs/davt/03_analytics_cookbook.md#qc_failure_reasons

### qc-failed-log - Failed sample log

- Status: **available**; tier: restricted; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which samples failed and why (for the laboratory)?
- Definition: Case-level list of non-passing samples with status.
- Grain: GenomicCaseResults: one row per sequenced sample
- Required tables: GenomicCaseResults
- Required columns: GenomicCaseResults.CaseKey, GenomicCaseResults.CaseKeyKind, GenomicCaseResults.Joinable, GenomicCaseResults.GenomeStatus, GenomicCaseResults.CompletenessS, GenomicCaseResults.CompletenessL, GenomicCaseResults.CompletenessPrimary, GenomicCaseResults.Lineage, GenomicCaseResults.RefGroup, GenomicCaseResults.NextcladeClade, GenomicCaseResults.ClusterLabel, GenomicCaseResults.GpcVariants, GenomicCaseResults.CollectionMonth
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: table (restricted)
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `qc_failed_log` (sql/ansi/analytics/qc_failed_log.sql, sql/tsql/analytics/qc_failed_log.sql) in docs/davt/03_analytics_cookbook.md#qc_failed_log

### ns-build-freshness - Nextstrain build freshness over time

- Status: **needs_input**; tier: internal; family: ops; owner: Data engineer; refresh: per run
- Question: How old is the phylogenetic build?
- Definition: Time since the last build.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: timeline
- QA checks: Run files present.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: GenoSuv writes an Auspice file (18_auspice) but does not run or track Nextstrain builds; a build log would have to be supplied.

### ns-auspice-export - Auspice export produced for this run

- Status: **available**; tier: internal; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Was an Auspice export made for this run?
- Definition: Presence of 18_auspice output.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: badge
- QA checks: Run files present.
- Cookbook: `internal_auspice_export` (sql/ansi/analytics/internal_auspice_export.sql, sql/tsql/analytics/internal_auspice_export.sql) in docs/davt/03_analytics_cookbook.md#internal_auspice_export

### payload-freshness - Data export history (when each payload was built, what it replaced)

- Status: **available**; tier: internal; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: When was the data last refreshed and what did it replace?
- Definition: CHANGELOG rows: GeneratedAt, BatchId, Supersedes.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: timeline
- QA checks: Run files present.
- Cookbook: `payload_freshness` (sql/ansi/analytics/payload_freshness.sql, sql/tsql/analytics/payload_freshness.sql) in docs/davt/03_analytics_cookbook.md#payload_freshness

### sormas-schema-map - Schema integration map: genomic fields and SORMAS fields

- Status: **available**; tier: public; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which GenoSuv fields correspond to which SORMAS fields?
- Definition: The join columns in the data dictionary.
- Grain: GenomicCatalog: catalog version x analytic
- Required tables: GenomicCatalog
- Required columns: GenomicCatalog.CatalogVersion, GenomicCatalog.AnalyticId, GenomicCatalog.Title, GenomicCatalog.Domain, GenomicCatalog.Audience, GenomicCatalog.Tier, GenomicCatalog.Status, GenomicCatalog.Needs, GenomicCatalog.FutureSupportNeeds, GenomicCatalog.SormasFields, GenomicCatalog.DavtTables, GenomicCatalog.RefreshCadence, GenomicCatalog.SinceVersion, GenomicCatalog.Family, GenomicCatalog.Question, GenomicCatalog.Definition, GenomicCatalog.Grain, GenomicCatalog.RequiredTables, GenomicCatalog.RequiredColumns, GenomicCatalog.MinimumN, GenomicCatalog.StatisticalMethod, GenomicCatalog.Assumptions, GenomicCatalog.KnownBiases, GenomicCatalog.DisclosureRules, GenomicCatalog.RecommendedVisual, GenomicCatalog.OwnerRole, GenomicCatalog.QaChecks, GenomicCatalog.Pitfalls
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Run files present.
- Cookbook: `sormas_field_map` (sql/ansi/analytics/sormas_field_map.sql, sql/tsql/analytics/sormas_field_map.sql) in docs/davt/03_analytics_cookbook.md#sormas_field_map

### sormas-field-coverage - Coverage of genomic fields in the sample table

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How complete are the fields we hold?
- Definition: Share of sequenced records with a value per field.
- Grain: GenomicMetadataCompleteness: run x field
- Required tables: GenomicMetadataCompleteness
- Required columns: GenomicMetadataCompleteness.Field, GenomicMetadataCompleteness.NRecords, GenomicMetadataCompleteness.ShareFilled
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: bar per field
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `metadata_completeness` (sql/ansi/analytics/metadata_completeness.sql, sql/tsql/analytics/metadata_completeness.sql) in docs/davt/03_analytics_cookbook.md#metadata_completeness

### sormas-lineage-latency - Time from genome result to lineage appearing in SORMAS

- Status: **needs_input**; tier: internal; family: ops; owner: Data engineer; refresh: per run
- Question: How fast does a lineage reach the SORMAS record?
- Definition: Time between genome result and the lineage appearing in SORMAS.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: VirusStrain, LabChangedAt
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: box
- QA checks: Run files present.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: GenoSuv does not write back to SORMAS; the latency can only be measured once a write-back (for example into VirusStrain) exists and its timestamps are logged.

### sormas-field-mapping - Sample field-mapping detail (sample table to SORMAS)

- Status: **available**; tier: internal; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How do sample-table columns map to SORMAS fields?
- Definition: Documented mapping table.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: table
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `internal_field_mapping` (sql/ansi/analytics/internal_field_mapping.sql, sql/tsql/analytics/internal_field_mapping.sql) in docs/davt/03_analytics_cookbook.md#internal_field_mapping

### dep-status - Deposition status in ENA, GenBank, Pathoplexus

- Status: **needs_input**; tier: internal; family: governance; owner: Privacy officer; refresh: per run
- Question: Which sequences are deposited where?
- Definition: Status per repository from a user-kept accession file.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: GenoSuv builds submission packages but does not upload; accession numbers returned by a repository must be recorded in a file for status to be shown. Pathoplexus has no Lassa organism (checked 2026-11-13).

### dep-accession-latency - Time from package to accession

- Status: **needs_input**; tier: internal; family: governance; owner: Privacy officer; refresh: per run
- Question: How long from package to accession?
- Definition: Accession date minus package date.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: box
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Accession dates recorded by the user.

### dep-ethics - Ethics and access-and-benefit-sharing status

- Status: **needs_input**; tier: internal; family: governance; owner: Privacy officer; refresh: per run
- Question: Is each sequence covered by ethics and ABS approval?
- Definition: Register lookup per sequence.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Only the consent statement (confirm_release) is recorded; ethics approvals and ABS agreements need a register.

### dep-detail - Deposit detail per sequence

- Status: **needs_input**; tier: restricted; family: governance; owner: Privacy officer; refresh: per run
- Question: What is the status of each deposit?
- Definition: Case-level deposition table.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: table (restricted)
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: As for deposition status; the submission package's validation report lists what was blocked.

### ops-ccp - Critical control point status

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: Are critical control points in order?
- Definition: Monitoring status.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: traffic lights
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: An operations monitoring system; not part of the genomic outputs.

### ops-alerts - Alert log, last 30 days

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: What alerts fired recently?
- Definition: Alert log.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: table
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Alert history from a monitoring system; GenoSuv writes run logs, not alerts.

### ops-dhis2 - DHIS2 reporting status

- Status: **needs_input**; tier: internal; family: governance; owner: Privacy officer; refresh: per run
- Question: Did DHIS2 receive the report?
- Definition: Confirmation from DHIS2.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: badge
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: GenoSuv writes DHIS2 line-list files (13_exports) but does not receive confirmation from DHIS2.

### ops-backup - Backup and archive status

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: Are backups current?
- Definition: Backup timestamps.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: badge
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Storage operations; not part of the genomic outputs. Payload archives are hash-checked (MANIFEST.json).

### dec-top8 - Top decisions this week

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: What are this week's decisions?
- Definition: Editorial list.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: A decision list is a human judgement; GenoSuv supplies the evidence panels, not the recommendations.

### dec-coverage - Surveillance coverage across domains

- Status: **available**; tier: public; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How much of the surveillance map is covered?
- Definition: Catalog counts by status and domain.
- Grain: GenomicCatalog: catalog version x analytic
- Required tables: GenomicCatalog
- Required columns: GenomicCatalog.CatalogVersion, GenomicCatalog.AnalyticId, GenomicCatalog.Title, GenomicCatalog.Domain, GenomicCatalog.Audience, GenomicCatalog.Tier, GenomicCatalog.Status, GenomicCatalog.Needs, GenomicCatalog.FutureSupportNeeds, GenomicCatalog.SormasFields, GenomicCatalog.DavtTables, GenomicCatalog.RefreshCadence, GenomicCatalog.SinceVersion, GenomicCatalog.Family, GenomicCatalog.Question, GenomicCatalog.Definition, GenomicCatalog.Grain, GenomicCatalog.RequiredTables, GenomicCatalog.RequiredColumns, GenomicCatalog.MinimumN, GenomicCatalog.StatisticalMethod, GenomicCatalog.Assumptions, GenomicCatalog.KnownBiases, GenomicCatalog.DisclosureRules, GenomicCatalog.RecommendedVisual, GenomicCatalog.OwnerRole, GenomicCatalog.QaChecks, GenomicCatalog.Pitfalls
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: stacked bar
- QA checks: Run files present.
- Cookbook: `catalog_status` (sql/ansi/analytics/catalog_status.sql, sql/tsql/analytics/catalog_status.sql) in docs/davt/03_analytics_cookbook.md#catalog_status

### dec-changes - What changed since the last payload

- Status: **available**; tier: internal; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: What changed since the last payload?
- Definition: Row-level difference between two payloads of the same run.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: table of changes
- QA checks: Run files present.
- Cookbook: `payload_changes` (sql/ansi/analytics/payload_changes.sql, sql/tsql/analytics/payload_changes.sql) in docs/davt/03_analytics_cookbook.md#payload_changes

### dec-gap-closure - Gap closure status

- Status: **available**; tier: internal; family: ops; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which analytic gaps are closing?
- Definition: Catalog status over versions.
- Grain: GenomicCatalog: catalog version x analytic
- Required tables: GenomicCatalog
- Required columns: GenomicCatalog.CatalogVersion, GenomicCatalog.AnalyticId, GenomicCatalog.Title, GenomicCatalog.Domain, GenomicCatalog.Audience, GenomicCatalog.Tier, GenomicCatalog.Status, GenomicCatalog.Needs, GenomicCatalog.FutureSupportNeeds, GenomicCatalog.SormasFields, GenomicCatalog.DavtTables, GenomicCatalog.RefreshCadence, GenomicCatalog.SinceVersion, GenomicCatalog.Family, GenomicCatalog.Question, GenomicCatalog.Definition, GenomicCatalog.Grain, GenomicCatalog.RequiredTables, GenomicCatalog.RequiredColumns, GenomicCatalog.MinimumN, GenomicCatalog.StatisticalMethod, GenomicCatalog.Assumptions, GenomicCatalog.KnownBiases, GenomicCatalog.DisclosureRules, GenomicCatalog.RecommendedVisual, GenomicCatalog.OwnerRole, GenomicCatalog.QaChecks, GenomicCatalog.Pitfalls
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Operational counts, durations and statuses from run files.
- Assumptions: Run files are complete.
- Known biases: Describes the pipeline, not the epidemic.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Run files present.
- Cookbook: `catalog_status` (sql/ansi/analytics/catalog_status.sql, sql/tsql/analytics/catalog_status.sql) in docs/davt/03_analytics_cookbook.md#catalog_status

### tx-network - Transmission network: genomic distance with contact-tracing links

- Status: **future_support**; tier: restricted; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: Do genomically close cases have recorded contact links?
- Definition: Pairs within a SNP threshold and whether a contact link exists.
- Grain: GenomicContactLinkConcordance: genome pair (reserved)
- Required tables: GenomicContactLinkConcordance
- Required columns: GenomicContactLinkConcordance.PairKeyA, GenomicContactLinkConcordance.PairKeyB, GenomicContactLinkConcordance.PairKeyKind, GenomicContactLinkConcordance.Segment, GenomicContactLinkConcordance.SnpDistance, GenomicContactLinkConcordance.DaysApart, GenomicContactLinkConcordance.ContactLinked, GenomicContactLinkConcordance.ContactCategory
- Required SORMAS fields: EpidNumber, CaseId
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: network (restricted)
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Contact tracing data are being added to SORMAS.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus

### tx-concordance - Cluster concordance: genomic clusters against recorded contact links

- Status: **future_support**; tier: public; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: How often do genomic clusters agree with recorded contacts?
- Definition: Counts of pairs: close and linked, close not linked, linked not close, neither.
- Grain: GenomicClusterConcordanceSummary: segment x SNP threshold x stratum (reserved)
- Required tables: GenomicClusterConcordanceSummary
- Required columns: GenomicClusterConcordanceSummary.Segment, GenomicClusterConcordanceSummary.SnpThreshold, GenomicClusterConcordanceSummary.Stratum, GenomicClusterConcordanceSummary.NPairs
- Required SORMAS fields: none
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: 2x2 table
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Contact tracing data are being added to SORMAS.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus

### tx-snp-distribution - Pairwise SNP distance distribution

- Status: **available**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: How far apart are genomes within and between places?
- Definition: Binned pairwise SNP distances per segment and scope.
- Grain: GenomicSnpDistanceDistribution: segment x scope x distance bin
- Required tables: GenomicSnpDistanceDistribution
- Required columns: GenomicSnpDistanceDistribution.Segment, GenomicSnpDistanceDistribution.Scope, GenomicSnpDistanceDistribution.BinLabel, GenomicSnpDistanceDistribution.BinLow, GenomicSnpDistanceDistribution.BinHigh, GenomicSnpDistanceDistribution.NPairs
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: histogram
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: `snp_distance_distribution` (sql/ansi/analytics/snp_distance_distribution.sql, sql/tsql/analytics/snp_distance_distribution.sql) in docs/davt/03_analytics_cookbook.md#snp_distance_distribution

### tx-clusters - Cluster sizes (no membership)

- Status: **available**; tier: public; family: contact; owner: Surveillance epidemiologist; refresh: per run; since schema 1.0.0
- Question: How big are genomic clusters?
- Definition: Genomes and clusters per size band.
- Grain: GenomicClusterSummary: segment x cluster size band
- Required tables: GenomicClusterSummary
- Required columns: GenomicClusterSummary.Segment, GenomicClusterSummary.SizeBand, GenomicClusterSummary.NGenomes, GenomicClusterSummary.NClusters
- Required SORMAS fields: none
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: bars by size band
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: `cluster_sizes` (sql/ansi/analytics/cluster_sizes.sql, sql/tsql/analytics/cluster_sizes.sql) in docs/davt/03_analytics_cookbook.md#cluster_sizes

### tx-pairs - Candidate transmission pairs

- Status: **future_support**; tier: restricted; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: Which pairs are candidate transmission pairs?
- Definition: Pairs within a SNP threshold and a plausible time gap, with contact link where known.
- Grain: GenomicContactLinkConcordance: genome pair (reserved)
- Required tables: GenomicContactLinkConcordance
- Required columns: GenomicContactLinkConcordance.PairKeyA, GenomicContactLinkConcordance.PairKeyB, GenomicContactLinkConcordance.PairKeyKind, GenomicContactLinkConcordance.Segment, GenomicContactLinkConcordance.SnpDistance, GenomicContactLinkConcordance.DaysApart, GenomicContactLinkConcordance.ContactLinked, GenomicContactLinkConcordance.ContactCategory
- Required SORMAS fields: DateOfOnset, ResponsibleDistrict
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: table (restricted)
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Contact tracing data are being added to SORMAS.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus

### tx-serial-interval - Serial interval estimated from linked contact pairs

- Status: **future_support**; tier: restricted; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: What is the serial interval among linked cases?
- Definition: Distribution of onset-to-onset days for contact-linked pairs.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: DateOfOnset
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: histogram
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Contact tracing data are being added to SORMAS.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus

### tx-trees - Transmission trees (TransPhylo, outbreaker2)

- Status: **needs_input**; tier: restricted; family: phylo; owner: Genomic epidemiologist; refresh: per run
- Question: Who could have infected whom?
- Definition: TransPhylo or outbreaker2 links with support (hypothesis only).
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: At least 4 sampled genomes per tree; k per place.
- Method: Parsimony or Bayesian reconstruction on the tree; permutation tests; see the module's caveats.
- Assumptions: The tree is well supported and the sampled places reflect the lineages' places.
- Known biases: Sampling bias distorts ancestral locations; places with more sequences look like sources.
- Disclosure rules: Places below k pooled; no case-level paths.
- Recommended visual: network (restricted)
- QA checks: Pooled places listed; tree support reported.
- Pitfalls: Do not read place transitions as the direction of spread.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Switch on --run_transmission with a dated tree; hypothesis-generating only (Lassa is mostly rodent-to-human). Contact data would let the result be checked against recorded links.

### tx-lga-timeline - Introduction timeline by place

- Status: **needs_input**; tier: public; family: phylo; owner: Genomic epidemiologist; refresh: per run
- Question: When did lineages enter each place?
- Definition: Dated introductions by place from a discrete-trait analysis.
- Grain: GenomicPhylogeographyTransitions: segment x from-place x to-place; GenomicTmrcaSkygrid: segment x kind x time point
- Required tables: GenomicPhylogeographyTransitions, GenomicTmrcaSkygrid
- Required columns: GenomicPhylogeographyTransitions.Segment, GenomicPhylogeographyTransitions.FromPlace, GenomicPhylogeographyTransitions.ToPlace, GenomicPhylogeographyTransitions.ExpectedChanges, GenomicTmrcaSkygrid.Segment, GenomicTmrcaSkygrid.Kind, GenomicTmrcaSkygrid.TimePoint, GenomicTmrcaSkygrid.Estimate, GenomicTmrcaSkygrid.Lo95, GenomicTmrcaSkygrid.Hi95, GenomicTmrcaSkygrid.Ess, GenomicTmrcaSkygrid.Converged
- Required SORMAS fields: none
- Minimum n: At least 4 sampled genomes per tree; k per place.
- Method: Parsimony or Bayesian reconstruction on the tree; permutation tests; see the module's caveats.
- Assumptions: The tree is well supported and the sampled places reflect the lineages' places.
- Known biases: Sampling bias distorts ancestral locations; places with more sequences look like sources.
- Disclosure rules: Places below k pooled; no case-level paths.
- Recommended visual: timeline by place
- QA checks: Pooled places listed; tree support reported.
- Pitfalls: Do not read place transitions as the direction of spread.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: BEAST discrete-trait run (--run_beast with a place trait) for dated introductions; the parsimony transitions are available now.

### tx-migration - Migration routes between places

- Status: **available**; tier: public; family: phylo; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Between which places do lineages link?
- Definition: Expected place changes on the tree.
- Grain: GenomicPhylogeographyTransitions: segment x from-place x to-place
- Required tables: GenomicPhylogeographyTransitions
- Required columns: GenomicPhylogeographyTransitions.Segment, GenomicPhylogeographyTransitions.FromPlace, GenomicPhylogeographyTransitions.ToPlace, GenomicPhylogeographyTransitions.ExpectedChanges
- Required SORMAS fields: none
- Minimum n: At least 4 sampled genomes per tree; k per place.
- Method: Parsimony or Bayesian reconstruction on the tree; permutation tests; see the module's caveats.
- Assumptions: The tree is well supported and the sampled places reflect the lineages' places.
- Known biases: Sampling bias distorts ancestral locations; places with more sequences look like sources.
- Disclosure rules: Places below k pooled; no case-level paths.
- Recommended visual: matrix
- QA checks: Pooled places listed; tree support reported.
- Pitfalls: Do not read place transitions as the direction of spread.
- Cookbook: `migration_top_routes` (sql/ansi/analytics/migration_top_routes.sql, sql/tsql/analytics/migration_top_routes.sql) in docs/davt/03_analytics_cookbook.md#migration_top_routes

### tx-route-bf - Route support (Bayes factors)

- Status: **needs_input**; tier: public; family: phylo; owner: Genomic epidemiologist; refresh: per run
- Question: Which links between places have support?
- Definition: Bayes factor for a non-zero rate under BSSVS.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: At least 4 sampled genomes per tree; k per place.
- Method: Parsimony or Bayesian reconstruction on the tree; permutation tests; see the module's caveats.
- Assumptions: The tree is well supported and the sampled places reflect the lineages' places.
- Known biases: Sampling bias distorts ancestral locations; places with more sequences look like sources.
- Disclosure rules: Places below k pooled; no case-level paths.
- Recommended visual: ranked bars
- QA checks: Pooled places listed; tree support reported.
- Pitfalls: Do not read place transitions as the direction of spread.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: BEAST discrete-trait run with BSSVS (--run_beast, trait setting).

### tx-first-detection - First detection against inferred introduction by place

- Status: **needs_input**; tier: public; family: phylo; owner: Genomic epidemiologist; refresh: per run
- Question: When was each lineage first seen and when did it probably arrive?
- Definition: First sequenced month against inferred introduction date.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: At least 4 sampled genomes per tree; k per place.
- Method: Parsimony or Bayesian reconstruction on the tree; permutation tests; see the module's caveats.
- Assumptions: The tree is well supported and the sampled places reflect the lineages' places.
- Known biases: Sampling bias distorts ancestral locations; places with more sequences look like sources.
- Disclosure rules: Places below k pooled; no case-level paths.
- Recommended visual: dumbbell
- QA checks: Pooled places listed; tree support reported.
- Pitfalls: Do not read place transitions as the direction of spread.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: BEAST discrete-trait dating plus the first sequenced collection month (available).

### spread-cases-lineage - Sequenced cases over time by lineage

- Status: **available**; tier: public; family: composition; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: How does the sequenced lineage mix change over time?
- Definition: Genomes by month and label.
- Grain: GenomicLineageByPeriod: month x place x label; GenomicLineageByWeekPlace: ISO week x place x label
- Required tables: GenomicLineageByPeriod, GenomicLineageByWeekPlace
- Required columns: GenomicLineageByPeriod.Period, GenomicLineageByPeriod.Place, GenomicLineageByPeriod.Label, GenomicLineageByPeriod.NGenomes, GenomicLineageByWeekPlace.IsoWeek, GenomicLineageByWeekPlace.WeekStart, GenomicLineageByWeekPlace.Place, GenomicLineageByWeekPlace.Label, GenomicLineageByWeekPlace.NGenomes
- Required SORMAS fields: none
- Minimum n: k per cell; a proportion needs at least 20 genomes before an interval is shown.
- Method: Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling.
- Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run.
- Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.
- Disclosure rules: k-anonymity: cells below k pooled or withheld; Place and Label pooled as 'Other'; never a small number.
- Recommended visual: stacked area
- QA checks: Sum of shown labels per month equals sequenced samples with a label, or the remainder is 0 or >= k (GenomicDataQualityChecks). | LabelIsLineage is constant within a payload.
- Pitfalls: Do not read a share among sequenced samples as a share of all cases. | Do not call a reference group a lineage (check LabelIsLineage).
- Cookbook: `lineage_by_month` (sql/ansi/analytics/lineage_by_month.sql, sql/tsql/analytics/lineage_by_month.sql) in docs/davt/03_analytics_cookbook.md#lineage_by_month

### spread-share-of-cases - Share of reported cases that were sequenced, by place and month

- Status: **needs_sormas**; tier: public; family: coverage; owner: Surveillance epidemiologist; refresh: per run
- Question: What share of reported cases are sequenced?
- Definition: Sequenced / reported cases by month and place.
- Grain: GenomicSequencingByPeriodPlace: month x place
- Required tables: GenomicSequencingByPeriodPlace
- Required columns: GenomicSequencingByPeriodPlace.Period, GenomicSequencingByPeriodPlace.Place, GenomicSequencingByPeriodPlace.NSequenced, GenomicSequencingByPeriodPlace.NPassQc, GenomicSequencingByPeriodPlace.CasesReported
- Required SORMAS fields: CaseId, DateOfReport, ResponsibleRegion, ResponsibleDistrict, Disease, CaseClassification, IsDeleted
- Minimum n: At least k sequenced and k reported cases per stratum.
- Method: Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness.
- Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period.
- Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.
- Disclosure rules: Counts and ratios below k are withheld; coverage by small strata is pooled.
- Recommended visual: line by place
- QA checks: Sequenced <= reported for every stratum. | Join rate of sequenced samples to SORMAS cases reported alongside.
- Pitfalls: Recent months look under-covered because cases are reported late. | Coverage differences by place may be laboratory access, not epidemiology.
- Cookbook: `coverage_share_of_cases` (sql/ansi/analytics/coverage_share_of_cases.sql, sql/tsql/analytics/coverage_share_of_cases.sql) in docs/davt/03_analytics_cookbook.md#coverage_share_of_cases
- Needs: Reported case counts from SORMAS for CasesReported.

### rt-sequenced - Reproduction number from sequenced samples

- Status: **available**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run; since schema 1.0.0
- Question: Is transmission growing among sequenced samples?
- Definition: Rt on sequenced-sample onsets.
- Grain: GenomicRtEstimates: place x window end x basis
- Required tables: GenomicRtEstimates
- Required columns: GenomicRtEstimates.Place, GenomicRtEstimates.WindowEnd, GenomicRtEstimates.Rt, GenomicRtEstimates.RtLo95, GenomicRtEstimates.RtHi95, GenomicRtEstimates.Basis, GenomicRtEstimates.Provisional
- Required SORMAS fields: none
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: line with band
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `rt_latest` (sql/ansi/analytics/rt_latest.sql, sql/tsql/analytics/rt_latest.sql) in docs/davt/03_analytics_cookbook.md#rt_latest

### rt-incidence - Reproduction number from reported incidence

- Status: **needs_sormas**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: Is incidence growing or shrinking?
- Definition: Rt on SORMAS case counts.
- Grain: GenomicRtEstimates: place x window end x basis
- Required tables: GenomicRtEstimates
- Required columns: GenomicRtEstimates.Place, GenomicRtEstimates.WindowEnd, GenomicRtEstimates.Rt, GenomicRtEstimates.RtLo95, GenomicRtEstimates.RtHi95, GenomicRtEstimates.Basis, GenomicRtEstimates.Provisional
- Required SORMAS fields: DateOfOnset, DateOfReport, ResponsibleRegion, CaseClassification, IsDeleted
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: line with band
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `incidence_series` (sql/ansi/analytics/incidence_series.sql, sql/tsql/analytics/incidence_series.sql) in docs/davt/03_analytics_cookbook.md#incidence_series
- Needs: Case counts by onset date from SORMAS supplied as the case_counts file (--case_counts).

### rt-by-lineage - Reproduction number by lineage

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: Which lineage transmits faster?
- Definition: Rt per lineage.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Lineage-specific Rt needs lineage on most cases; only sequenced samples carry it, so the result would describe sampling. Not offered.

### phase-by-lga - Epidemic phase indicator by place

- Status: **needs_sormas**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: Which places are in growth, plateau or decline?
- Definition: Phase from Rt and recent counts per place.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: DateOfOnset, ResponsibleDistrict, CaseClassification
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: tile map
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `phase_by_place` (sql/ansi/analytics/phase_by_place.sql, sql/tsql/analytics/phase_by_place.sql) in docs/davt/03_analytics_cookbook.md#phase_by_place
- Needs: Incidence by place from SORMAS (case_counts).

### rt-table - Reproduction number table with interpretation

- Status: **available**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run; since schema 1.0.0
- Question: What are the Rt values and their ranges?
- Definition: Rt median and 95% interval per window.
- Grain: GenomicRtEstimates: place x window end x basis
- Required tables: GenomicRtEstimates
- Required columns: GenomicRtEstimates.Place, GenomicRtEstimates.WindowEnd, GenomicRtEstimates.Rt, GenomicRtEstimates.RtLo95, GenomicRtEstimates.RtHi95, GenomicRtEstimates.Basis, GenomicRtEstimates.Provisional
- Required SORMAS fields: none
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: table
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `rt_latest` (sql/ansi/analytics/rt_latest.sql, sql/tsql/analytics/rt_latest.sql) in docs/davt/03_analytics_cookbook.md#rt_latest

### turnover-frequency - Lineage frequency over time

- Status: **available**; tier: public; family: composition; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: How does each lineage's share change?
- Definition: Share of genomes by label and month.
- Grain: GenomicLineageByPeriod: month x place x label
- Required tables: GenomicLineageByPeriod
- Required columns: GenomicLineageByPeriod.Period, GenomicLineageByPeriod.Place, GenomicLineageByPeriod.Label, GenomicLineageByPeriod.NGenomes
- Required SORMAS fields: none
- Minimum n: k per cell; a proportion needs at least 20 genomes before an interval is shown.
- Method: Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling.
- Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run.
- Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.
- Disclosure rules: k-anonymity: cells below k pooled or withheld; Place and Label pooled as 'Other'; never a small number.
- Recommended visual: lines
- QA checks: Sum of shown labels per month equals sequenced samples with a label, or the remainder is 0 or >= k (GenomicDataQualityChecks). | LabelIsLineage is constant within a payload.
- Pitfalls: Do not read a share among sequenced samples as a share of all cases. | Do not call a reference group a lineage (check LabelIsLineage).
- Cookbook: `lineage_by_month` (sql/ansi/analytics/lineage_by_month.sql, sql/tsql/analytics/lineage_by_month.sql) in docs/davt/03_analytics_cookbook.md#lineage_by_month

### turnover-growth - Growth rate per lineage

- Status: **available**; tier: public; family: composition; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Which lineages are growing?
- Definition: Logistic growth of the share, per year, with interval.
- Grain: GenomicGrowthRates: label x method
- Required tables: GenomicGrowthRates
- Required columns: GenomicGrowthRates.Label, GenomicGrowthRates.Method, GenomicGrowthRates.GrowthRatePerYear, GenomicGrowthRates.Lo95, GenomicGrowthRates.Hi95, GenomicGrowthRates.NGenomes, GenomicGrowthRates.NPeriods, GenomicGrowthRates.MinN
- Required SORMAS fields: none
- Minimum n: k per cell; a proportion needs at least 20 genomes before an interval is shown.
- Method: Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling.
- Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run.
- Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.
- Disclosure rules: k-anonymity: cells below k pooled or withheld; Place and Label pooled as 'Other'; never a small number.
- Recommended visual: forest of rates
- QA checks: Sum of shown labels per month equals sequenced samples with a label, or the remainder is 0 or >= k (GenomicDataQualityChecks). | LabelIsLineage is constant within a payload.
- Pitfalls: Do not read a share among sequenced samples as a share of all cases. | Do not call a reference group a lineage (check LabelIsLineage).
- Cookbook: `lineage_growth` (sql/ansi/analytics/lineage_growth.sql, sql/tsql/analytics/lineage_growth.sql) in docs/davt/03_analytics_cookbook.md#lineage_growth

### turnover-verdict - Turnover verdict

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: Has one lineage replaced another?
- Definition: A judgement.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: A verdict is a judgement; rates with intervals are shown instead.

### ews-aberration - Genomic aberration signal

- Status: **available**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run; since schema 1.0.0
- Question: Is anything unusual in the genomic data?
- Definition: Weeks flagged by the weekly limits.
- Grain: GenomicEarlyWarningSignals: flagged week x place x method
- Required tables: GenomicEarlyWarningSignals
- Required columns: GenomicEarlyWarningSignals.Place, GenomicEarlyWarningSignals.WeekStart, GenomicEarlyWarningSignals.Method, GenomicEarlyWarningSignals.Observed, GenomicEarlyWarningSignals.UpperLimit, GenomicEarlyWarningSignals.Signal
- Required SORMAS fields: none
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: marks on a series
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `ews_signals` (sql/ansi/analytics/ews_signals.sql, sql/tsql/analytics/ews_signals.sql) in docs/davt/03_analytics_cookbook.md#ews_signals

### ews-active - Active early-warning events

- Status: **available**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run; since schema 1.0.0
- Question: Which signals are active now?
- Definition: Flagged weeks in the last N weeks.
- Grain: GenomicEarlyWarningSignals: flagged week x place x method
- Required tables: GenomicEarlyWarningSignals
- Required columns: GenomicEarlyWarningSignals.Place, GenomicEarlyWarningSignals.WeekStart, GenomicEarlyWarningSignals.Method, GenomicEarlyWarningSignals.Observed, GenomicEarlyWarningSignals.UpperLimit, GenomicEarlyWarningSignals.Signal
- Required SORMAS fields: none
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: list
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `ews_signals` (sql/ansi/analytics/ews_signals.sql, sql/tsql/analytics/ews_signals.sql) in docs/davt/03_analytics_cookbook.md#ews_signals

### ews-lead-time - Lead time of genomic against epidemiological detection

- Status: **needs_sormas**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: Did genomics warn earlier than reports?
- Definition: Genomic signal date minus first report date.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: DateOfReport, DateOfOnset
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: dumbbell
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `ews_lead_time` (sql/ansi/analytics/ews_lead_time.sql, sql/tsql/analytics/ews_lead_time.sql) in docs/davt/03_analytics_cookbook.md#ews_lead_time
- Needs: SORMAS report dates and at least several payloads over time.

### ews-history - Signal history

- Status: **available**; tier: internal; family: epi-model; owner: Biostatistician; refresh: per run; since schema 1.0.0
- Question: What signals fired before?
- Definition: Flagged weeks across payloads.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: timeline
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `ews_signals` (sql/ansi/analytics/ews_signals.sql, sql/tsql/analytics/ews_signals.sql) in docs/davt/03_analytics_cookbook.md#ews_signals

### equity-vaccination - Vaccination coverage by place

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: Is vaccination coverage uneven?
- Definition: Vaccinated share by place.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: VaccinationStatus
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: There is no licensed Lassa vaccine to record; the SORMAS immunisation table holds other diseases' vaccines.

### equity-age - Age distribution of sequenced cases

- Status: **available**; tier: public; family: coverage; owner: Surveillance epidemiologist; refresh: per run; since schema 1.0.0
- Question: Who is being sequenced by age and sex?
- Definition: Sequenced samples by age band and sex.
- Grain: GenomicSequencedDemographics: age band x sex; GenomicAgeSexBandByLineage: age band x sex x label
- Required tables: GenomicSequencedDemographics, GenomicAgeSexBandByLineage
- Required columns: GenomicSequencedDemographics.AgeBand, GenomicSequencedDemographics.Sex, GenomicSequencedDemographics.NSequenced, GenomicAgeSexBandByLineage.AgeBand, GenomicAgeSexBandByLineage.Sex, GenomicAgeSexBandByLineage.Label, GenomicAgeSexBandByLineage.NGenomes
- Required SORMAS fields: none
- Minimum n: At least k sequenced and k reported cases per stratum.
- Method: Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness.
- Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period.
- Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.
- Disclosure rules: Counts and ratios below k are withheld; coverage by small strata is pooled.
- Recommended visual: population-pyramid style bars
- QA checks: Sequenced <= reported for every stratum. | Join rate of sequenced samples to SORMAS cases reported alongside.
- Pitfalls: Recent months look under-covered because cases are reported late. | Coverage differences by place may be laboratory access, not epidemiology.
- Cookbook: `demographics_age_sex` (sql/ansi/analytics/demographics_age_sex.sql, sql/tsql/analytics/demographics_age_sex.sql) in docs/davt/03_analytics_cookbook.md#demographics_age_sex

### equity-sequencing - Sequencing equity: sequenced share by place, age and sex

- Status: **needs_sormas**; tier: public; family: coverage; owner: Surveillance epidemiologist; refresh: per run
- Question: Is sequencing equitable across places and ages?
- Definition: Sequenced share per stratum.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: ResponsibleDistrict, Sex, AgeGroup, CaseId
- Minimum n: At least k sequenced and k reported cases per stratum.
- Method: Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness.
- Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period.
- Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.
- Disclosure rules: Counts and ratios below k are withheld; coverage by small strata is pooled.
- Recommended visual: dot plot
- QA checks: Sequenced <= reported for every stratum. | Join rate of sequenced samples to SORMAS cases reported alongside.
- Pitfalls: Recent months look under-covered because cases are reported late. | Coverage differences by place may be laboratory access, not epidemiology.
- Cookbook: `equity_sequencing_place` (sql/ansi/analytics/equity_sequencing_place.sql, sql/tsql/analytics/equity_sequencing_place.sql) in docs/davt/03_analytics_cookbook.md#equity_sequencing_place
- Needs: Reported cases by place, age and sex as denominators.

### lab-performance - Per-laboratory performance

- Status: **needs_sormas**; tier: public; family: lab; owner: Laboratory QA specialist; refresh: per run
- Question: How does each laboratory perform?
- Definition: Positive share, turnaround and genome yield per laboratory.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: LabFacility, Result, SampleDate, ReceivedDate
- Minimum n: k samples per laboratory or oligo.
- Method: Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard).
- Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS.
- Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.
- Disclosure rules: Laboratory results below k withheld; oligo identifiers only, never sequences.
- Recommended visual: small multiples
- QA checks: Laboratory names are matched between GenoSuv and SORMAS LabFacility (DAVT confirms the mapping). | Counts below k are withheld.
- Pitfalls: Do not compare Ct across assays or laboratories. | Laboratories differ in case mix: compare with care.
- Cookbook: `lab_performance` (sql/ansi/analytics/lab_performance.sql, sql/tsql/analytics/lab_performance.sql) in docs/davt/03_analytics_cookbook.md#lab_performance
- Needs: SORMAS test results joined to sequencing outcome by sample.

### lab-turnaround - Turnaround by laboratory

- Status: **needs_sormas**; tier: public; family: lab; owner: Laboratory QA specialist; refresh: per run
- Question: How fast is each laboratory?
- Definition: Median and P90 collection-to-result.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: LabFacility, SampleDate, ReceivedDate, DateSentToLaboratory, DateReceivedInTheLaboratory
- Minimum n: k samples per laboratory or oligo.
- Method: Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard).
- Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS.
- Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.
- Disclosure rules: Laboratory results below k withheld; oligo identifiers only, never sequences.
- Recommended visual: bars
- QA checks: Laboratory names are matched between GenoSuv and SORMAS LabFacility (DAVT confirms the mapping). | Counts below k are withheld.
- Pitfalls: Do not compare Ct across assays or laboratories. | Laboratories differ in case mix: compare with care.
- Cookbook: `lab_turnaround` (sql/ansi/analytics/lab_turnaround.sql, sql/tsql/analytics/lab_turnaround.sql) in docs/davt/03_analytics_cookbook.md#lab_turnaround

### lab-rejection - Sample rejection reasons

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: Why are samples rejected?
- Definition: Rejection reason counts.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: The SORMAS schema given has no rejection reason field (Result and Received only).

### xb-context - Regional phylogenetic context

- Status: **needs_input**; tier: internal; family: composition; owner: Genomic epidemiologist; refresh: per run
- Question: How do our genomes sit among regional sequences?
- Definition: Tree with public sequences labelled by country.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: k per cell; a proportion needs at least 20 genomes before an interval is shown.
- Method: Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling.
- Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run.
- Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.
- Disclosure rules: k-anonymity: cells below k pooled or withheld; Place and Label pooled as 'Other'; never a small number.
- Recommended visual: tree
- QA checks: Sum of shown labels per month equals sequenced samples with a label, or the remainder is 0 or >= k (GenomicDataQualityChecks). | LabelIsLineage is constant within a payload.
- Pitfalls: Do not read a share among sequenced samples as a share of all cases. | Do not call a reference group a lineage (check LabelIsLineage).
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: A reference panel of public sequences labelled by country (fetch-refs can download accessions); other countries' unpublished data are not available.

### xb-importation - Importation candidate cases

- Status: **not_possible**; tier: restricted; family: not-possible; owner: Programme; refresh: per run
- Question: Which cases look imported?
- Definition: Genomes nested in other countries' clades with travel.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: Travelled
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Needs travel destinations and other countries' genomes; SORMAS holds only a yes or no for travel.

### xb-incidence - Regional incidence context

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: What is happening across the border?
- Definition: Neighbouring countries' incidence.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Other countries' case data are not collected here.

### env-wastewater - Wastewater against clinical detections

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: Does wastewater lead clinical detection?
- Definition: Environmental against clinical detection dates.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: No environmental or wastewater sequencing is collected.

### env-coverage - Environmental sampling coverage

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: How well is the environment sampled?
- Definition: Sampling sites and frequency.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: No environmental sampling programme feeds GenoSuv.

### env-leadtime - Environmental lead-time record

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: How early does the environment signal?
- Definition: Lead time record.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: No environmental data.

### qa-accuracy - Lineage-call accuracy over time

- Status: **needs_input**; tier: internal; family: quality; owner: Data engineer; refresh: per run
- Question: Are lineage calls accurate?
- Definition: Agreement with a second caller or reference calls over time.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: line
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: A second lineage caller's results (CLASV) or reference calls to compare with; Nextclade calls alone cannot measure accuracy.

### qa-disagreement - Types of disagreement between lineage tools

- Status: **needs_input**; tier: internal; family: quality; owner: Data engineer; refresh: per run
- Question: How do the tools disagree?
- Definition: Cross-tabulation of calls.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: matrix
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: As above; GenoSuv has the lineage-concordance command when both result sets exist.

### qa-version-history - Nextclade and CLASV version history

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which tool versions made which calls?
- Definition: Versions per payload.
- Grain: GenomicPipelineVersions: run x component
- Required tables: GenomicPipelineVersions
- Required columns: GenomicPipelineVersions.Component, GenomicPipelineVersions.Version, GenomicPipelineVersions.Kind
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: table
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `pipeline_versions` (sql/ansi/analytics/pipeline_versions.sql, sql/tsql/analytics/pipeline_versions.sql) in docs/davt/03_analytics_cookbook.md#pipeline_versions

### ethics-gates - Sequence status across consent, ethics and data-use gates

- Status: **needs_input**; tier: internal; family: governance; owner: Privacy officer; refresh: per run
- Question: Which sequences may be released?
- Definition: Status across consent, ethics and data-use gates.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Only the consent statement is recorded (confirm_release); ethics and data-use decisions need a register.

### ethics-blocked - Sequences blocked from release and why

- Status: **available**; tier: restricted; family: governance; owner: Privacy officer; refresh: per run; since schema 1.0.0
- Question: Which sequences were blocked and why?
- Definition: Validation report of the submission package.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: table (restricted)
- QA checks: Register dated.
- Cookbook: `internal_ethics_blocked` (sql/ansi/analytics/internal_ethics_blocked.sql, sql/tsql/analytics/internal_ethics_blocked.sql) in docs/davt/03_analytics_cookbook.md#internal_ethics_blocked

### ethics-latency - Time from sequence to deposition

- Status: **needs_input**; tier: internal; family: governance; owner: Privacy officer; refresh: per run
- Question: How long from sequence to deposition?
- Definition: Deposition date minus sequence date.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: box
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Deposition dates recorded by the user.

### escape-post-rollout - Escape substitutions detected after rollout

- Status: **not_possible**; tier: public; family: not-possible; owner: Programme; refresh: per run
- Question: Are escape substitutions rising after rollout?
- Definition: Frequency against the pre-rollout baseline.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: There is no vaccine rollout to compare with yet.

### escape-baseline - Pre-rollout baseline of antigen substitution frequency

- Status: **available**; tier: public; family: molecular; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: What is the baseline frequency of antigen changes?
- Definition: Carriers / genomes per variant and quarter.
- Grain: GenomicVariantFrequencyByPeriod: quarter x gene x variant
- Required tables: GenomicVariantFrequencyByPeriod
- Required columns: GenomicVariantFrequencyByPeriod.Period, GenomicVariantFrequencyByPeriod.Gene, GenomicVariantFrequencyByPeriod.Position, GenomicVariantFrequencyByPeriod.RefAa, GenomicVariantFrequencyByPeriod.AltAa, GenomicVariantFrequencyByPeriod.Variant, GenomicVariantFrequencyByPeriod.ProteinNumbering, GenomicVariantFrequencyByPeriod.NGenomes, GenomicVariantFrequencyByPeriod.NCarriers
- Required SORMAS fields: none
- Minimum n: k carriers and k non-carriers per quarter.
- Method: Frequency of amino-acid changes among sequenced genomes by quarter.
- Assumptions: The reference protein numbering is fixed (see ProteinNumbering).
- Known biases: Frequency among sequenced samples is not a population frequency; not a measure of escape.
- Disclosure rules: Variants carried by fewer than k genomes are not listed.
- Recommended visual: heat map
- QA checks: Position numbering matches ProteinNumbering.
- Pitfalls: Frequency is not escape.
- Cookbook: `variant_frequency` (sql/ansi/analytics/variant_frequency.sql, sql/tsql/analytics/variant_frequency.sql) in docs/davt/03_analytics_cookbook.md#variant_frequency

### escape-log - Full log of antigen substitutions

- Status: **available**; tier: public; family: molecular; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Which antigen changes have been seen?
- Definition: Variants carried by at least k genomes.
- Grain: GenomicVariantFrequencyByPeriod: quarter x gene x variant
- Required tables: GenomicVariantFrequencyByPeriod
- Required columns: GenomicVariantFrequencyByPeriod.Period, GenomicVariantFrequencyByPeriod.Gene, GenomicVariantFrequencyByPeriod.Position, GenomicVariantFrequencyByPeriod.RefAa, GenomicVariantFrequencyByPeriod.AltAa, GenomicVariantFrequencyByPeriod.Variant, GenomicVariantFrequencyByPeriod.ProteinNumbering, GenomicVariantFrequencyByPeriod.NGenomes, GenomicVariantFrequencyByPeriod.NCarriers
- Required SORMAS fields: none
- Minimum n: k carriers and k non-carriers per quarter.
- Method: Frequency of amino-acid changes among sequenced genomes by quarter.
- Assumptions: The reference protein numbering is fixed (see ProteinNumbering).
- Known biases: Frequency among sequenced samples is not a population frequency; not a measure of escape.
- Disclosure rules: Variants carried by fewer than k genomes are not listed.
- Recommended visual: table
- QA checks: Position numbering matches ProteinNumbering.
- Pitfalls: Frequency is not escape.
- Cookbook: `variant_frequency` (sql/ansi/analytics/variant_frequency.sql, sql/tsql/analytics/variant_frequency.sql) in docs/davt/03_analytics_cookbook.md#variant_frequency

### wf-cycle - Weekly cycle, refresh cadence, escalation triggers

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: What is the weekly routine?
- Definition: Process document.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: An organisational process, not an analytic; the refresh cadence of each analytic is in this catalog.

### wf-roles - Role to page mapping

- Status: **not_possible**; tier: internal; family: not-possible; owner: Programme; refresh: per run
- Question: Who reads what?
- Definition: Role mapping.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Not applicable: the analytic cannot be computed from the data collected here.
- Assumptions: Not applicable.
- Known biases: Not applicable.
- Disclosure rules: Not applicable.
- Recommended visual: none
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: An organisational decision for DAVT.

### own-run-summary - Run summary

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How did this run go?
- Definition: Counts of samples and genome statuses.
- Grain: GenomicRunSummary: one row per run
- Required tables: GenomicRunSummary
- Required columns: GenomicRunSummary.Pathogen, GenomicRunSummary.NSamples, GenomicRunSummary.NSequenced, GenomicRunSummary.NNotSequenced, GenomicRunSummary.NPass, GenomicRunSummary.NPartial, GenomicRunSummary.NFail, GenomicRunSummary.DepthGate, GenomicRunSummary.DataCutoff
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: KPI tiles
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `run_summary` (sql/ansi/analytics/run_summary.sql, sql/tsql/analytics/run_summary.sql) in docs/davt/03_analytics_cookbook.md#run_summary

### own-segment-quality - Genome quality by segment (never collapsed)

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How good are the genomes per segment?
- Definition: Pass shares and median completeness per segment and month.
- Grain: GenomicSegmentSummary: run x segment; GenomicCompletenessByPeriod: month x segment; GenomicDepthBands: segment x breadth band
- Required tables: GenomicSegmentSummary, GenomicCompletenessByPeriod, GenomicDepthBands
- Required columns: GenomicSegmentSummary.Segment, GenomicSegmentSummary.NGenomes, GenomicSegmentSummary.NPass, GenomicSegmentSummary.NPartial, GenomicSegmentSummary.NFail, GenomicSegmentSummary.MedianCompleteness, GenomicCompletenessByPeriod.Period, GenomicCompletenessByPeriod.Segment, GenomicCompletenessByPeriod.NGenomes, GenomicCompletenessByPeriod.MedianCompleteness, GenomicCompletenessByPeriod.ShareComplete, GenomicCompletenessByPeriod.CompleteCutoff, GenomicDepthBands.Segment, GenomicDepthBands.Breadth10xBand, GenomicDepthBands.NGenomes
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: lines per segment
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `segment_quality` (sql/ansi/analytics/segment_quality.sql, sql/tsql/analytics/segment_quality.sql) in docs/davt/03_analytics_cookbook.md#segment_quality

### own-diversity - Nucleotide diversity by group

- Status: **available**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: How diverse are the genomes?
- Definition: Pi per site and Tajima's D per group.
- Grain: GenomicDiversityByGroup: segment x group; GenomicDivergenceFromReference: segment x label
- Required tables: GenomicDiversityByGroup, GenomicDivergenceFromReference
- Required columns: GenomicDiversityByGroup.Segment, GenomicDiversityByGroup.GroupLabel, GenomicDiversityByGroup.NGenomes, GenomicDiversityByGroup.PiPerSite, GenomicDiversityByGroup.TajimasD, GenomicDivergenceFromReference.Segment, GenomicDivergenceFromReference.Label, GenomicDivergenceFromReference.NGenomes, GenomicDivergenceFromReference.MedianContainment, GenomicDivergenceFromReference.Q10Containment
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: bars
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: `diversity_divergence` (sql/ansi/analytics/diversity_divergence.sql, sql/tsql/analytics/diversity_divergence.sql) in docs/davt/03_analytics_cookbook.md#diversity_divergence

### own-lineage-place - Lineage by place and month

- Status: **available**; tier: public; family: composition; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Which lineages circulate where?
- Definition: Genomes by month, place and label.
- Grain: GenomicLineageByPeriod: month x place x label; GenomicLineageByWeekPlace: ISO week x place x label; GenomicDimPlace: one row per place; GenomicDimLineage: one row per label; GenomicDimDate: one row per calendar day
- Required tables: GenomicLineageByPeriod, GenomicLineageByWeekPlace, GenomicDimPlace, GenomicDimLineage, GenomicDimDate
- Required columns: GenomicLineageByPeriod.Period, GenomicLineageByPeriod.Place, GenomicLineageByPeriod.Label, GenomicLineageByPeriod.NGenomes, GenomicLineageByWeekPlace.IsoWeek, GenomicLineageByWeekPlace.WeekStart, GenomicLineageByWeekPlace.Place, GenomicLineageByWeekPlace.Label, GenomicLineageByWeekPlace.NGenomes, GenomicDimPlace.PlaceKey, GenomicDimPlace.PlaceLevel, GenomicDimPlace.ParentState, GenomicDimPlace.GeopoliticalZone, GenomicDimPlace.SormasName, GenomicDimPlace.MatchStatus, GenomicDimPlace.MatchRule, GenomicDimLineage.Label, GenomicDimLineage.LabelKind, GenomicDimLineage.IsCuratedLineage, GenomicDimLineage.Definition, GenomicDimLineage.Source, GenomicDimLineage.ParentGroup, GenomicDimDate.DateKey, GenomicDimDate.Year, GenomicDimDate.Quarter, GenomicDimDate.Month, GenomicDimDate.IsoWeek, GenomicDimDate.IsoWeekStart, GenomicDimDate.EpiWeekSun, GenomicDimDate.EpiWeekSunStart, GenomicDimDate.DayOfWeekIso, GenomicDimDate.SeasonFlag, GenomicDimDate.InDataRange
- Required SORMAS fields: ResponsibleRegion, ResponsibleDistrict
- Minimum n: k per cell; a proportion needs at least 20 genomes before an interval is shown.
- Method: Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling.
- Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run.
- Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.
- Disclosure rules: k-anonymity: cells below k pooled or withheld; Place and Label pooled as 'Other'; never a small number.
- Recommended visual: tile map with bars
- QA checks: Sum of shown labels per month equals sequenced samples with a label, or the remainder is 0 or >= k (GenomicDataQualityChecks). | LabelIsLineage is constant within a payload.
- Pitfalls: Do not read a share among sequenced samples as a share of all cases. | Do not call a reference group a lineage (check LabelIsLineage).
- Cookbook: `lineage_by_zone` (sql/ansi/analytics/lineage_by_zone.sql, sql/tsql/analytics/lineage_by_zone.sql) in docs/davt/03_analytics_cookbook.md#lineage_by_zone

### own-case-results - Case-level genomic results for the SORMAS record

- Status: **needs_sormas**; tier: restricted; family: composition; owner: Genomic epidemiologist; refresh: per run
- Question: What are the genomic results for each case?
- Definition: One row per sequenced sample keyed by EpidNumber/CaseId.
- Grain: GenomicCaseResults: one row per sequenced sample
- Required tables: GenomicCaseResults
- Required columns: GenomicCaseResults.CaseKey, GenomicCaseResults.CaseKeyKind, GenomicCaseResults.Joinable, GenomicCaseResults.GenomeStatus, GenomicCaseResults.CompletenessS, GenomicCaseResults.CompletenessL, GenomicCaseResults.CompletenessPrimary, GenomicCaseResults.Lineage, GenomicCaseResults.RefGroup, GenomicCaseResults.NextcladeClade, GenomicCaseResults.ClusterLabel, GenomicCaseResults.GpcVariants, GenomicCaseResults.CollectionMonth
- Required SORMAS fields: EpidNumber, CaseId, FieldSampleNumber, SampleUuid
- Minimum n: k per cell; a proportion needs at least 20 genomes before an interval is shown.
- Method: Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling.
- Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run.
- Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.
- Disclosure rules: k-anonymity: cells below k pooled or withheld; Place and Label pooled as 'Other'; never a small number.
- Recommended visual: table (restricted)
- QA checks: Sum of shown labels per month equals sequenced samples with a label, or the remainder is 0 or >= k (GenomicDataQualityChecks). | LabelIsLineage is constant within a payload.
- Pitfalls: Do not read a share among sequenced samples as a share of all cases. | Do not call a reference group a lineage (check LabelIsLineage).
- Cookbook: `own_case_results` (sql/ansi/analytics/own_case_results.sql, sql/tsql/analytics/own_case_results.sql) in docs/davt/03_analytics_cookbook.md#own_case_results
- Needs: A join key in the sample table (sormas_key) built from the SORMAS extract; without it rows are keyed to anonymous sample labels and cannot be joined.

### own-negatives - PCR-negative cohort analysis

- Status: **available**; tier: public; family: composition; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Were PCR-negative cases missed by the assay?
- Definition: Counts of PCR-negative samples by sequencing evidence call.
- Grain: GenomicNegativesAuditSummary: evidence call
- Required tables: GenomicNegativesAuditSummary
- Required columns: GenomicNegativesAuditSummary.Call, GenomicNegativesAuditSummary.NSamples, GenomicNegativesAuditSummary.ControlPresent
- Required SORMAS fields: none
- Minimum n: k per cell; a proportion needs at least 20 genomes before an interval is shown.
- Method: Descriptive counts and shares; Wilson 95% intervals for proportions; no modelling.
- Assumptions: sequenced samples are a selected sample of cases; the label is the one assigned by the pipeline at the time of the run.
- Known biases: Selection into sequencing (severity, place, laboratory access, Ct); lineage labels change with reference panels and tool versions.
- Disclosure rules: k-anonymity: cells below k pooled or withheld; Place and Label pooled as 'Other'; never a small number.
- Recommended visual: bars
- QA checks: Sum of shown labels per month equals sequenced samples with a label, or the remainder is 0 or >= k (GenomicDataQualityChecks). | LabelIsLineage is constant within a payload.
- Pitfalls: Do not read a share among sequenced samples as a share of all cases. | Do not call a reference group a lineage (check LabelIsLineage).
- Cookbook: `negatives_summary` (sql/ansi/analytics/negatives_summary.sql, sql/tsql/analytics/negatives_summary.sql) in docs/davt/03_analytics_cookbook.md#negatives_summary

### own-assay-mismatch - Assay primer and probe mismatch against circulating genomes

- Status: **needs_input**; tier: public; family: assay; owner: Laboratory QA specialist; refresh: per run
- Question: Do primers and probes match the circulating genomes?
- Definition: Per oligo: genomes with mismatches and 3-prime mismatches.
- Grain: GenomicAssayMismatchSummary: assay x oligo; GenomicDimAssay: assay x oligo
- Required tables: GenomicAssayMismatchSummary, GenomicDimAssay
- Required columns: GenomicAssayMismatchSummary.AssayName, GenomicAssayMismatchSummary.OligoId, GenomicAssayMismatchSummary.OligoRole, GenomicAssayMismatchSummary.Segment, GenomicAssayMismatchSummary.NGenomes, GenomicAssayMismatchSummary.NWithMismatch, GenomicAssayMismatchSummary.NWith3PrimeMismatch, GenomicDimAssay.AssayName, GenomicDimAssay.OligoId, GenomicDimAssay.OligoRole, GenomicDimAssay.TargetSegment
- Required SORMAS fields: none
- Minimum n: k genomes per oligo; at least 5 samples with a 3-prime mismatch before an effect is estimated.
- Method: Mismatch counts per oligo; effect of 3-prime mismatches on Ct by regression with robust errors (dashboard).
- Assumptions: The assay table is correct; sites are located by ungapped matching.
- Known biases: Mismatch, viral load and lineage move together; mismatches are rare so power is low.
- Disclosure rules: Oligo identifiers only; counts below k withheld.
- Recommended visual: heat map
- QA checks: Oligo sites fully called before a mismatch is counted. | Oligo ids exist in GenomicDimAssay.
- Pitfalls: A mismatch is a hypothesis, not proof of a false negative.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: The assay table (setting assays); GenoSuv bundles no primer sequences.

### own-outcomes - Outcome associations among sequenced test-positives

- Status: **available**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run; since schema 1.0.0
- Question: How do outcomes differ by lineage (descriptive)?
- Definition: Outcome counts by label with unknown share.
- Grain: GenomicOutcomeByLineage: label x outcome
- Required tables: GenomicOutcomeByLineage
- Required columns: GenomicOutcomeByLineage.Label, GenomicOutcomeByLineage.Outcome, GenomicOutcomeByLineage.NGenomes, GenomicOutcomeByLineage.OutcomeUnknownShare
- Required SORMAS fields: none
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: 100% bars
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `outcomes_by_lineage` (sql/ansi/analytics/outcomes_by_lineage.sql, sql/tsql/analytics/outcomes_by_lineage.sql) in docs/davt/03_analytics_cookbook.md#outcomes_by_lineage

### own-sormas-outcome - Outcome and classification from SORMAS for every sequenced case

- Status: **needs_sormas**; tier: restricted; family: epi-model; owner: Biostatistician; refresh: per run
- Question: What happened to the sequenced cases?
- Definition: SORMAS outcome and classification joined to genomes.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: CaseOutcome, CaseOutcomeDate, CaseClassification, PresentCondition
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: table
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `own_sormas_outcome` (sql/ansi/analytics/own_sormas_outcome.sql, sql/tsql/analytics/own_sormas_outcome.sql) in docs/davt/03_analytics_cookbook.md#own_sormas_outcome
- Needs: SORMAS extract joined to the sequenced sample.

### own-rodent-exposure - Rodent exposure of sequenced cases

- Status: **needs_sormas**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: Is rodent exposure recorded for sequenced cases?
- Definition: Share with each exposure field.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: RodentsAroundHouse, TouchedRodents, HuntedRodents, AteRodents
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: bars
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `own_rodent_exposure` (sql/ansi/analytics/own_rodent_exposure.sql, sql/tsql/analytics/own_rodent_exposure.sql) in docs/davt/03_analytics_cookbook.md#own_rodent_exposure
- Needs: SORMAS exposure fields, k-suppressed, joined to sequenced cases.

### cov-by-outcome-class - Sequencing coverage by case classification and outcome

- Status: **needs_sormas**; tier: public; family: outcome; owner: Biostatistician; refresh: per run
- Question: Are severe or fatal cases more likely to be sequenced?
- Definition: Sequenced cases / reported cases per outcome and classification stratum; reported counts from SORMAS (CaseOutcome, CaseClassification).
- Grain: GenomicSequencingByPeriodPlace: month x place; GenomicOutcomeByLineage: label x outcome
- Required tables: GenomicSequencingByPeriodPlace, GenomicOutcomeByLineage
- Required columns: GenomicSequencingByPeriodPlace.Period, GenomicSequencingByPeriodPlace.Place, GenomicSequencingByPeriodPlace.NSequenced, GenomicSequencingByPeriodPlace.NPassQc, GenomicSequencingByPeriodPlace.CasesReported, GenomicOutcomeByLineage.Label, GenomicOutcomeByLineage.Outcome, GenomicOutcomeByLineage.NGenomes, GenomicOutcomeByLineage.OutcomeUnknownShare
- Required SORMAS fields: CaseClassification, CaseOutcome, CaseId, ResponsibleRegion, DateOfReport, IsDeleted
- Minimum n: k per cell.
- Method: Descriptive counts by outcome; no tests and no odds ratios in the public tier.
- Assumptions: Recorded outcome is final and unknown outcome is shown as its own category.
- Known biases: Survivorship, referral and reporting bias; sequenced is not representative of all cases.
- Disclosure rules: Cells below k pooled; unknown-outcome share withheld when a complement is below k.
- Recommended visual: dot plot of coverage by stratum
- QA checks: Outcome categories sum to the label total; unknown share shown.
- Pitfalls: Outcome among sequenced samples is not a case fatality rate.
- Cookbook: `cov_by_outcome_class` (sql/ansi/analytics/cov_by_outcome_class.sql, sql/tsql/analytics/cov_by_outcome_class.sql) in docs/davt/03_analytics_cookbook.md#cov_by_outcome_class
- Needs: Reported cases by classification and outcome from SORMAS as denominators.

### cov-by-onset-delay - Does sequencing favour early or late presentation? Sequenced share by days from onset to sample

- Status: **needs_sormas**; tier: public; family: coverage; owner: Surveillance epidemiologist; refresh: per run
- Question: Does sequencing favour cases seen early or late?
- Definition: Sequenced share by days from onset to sample collection (bands), all cases from SORMAS.
- Grain: GenomicTurnaroundStages: month x interval
- Required tables: GenomicTurnaroundStages
- Required columns: GenomicTurnaroundStages.Period, GenomicTurnaroundStages.Stage, GenomicTurnaroundStages.NSamples, GenomicTurnaroundStages.MedianDays, GenomicTurnaroundStages.P90Days
- Required SORMAS fields: DateOfOnset, DateSampleCollected, CaseId
- Minimum n: At least k sequenced and k reported cases per stratum.
- Method: Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness.
- Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period.
- Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.
- Disclosure rules: Counts and ratios below k are withheld; coverage by small strata is pooled.
- Recommended visual: line of share by delay band
- QA checks: Sequenced <= reported for every stratum. | Join rate of sequenced samples to SORMAS cases reported alongside.
- Pitfalls: Recent months look under-covered because cases are reported late. | Coverage differences by place may be laboratory access, not epidemiology.
- Cookbook: `cov_by_onset_delay` (sql/ansi/analytics/cov_by_onset_delay.sql, sql/tsql/analytics/cov_by_onset_delay.sql) in docs/davt/03_analytics_cookbook.md#cov_by_onset_delay
- Needs: SORMAS onset and sample dates for all cases.

### cov-representativeness - Representativeness of sequenced cases against all cases (age, sex, place, outcome)

- Status: **needs_sormas**; tier: public; family: coverage; owner: Surveillance epidemiologist; refresh: per run
- Question: Do sequenced cases look like all cases?
- Definition: Standardised difference in age group, sex, place and outcome between sequenced cases (GenoSuv tables) and all reported cases (SORMAS).
- Grain: GenomicSequencedDemographics: age band x sex; GenomicSequencingByPeriodPlace: month x place
- Required tables: GenomicSequencedDemographics, GenomicSequencingByPeriodPlace
- Required columns: GenomicSequencedDemographics.AgeBand, GenomicSequencedDemographics.Sex, GenomicSequencedDemographics.NSequenced, GenomicSequencingByPeriodPlace.Period, GenomicSequencingByPeriodPlace.Place, GenomicSequencingByPeriodPlace.NSequenced, GenomicSequencingByPeriodPlace.NPassQc, GenomicSequencingByPeriodPlace.CasesReported
- Required SORMAS fields: AgeGroup, Sex, ResponsibleRegion, CaseOutcome, CaseId
- Minimum n: At least k sequenced and k reported cases per stratum.
- Method: Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness.
- Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period.
- Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.
- Disclosure rules: Counts and ratios below k are withheld; coverage by small strata is pooled.
- Recommended visual: love plot of standardised differences
- QA checks: Sequenced <= reported for every stratum. | Join rate of sequenced samples to SORMAS cases reported alongside.
- Pitfalls: Recent months look under-covered because cases are reported late. | Coverage differences by place may be laboratory access, not epidemiology.
- Cookbook: `cov_representativeness` (sql/ansi/analytics/cov_representativeness.sql, sql/tsql/analytics/cov_representativeness.sql) in docs/davt/03_analytics_cookbook.md#cov_representativeness
- Needs: Distribution of the same fields among all reported cases from SORMAS.

### cov-by-lab - Sequencing coverage by submitting laboratory

- Status: **needs_sormas**; tier: public; family: lab; owner: Laboratory QA specialist; refresh: per run
- Question: Which laboratories cases are sequenced?
- Definition: Sequenced cases / reported cases by submitting laboratory (LabFacility) and month.
- Grain: GenomicDimLab: one row per laboratory
- Required tables: GenomicDimLab
- Required columns: GenomicDimLab.LabKey, GenomicDimLab.LabName, GenomicDimLab.Role, GenomicDimLab.Anonymised
- Required SORMAS fields: LabFacility, SampleDate, Result, CaseId
- Minimum n: k samples per laboratory or oligo.
- Method: Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard).
- Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS.
- Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.
- Disclosure rules: Laboratory results below k withheld; oligo identifiers only, never sequences.
- Recommended visual: bar by laboratory
- QA checks: Laboratory names are matched between GenoSuv and SORMAS LabFacility (DAVT confirms the mapping). | Counts below k are withheld.
- Pitfalls: Do not compare Ct across assays or laboratories. | Laboratories differ in case mix: compare with care.
- Cookbook: `cov_by_lab` (sql/ansi/analytics/cov_by_lab.sql, sql/tsql/analytics/cov_by_lab.sql) in docs/davt/03_analytics_cookbook.md#cov_by_lab
- Needs: SORMAS test results with LabFacility joined to the sequenced samples.

### time-onset-to-sample - Delay from symptom onset to sample collection

- Status: **needs_sormas**; tier: public; family: timeliness; owner: Surveillance epidemiologist; refresh: per run
- Question: How quickly are patients sampled after onset?
- Definition: Median and P90 of DateSampleCollected - DateOfOnset per month; all cases from SORMAS, sequenced cases from GenomicTurnaroundStages.
- Grain: GenomicTurnaroundStages: month x interval
- Required tables: GenomicTurnaroundStages
- Required columns: GenomicTurnaroundStages.Period, GenomicTurnaroundStages.Stage, GenomicTurnaroundStages.NSamples, GenomicTurnaroundStages.MedianDays, GenomicTurnaroundStages.P90Days
- Required SORMAS fields: DateOfOnset, DateSampleCollected, CaseId, ResponsibleRegion
- Minimum n: k samples per month and interval.
- Method: Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit.
- Assumptions: Dates are correct and in one time zone; a missing date is missing at random.
- Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.
- Disclosure rules: Statistics only for at least k samples; no individual date or interval is shown.
- Recommended visual: box by month
- QA checks: No negative intervals; intervals above 365 days dropped and counted. | Recent months flagged as right-truncated.
- Pitfalls: Do not compare months without noting right truncation. | A median hides a long tail: show P90.
- Cookbook: `time_onset_to_sample` (sql/ansi/analytics/time_onset_to_sample.sql, sql/tsql/analytics/time_onset_to_sample.sql) in docs/davt/03_analytics_cookbook.md#time_onset_to_sample
- Needs: All cases' dates are in SORMAS; GenoSuv has them only for sequenced samples (onset_to_collection).

### time-sample-to-result - Delay from sample collection to laboratory result

- Status: **needs_sormas**; tier: public; family: timeliness; owner: Surveillance epidemiologist; refresh: per run
- Question: How long does a result take?
- Definition: Median and P90 of PathogenTestDateResultReleased - DateSampleCollected (or DateReceivedInTheLaboratory) per month and laboratory.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: DateSampleCollected, DateReceivedInTheLaboratory, PathogenTestDateResultReleased, LabFacility
- Minimum n: k samples per month and interval.
- Method: Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit.
- Assumptions: Dates are correct and in one time zone; a missing date is missing at random.
- Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.
- Disclosure rules: Statistics only for at least k samples; no individual date or interval is shown.
- Recommended visual: box by month and laboratory
- QA checks: No negative intervals; intervals above 365 days dropped and counted. | Recent months flagged as right-truncated.
- Pitfalls: Do not compare months without noting right truncation. | A median hides a long tail: show P90.
- Cookbook: `lab_turnaround` (sql/ansi/analytics/lab_turnaround.sql, sql/tsql/analytics/lab_turnaround.sql) in docs/davt/03_analytics_cookbook.md#lab_turnaround
- Needs: SORMAS sample and result dates.

### time-result-to-sequence - Delay from laboratory result to sequencing

- Status: **needs_sormas**; tier: public; family: timeliness; owner: Surveillance epidemiologist; refresh: per run
- Question: How long after a result is the genome available?
- Definition: Median and P90 of sequencing date - result release date; sequencing date from GenoSuv, result date from SORMAS.
- Grain: GenomicTurnaroundStages: month x interval
- Required tables: GenomicTurnaroundStages
- Required columns: GenomicTurnaroundStages.Period, GenomicTurnaroundStages.Stage, GenomicTurnaroundStages.NSamples, GenomicTurnaroundStages.MedianDays, GenomicTurnaroundStages.P90Days
- Required SORMAS fields: PathogenTestDateResultReleased, DateReceivedInTheLaboratory
- Minimum n: k samples per month and interval.
- Method: Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit.
- Assumptions: Dates are correct and in one time zone; a missing date is missing at random.
- Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.
- Disclosure rules: Statistics only for at least k samples; no individual date or interval is shown.
- Recommended visual: box by month
- QA checks: No negative intervals; intervals above 365 days dropped and counted. | Recent months flagged as right-truncated.
- Pitfalls: Do not compare months without noting right truncation. | A median hides a long tail: show P90.
- Cookbook: `time_end_to_end_side_by_side` (sql/ansi/analytics/time_end_to_end_side_by_side.sql, sql/tsql/analytics/time_end_to_end_side_by_side.sql) in docs/davt/03_analytics_cookbook.md#time_end_to_end_side_by_side
- Needs: SORMAS result date joined to GenoSuv's sequencing date by sample.

### time-notification-delay - Delay from onset to notification (report) in SORMAS

- Status: **needs_sormas**; tier: public; family: timeliness; owner: Surveillance epidemiologist; refresh: per run
- Question: How late are cases notified?
- Definition: Median and P90 of DateOfReport - DateOfOnset per month and region (SORMAS only).
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: DateOfOnset, DateOfReport, DateOfNotification, ResponsibleRegion
- Minimum n: k samples per month and interval.
- Method: Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit.
- Assumptions: Dates are correct and in one time zone; a missing date is missing at random.
- Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.
- Disclosure rules: Statistics only for at least k samples; no individual date or interval is shown.
- Recommended visual: box by month
- QA checks: No negative intervals; intervals above 365 days dropped and counted. | Recent months flagged as right-truncated.
- Pitfalls: Do not compare months without noting right truncation. | A median hides a long tail: show P90.
- Cookbook: `time_notification_delay` (sql/ansi/analytics/time_notification_delay.sql, sql/tsql/analytics/time_notification_delay.sql) in docs/davt/03_analytics_cookbook.md#time_notification_delay
- Needs: SORMAS only: GenoSuv adds nothing; it is listed because the nowcast and Rt analytics depend on it.

### time-end-to-end - End-to-end delay from onset to a sequenced genome

- Status: **available**; tier: public; family: timeliness; owner: Surveillance epidemiologist; refresh: per run; since schema 1.0.0
- Question: How long from onset to a sequenced genome?
- Definition: Median and P90 of (sequencing date - onset date) per collection month (GenomicTurnaroundStages, stage onset_to_sequencing).
- Grain: GenomicTurnaroundStages: month x interval
- Required tables: GenomicTurnaroundStages
- Required columns: GenomicTurnaroundStages.Period, GenomicTurnaroundStages.Stage, GenomicTurnaroundStages.NSamples, GenomicTurnaroundStages.MedianDays, GenomicTurnaroundStages.P90Days
- Required SORMAS fields: none
- Minimum n: k samples per month and interval.
- Method: Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit.
- Assumptions: Dates are correct and in one time zone; a missing date is missing at random.
- Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.
- Disclosure rules: Statistics only for at least k samples; no individual date or interval is shown.
- Recommended visual: box by month
- QA checks: No negative intervals; intervals above 365 days dropped and counted. | Recent months flagged as right-truncated.
- Pitfalls: Do not compare months without noting right truncation. | A median hides a long tail: show P90.
- Cookbook: `turnaround_end_to_end` (sql/ansi/analytics/turnaround_end_to_end.sql, sql/tsql/analytics/turnaround_end_to_end.sql) in docs/davt/03_analytics_cookbook.md#turnaround_end_to_end

### time-reporting-completeness - Nowcast of recent cases not yet reported

- Status: **needs_sormas**; tier: public; family: timeliness; owner: Surveillance epidemiologist; refresh: per run
- Question: How many recent cases are still missing from the counts?
- Definition: Expected final count / observed count for the latest weeks using the empirical onset-to-report delay.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: DateOfOnset, DateOfReport, ResponsibleRegion, CaseClassification, IsDeleted
- Minimum n: k samples per month and interval.
- Method: Median and 90th percentile of intervals between recorded dates; empirical distribution, no parametric fit.
- Assumptions: Dates are correct and in one time zone; a missing date is missing at random.
- Known biases: Right truncation: recent samples have not finished the journey, so recent months look faster; impossible dates are dropped.
- Disclosure rules: Statistics only for at least k samples; no individual date or interval is shown.
- Recommended visual: bars of observed against nowcast
- QA checks: No negative intervals; intervals above 365 days dropped and counted. | Recent months flagged as right-truncated.
- Pitfalls: Do not compare months without noting right truncation. | A median hides a long tail: show P90.
- Cookbook: `reporting_delay_cdf` (sql/ansi/analytics/reporting_delay_cdf.sql, sql/tsql/analytics/reporting_delay_cdf.sql) in docs/davt/03_analytics_cookbook.md#reporting_delay_cdf
- Needs: SORMAS case counts with onset and report dates (case_counts file) for the epi-model nowcast; the model is built (29_epi_models).

### season-sequenced-by-month - Seasonality of sequenced samples (calendar month across years)

- Status: **available**; tier: public; family: seasonality; owner: Surveillance epidemiologist; refresh: per run; since schema 1.0.0
- Question: Is there a season in the samples we sequence?
- Definition: Sequenced samples by calendar month, years overlaid (GenomicSequencingByPeriodPlace joined to GenomicDimDate.Month).
- Grain: GenomicSequencingByPeriodPlace: month x place; GenomicDimDate: one row per calendar day
- Required tables: GenomicSequencingByPeriodPlace, GenomicDimDate
- Required columns: GenomicSequencingByPeriodPlace.Period, GenomicSequencingByPeriodPlace.Place, GenomicSequencingByPeriodPlace.NSequenced, GenomicSequencingByPeriodPlace.NPassQc, GenomicSequencingByPeriodPlace.CasesReported, GenomicDimDate.DateKey, GenomicDimDate.Year, GenomicDimDate.Quarter, GenomicDimDate.Month, GenomicDimDate.IsoWeek, GenomicDimDate.IsoWeekStart, GenomicDimDate.EpiWeekSun, GenomicDimDate.EpiWeekSunStart, GenomicDimDate.DayOfWeekIso, GenomicDimDate.SeasonFlag, GenomicDimDate.InDataRange
- Required SORMAS fields: none
- Minimum n: k per month.
- Method: Counts or shares by calendar month across years; seasonal flag from an assumed month list.
- Assumptions: The season months are an assumption, not a finding.
- Known biases: Sampling effort is seasonal too.
- Disclosure rules: Cells below k pooled.
- Recommended visual: month-of-year bars by year
- QA checks: Season months setting recorded.
- Pitfalls: Sampling effort and disease seasonality are mixed.
- Cookbook: `seasonality_sequenced` (sql/ansi/analytics/seasonality_sequenced.sql, sql/tsql/analytics/seasonality_sequenced.sql) in docs/davt/03_analytics_cookbook.md#seasonality_sequenced

### season-incidence-overlay - Seasonal incidence of reported cases with sequencing overlay

- Status: **needs_sormas**; tier: public; family: seasonality; owner: Surveillance epidemiologist; refresh: per run
- Question: Does incidence peak in the assumed season?
- Definition: Reported cases by month (SORMAS) with GenomicDimDate.SeasonFlag shading and sequenced counts overlaid.
- Grain: GenomicDimDate: one row per calendar day; GenomicSequencingByPeriodPlace: month x place
- Required tables: GenomicDimDate, GenomicSequencingByPeriodPlace
- Required columns: GenomicDimDate.DateKey, GenomicDimDate.Year, GenomicDimDate.Quarter, GenomicDimDate.Month, GenomicDimDate.IsoWeek, GenomicDimDate.IsoWeekStart, GenomicDimDate.EpiWeekSun, GenomicDimDate.EpiWeekSunStart, GenomicDimDate.DayOfWeekIso, GenomicDimDate.SeasonFlag, GenomicDimDate.InDataRange, GenomicSequencingByPeriodPlace.Period, GenomicSequencingByPeriodPlace.Place, GenomicSequencingByPeriodPlace.NSequenced, GenomicSequencingByPeriodPlace.NPassQc, GenomicSequencingByPeriodPlace.CasesReported
- Required SORMAS fields: DateOfOnset, DateOfReport, CaseClassification, IsDeleted
- Minimum n: k per month.
- Method: Counts or shares by calendar month across years; seasonal flag from an assumed month list.
- Assumptions: The season months are an assumption, not a finding.
- Known biases: Sampling effort is seasonal too.
- Disclosure rules: Cells below k pooled.
- Recommended visual: line with shaded season
- QA checks: Season months setting recorded.
- Pitfalls: Sampling effort and disease seasonality are mixed.
- Cookbook: `season_incidence_overlay` (sql/ansi/analytics/season_incidence_overlay.sql, sql/tsql/analytics/season_incidence_overlay.sql) in docs/davt/03_analytics_cookbook.md#season_incidence_overlay
- Needs: SORMAS case counts by month.

### season-lineage - Lineage mix in the assumed high-transmission season against the rest of the year

- Status: **available**; tier: public; family: seasonality; owner: Surveillance epidemiologist; refresh: per run; since schema 1.0.0
- Question: Does the lineage mix change with the season?
- Definition: Share of each label in season months against other months (GenomicDimDate.SeasonFlag).
- Grain: GenomicLineageByPeriod: month x place x label; GenomicDimDate: one row per calendar day
- Required tables: GenomicLineageByPeriod, GenomicDimDate
- Required columns: GenomicLineageByPeriod.Period, GenomicLineageByPeriod.Place, GenomicLineageByPeriod.Label, GenomicLineageByPeriod.NGenomes, GenomicDimDate.DateKey, GenomicDimDate.Year, GenomicDimDate.Quarter, GenomicDimDate.Month, GenomicDimDate.IsoWeek, GenomicDimDate.IsoWeekStart, GenomicDimDate.EpiWeekSun, GenomicDimDate.EpiWeekSunStart, GenomicDimDate.DayOfWeekIso, GenomicDimDate.SeasonFlag, GenomicDimDate.InDataRange
- Required SORMAS fields: none
- Minimum n: k per month.
- Method: Counts or shares by calendar month across years; seasonal flag from an assumed month list.
- Assumptions: The season months are an assumption, not a finding.
- Known biases: Sampling effort is seasonal too.
- Disclosure rules: Cells below k pooled.
- Recommended visual: paired bars
- QA checks: Season months setting recorded.
- Pitfalls: Sampling effort and disease seasonality are mixed.
- Cookbook: `seasonality_lineage` (sql/ansi/analytics/seasonality_lineage.sql, sql/tsql/analytics/seasonality_lineage.sql) in docs/davt/03_analytics_cookbook.md#seasonality_lineage

### desc-sequenced-vs-unsequenced - Clinical and epidemiological description: sequenced against unsequenced cases

- Status: **needs_sormas**; tier: public; family: coverage; owner: Surveillance epidemiologist; refresh: per run
- Question: How do sequenced cases differ from the rest?
- Definition: Table of age group, sex, outcome, place, onset month and exposure for sequenced against unsequenced cases, with standardised differences.
- Grain: GenomicSequencedDemographics: age band x sex
- Required tables: GenomicSequencedDemographics
- Required columns: GenomicSequencedDemographics.AgeBand, GenomicSequencedDemographics.Sex, GenomicSequencedDemographics.NSequenced
- Required SORMAS fields: AgeGroup, Sex, CaseOutcome, CaseClassification, ResponsibleRegion, DateOfOnset, RodentsAroundHouse
- Minimum n: At least k sequenced and k reported cases per stratum.
- Method: Ratio of sequenced to reported cases with Wilson intervals; standardised differences for representativeness.
- Assumptions: Every sequenced sample can be matched to a SORMAS case; SORMAS counts are complete for the period.
- Known biases: Reporting delay (recent months are incomplete); unmatched samples lower coverage; severe cases are sequenced more.
- Disclosure rules: Counts and ratios below k are withheld; coverage by small strata is pooled.
- Recommended visual: table with differences
- QA checks: Sequenced <= reported for every stratum. | Join rate of sequenced samples to SORMAS cases reported alongside.
- Pitfalls: Recent months look under-covered because cases are reported late. | Coverage differences by place may be laboratory access, not epidemiology.
- Cookbook: `desc_sequenced_vs_unsequenced` (sql/ansi/analytics/desc_sequenced_vs_unsequenced.sql, sql/tsql/analytics/desc_sequenced_vs_unsequenced.sql) in docs/davt/03_analytics_cookbook.md#desc_sequenced_vs_unsequenced
- Needs: The same description for all cases from SORMAS.

### rt-nowcast-incidence - Reproduction number with delay-corrected recent cases

- Status: **needs_sormas**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: What is Rt once recent cases are corrected for delay?
- Definition: Rt from nowcast-corrected weekly onsets built from SORMAS counts.
- Grain: GenomicRtEstimates: place x window end x basis
- Required tables: GenomicRtEstimates
- Required columns: GenomicRtEstimates.Place, GenomicRtEstimates.WindowEnd, GenomicRtEstimates.Rt, GenomicRtEstimates.RtLo95, GenomicRtEstimates.RtHi95, GenomicRtEstimates.Basis, GenomicRtEstimates.Provisional
- Required SORMAS fields: DateOfOnset, DateOfReport, ResponsibleRegion, CaseClassification, IsDeleted
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: line with band
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `incidence_series` (sql/ansi/analytics/incidence_series.sql, sql/tsql/analytics/incidence_series.sql) in docs/davt/03_analytics_cookbook.md#incidence_series
- Needs: SORMAS counts as the case_counts file for the epi models.

### ews-weekly-rules - Weekly early-warning rules on reported incidence

- Status: **needs_sormas**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: Is this weeks count unusual?
- Definition: Observed weekly count against the Farrington-style or EARS C2 upper limit, from SORMAS counts.
- Grain: GenomicEarlyWarningSignals: flagged week x place x method
- Required tables: GenomicEarlyWarningSignals
- Required columns: GenomicEarlyWarningSignals.Place, GenomicEarlyWarningSignals.WeekStart, GenomicEarlyWarningSignals.Method, GenomicEarlyWarningSignals.Observed, GenomicEarlyWarningSignals.UpperLimit, GenomicEarlyWarningSignals.Signal
- Required SORMAS fields: DateOfReport, DateOfOnset, ResponsibleRegion, CaseClassification
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: series with limit
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `ews_sormas_rules` (sql/ansi/analytics/ews_sormas_rules.sql, sql/tsql/analytics/ews_sormas_rules.sql) in docs/davt/03_analytics_cookbook.md#ews_sormas_rules
- Needs: SORMAS weekly counts; the Farrington-style and EARS rules are implemented (29_epi_models).

### assay-3prime-share - Share of circulating genomes with a 3-prime primer mismatch, per oligo

- Status: **needs_input**; tier: public; family: assay; owner: Laboratory QA specialist; refresh: per run
- Question: Which oligos are at risk from circulating variation?
- Definition: Genomes with a 3-prime mismatch / genomes assessed, per oligo (GenomicAssayMismatchSummary).
- Grain: GenomicAssayMismatchSummary: assay x oligo; GenomicDimAssay: assay x oligo
- Required tables: GenomicAssayMismatchSummary, GenomicDimAssay
- Required columns: GenomicAssayMismatchSummary.AssayName, GenomicAssayMismatchSummary.OligoId, GenomicAssayMismatchSummary.OligoRole, GenomicAssayMismatchSummary.Segment, GenomicAssayMismatchSummary.NGenomes, GenomicAssayMismatchSummary.NWithMismatch, GenomicAssayMismatchSummary.NWith3PrimeMismatch, GenomicDimAssay.AssayName, GenomicDimAssay.OligoId, GenomicDimAssay.OligoRole, GenomicDimAssay.TargetSegment
- Required SORMAS fields: none
- Minimum n: k genomes per oligo; at least 5 samples with a 3-prime mismatch before an effect is estimated.
- Method: Mismatch counts per oligo; effect of 3-prime mismatches on Ct by regression with robust errors (dashboard).
- Assumptions: The assay table is correct; sites are located by ungapped matching.
- Known biases: Mismatch, viral load and lineage move together; mismatches are rare so power is low.
- Disclosure rules: Oligo identifiers only; counts below k withheld.
- Recommended visual: heat map by oligo
- QA checks: Oligo sites fully called before a mismatch is counted. | Oligo ids exist in GenomicDimAssay.
- Pitfalls: A mismatch is a hypothesis, not proof of a false negative.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: The assay table (setting assays): GenoSuv bundles no primer or probe sequences.

### assay-ct-vs-mismatch - Does mismatch burden shift Ct? (effect per 3-prime mismatch with interval)

- Status: **needs_input**; tier: internal; family: assay; owner: Laboratory QA specialist; refresh: per run
- Question: Do mismatches delay amplification?
- Definition: Ct regressed on 3-prime mismatch count with the other target Ct as viral-load proxy; robust errors; interval reported.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: k genomes per oligo; at least 5 samples with a 3-prime mismatch before an effect is estimated.
- Method: Mismatch counts per oligo; effect of 3-prime mismatches on Ct by regression with robust errors (dashboard).
- Assumptions: The assay table is correct; sites are located by ungapped matching.
- Known biases: Mismatch, viral load and lineage move together; mismatches are rare so power is low.
- Disclosure rules: Oligo identifiers only; counts below k withheld.
- Recommended visual: scatter with fit
- QA checks: Oligo sites fully called before a mismatch is counted. | Oligo ids exist in GenomicDimAssay.
- Pitfalls: A mismatch is a hypothesis, not proof of a false negative.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: The assay table and Ct values for both targets.

### assay-gpc-l-discordance - GPC against L Ct discordance and probable mismatch cases

- Status: **needs_input**; tier: internal; family: assay; owner: Laboratory QA specialist; refresh: per run
- Question: Which samples have a large GPC-minus-L Ct gap, and is a mismatch the reason?
- Definition: Delta Ct = Ct(GPC) - Ct(L); flagged beyond a set threshold; probable mismatch case only if the lagging target has a 3-prime mismatch.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: k genomes per oligo; at least 5 samples with a 3-prime mismatch before an effect is estimated.
- Method: Mismatch counts per oligo; effect of 3-prime mismatches on Ct by regression with robust errors (dashboard).
- Assumptions: The assay table is correct; sites are located by ungapped matching.
- Known biases: Mismatch, viral load and lineage move together; mismatches are rare so power is low.
- Disclosure rules: Oligo identifiers only; counts below k withheld.
- Recommended visual: histogram with flagged tails
- QA checks: Oligo sites fully called before a mismatch is counted. | Oligo ids exist in GenomicDimAssay.
- Pitfalls: A mismatch is a hypothesis, not proof of a false negative.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: The assay table and both targets' Ct.

### assay-negatives-with-reads - Candidate false negatives: PCR-negative samples with sequencing evidence

- Status: **needs_input**; tier: public; family: assay; owner: Laboratory QA specialist; refresh: per run
- Question: Were PCR-negative samples positive by sequencing?
- Definition: PCR-negative samples with control-adjusted LASV read evidence, by call (GenomicNegativesAuditSummary).
- Grain: GenomicNegativesAuditSummary: evidence call
- Required tables: GenomicNegativesAuditSummary
- Required columns: GenomicNegativesAuditSummary.Call, GenomicNegativesAuditSummary.NSamples, GenomicNegativesAuditSummary.ControlPresent
- Required SORMAS fields: none
- Minimum n: k genomes per oligo; at least 5 samples with a 3-prime mismatch before an effect is estimated.
- Method: Mismatch counts per oligo; effect of 3-prime mismatches on Ct by regression with robust errors (dashboard).
- Assumptions: The assay table is correct; sites are located by ungapped matching.
- Known biases: Mismatch, viral load and lineage move together; mismatches are rare so power is low.
- Disclosure rules: Oligo identifiers only; counts below k withheld.
- Recommended visual: bars by call
- QA checks: Oligo sites fully called before a mismatch is counted. | Oligo ids exist in GenomicDimAssay.
- Pitfalls: A mismatch is a hypothesis, not proof of a false negative.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: PCR result in the metadata; a negative-template control for any call.

### dq-reconciliation - Reconciliation checks run on every payload

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Do the tables add up?
- Definition: Pass or fail for each reconciliation check in GenomicDataQualityChecks.
- Grain: GenomicDataQualityChecks: one row per check
- Required tables: GenomicDataQualityChecks
- Required columns: GenomicDataQualityChecks.CheckId, GenomicDataQualityChecks.Description, GenomicDataQualityChecks.TableName, GenomicDataQualityChecks.Result, GenomicDataQualityChecks.Observed, GenomicDataQualityChecks.Expected
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: table of checks
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `dq_reconciliation` (sql/ansi/analytics/dq_reconciliation.sql, sql/tsql/analytics/dq_reconciliation.sql) in docs/davt/03_analytics_cookbook.md#dq_reconciliation

### dq-suppression-transparency - What was pooled or withheld, and how much

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How much was withheld to protect people?
- Definition: Cells pooled and cells withheld per table (GenomicSuppressionReport).
- Grain: GenomicSuppressionReport: run x table x rule
- Required tables: GenomicSuppressionReport
- Required columns: GenomicSuppressionReport.TableName, GenomicSuppressionReport.Rule, GenomicSuppressionReport.NCellsPooled, GenomicSuppressionReport.NCellsSuppressed, GenomicSuppressionReport.KAnonymity
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: bars per table
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `suppression_transparency` (sql/ansi/analytics/suppression_transparency.sql, sql/tsql/analytics/suppression_transparency.sql) in docs/davt/03_analytics_cookbook.md#suppression_transparency

### dq-completeness-trend - Metadata completeness over time (payload to payload)

- Status: **available**; tier: internal; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Are our fields getting more complete?
- Definition: ShareFilled per field across payloads of the same run family.
- Grain: GenomicMetadataCompleteness: run x field
- Required tables: GenomicMetadataCompleteness
- Required columns: GenomicMetadataCompleteness.Field, GenomicMetadataCompleteness.NRecords, GenomicMetadataCompleteness.ShareFilled
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: lines per field
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `metadata_completeness` (sql/ansi/analytics/metadata_completeness.sql, sql/tsql/analytics/metadata_completeness.sql) in docs/davt/03_analytics_cookbook.md#metadata_completeness

### dq-sormas-id-match - Share of sequenced samples matched to a SORMAS case

- Status: **needs_sormas**; tier: internal; family: quality; owner: Data engineer; refresh: per run
- Question: How many sequenced samples find their SORMAS case?
- Definition: Matched samples / sequenced samples on EpidNumber, CaseId, FieldSampleNumber or SampleUuid.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: EpidNumber, CaseId, FieldSampleNumber, SampleUuid
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: KPI with unmatched list (restricted)
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `dq_sormas_id_match` (sql/ansi/analytics/dq_sormas_id_match.sql, sql/tsql/analytics/dq_sormas_id_match.sql) in docs/davt/03_analytics_cookbook.md#dq_sormas_id_match
- Needs: SORMAS keys and GenoSuv's restricted GenomicCaseResults (or the sormas_key column).

### dq-date-consistency - Date logic across SORMAS and GenoSuv (collection after onset, result after collection ...)

- Status: **needs_sormas**; tier: internal; family: quality; owner: Data engineer; refresh: per run
- Question: Are the dates logically ordered?
- Definition: Share of cases where onset <= sample <= received <= result and none lies in the future.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: DateOfOnset, DateSampleCollected, DateReceivedInTheLaboratory, PathogenTestDateResultReleased
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: table of violations
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `dq_date_consistency` (sql/ansi/analytics/dq_date_consistency.sql, sql/tsql/analytics/dq_date_consistency.sql) in docs/davt/03_analytics_cookbook.md#dq_date_consistency
- Needs: SORMAS dates joined to sequenced samples.

### lab-sequencing-capacity - Sequencing throughput of the laboratory per month

- Status: **available**; tier: public; family: lab; owner: Laboratory QA specialist; refresh: per run; since schema 1.0.0
- Question: How many genomes can we produce per month?
- Definition: Sequenced samples per month (GenomicSampleFunnel stage sequenced).
- Grain: GenomicSampleFunnel: month x stage; GenomicDimLab: one row per laboratory
- Required tables: GenomicSampleFunnel, GenomicDimLab
- Required columns: GenomicSampleFunnel.Period, GenomicSampleFunnel.Stage, GenomicSampleFunnel.NSamples, GenomicDimLab.LabKey, GenomicDimLab.LabName, GenomicDimLab.Role, GenomicDimLab.Anonymised
- Required SORMAS fields: none
- Minimum n: k samples per laboratory or oligo.
- Method: Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard).
- Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS.
- Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.
- Disclosure rules: Laboratory results below k withheld; oligo identifiers only, never sequences.
- Recommended visual: bars by month
- QA checks: Laboratory names are matched between GenoSuv and SORMAS LabFacility (DAVT confirms the mapping). | Counts below k are withheld.
- Pitfalls: Do not compare Ct across assays or laboratories. | Laboratories differ in case mix: compare with care.
- Cookbook: `funnel_by_month` (sql/ansi/analytics/funnel_by_month.sql, sql/tsql/analytics/funnel_by_month.sql) in docs/davt/03_analytics_cookbook.md#funnel_by_month

### lab-positive-rate - Share of laboratory results that are positive, by laboratory and month

- Status: **needs_sormas**; tier: public; family: lab; owner: Laboratory QA specialist; refresh: per run
- Question: What share of samples tested positive?
- Definition: Positive results / results per laboratory and month (SORMAS Result).
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: LabFacility, Result, SampleDate, ReceivedDate
- Minimum n: k samples per laboratory or oligo.
- Method: Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard).
- Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS.
- Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.
- Disclosure rules: Laboratory results below k withheld; oligo identifiers only, never sequences.
- Recommended visual: line by laboratory
- QA checks: Laboratory names are matched between GenoSuv and SORMAS LabFacility (DAVT confirms the mapping). | Counts below k are withheld.
- Pitfalls: Do not compare Ct across assays or laboratories. | Laboratories differ in case mix: compare with care.
- Cookbook: `lab_performance` (sql/ansi/analytics/lab_performance.sql, sql/tsql/analytics/lab_performance.sql) in docs/davt/03_analytics_cookbook.md#lab_performance
- Needs: SORMAS test results only.

### lab-concordance-pcr-seq - Agreement between PCR result and sequencing outcome, by Ct band

- Status: **needs_sormas**; tier: public; family: lab; owner: Laboratory QA specialist; refresh: per run
- Question: Do PCR and sequencing agree?
- Definition: Cross-tabulation of PCR result against genome status (pass, partial, fail) by Ct band.
- Grain: GenomicCtBandByLineage: Ct target x band x label; GenomicRunSummary: one row per run
- Required tables: GenomicCtBandByLineage, GenomicRunSummary
- Required columns: GenomicCtBandByLineage.Target, GenomicCtBandByLineage.CtBand, GenomicCtBandByLineage.Label, GenomicCtBandByLineage.NGenomes, GenomicRunSummary.Pathogen, GenomicRunSummary.NSamples, GenomicRunSummary.NSequenced, GenomicRunSummary.NNotSequenced, GenomicRunSummary.NPass, GenomicRunSummary.NPartial, GenomicRunSummary.NFail, GenomicRunSummary.DepthGate, GenomicRunSummary.DataCutoff
- Required SORMAS fields: PathogenTestResult, PathogenTestType, CaseId
- Minimum n: k samples per laboratory or oligo.
- Method: Descriptive counts, medians and proportions per laboratory or assay; mismatch effects by regression with robust errors (in the dashboard).
- Assumptions: Assay and sample identifiers are consistent between GenoSuv and SORMAS.
- Known biases: Laboratories differ in case mix and sample quality; Ct is not comparable across assays.
- Disclosure rules: Laboratory results below k withheld; oligo identifiers only, never sequences.
- Recommended visual: heat map by Ct band
- QA checks: Laboratory names are matched between GenoSuv and SORMAS LabFacility (DAVT confirms the mapping). | Counts below k are withheld.
- Pitfalls: Do not compare Ct across assays or laboratories. | Laboratories differ in case mix: compare with care.
- Cookbook: `lab_concordance_pcr_seq` (sql/ansi/analytics/lab_concordance_pcr_seq.sql, sql/tsql/analytics/lab_concordance_pcr_seq.sql) in docs/davt/03_analytics_cookbook.md#lab_concordance_pcr_seq
- Needs: SORMAS PCR results joined to genome status.

### clin-symptoms-by-label - Symptom profile by lineage (descriptive)

- Status: **needs_sormas**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: Do symptom profiles differ by lineage?
- Definition: Share of cases with each symptom per label (SORMAS symptom fields joined to lineage).
- Grain: GenomicLineageByPeriod: month x place x label
- Required tables: GenomicLineageByPeriod
- Required columns: GenomicLineageByPeriod.Period, GenomicLineageByPeriod.Place, GenomicLineageByPeriod.Label, GenomicLineageByPeriod.NGenomes
- Required SORMAS fields: Fever, Headache, Bleeding, Vomiting, Diarrhea, SoreThroat, CaseId
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: dot plot of shares
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: `clin_symptoms_by_label` (sql/ansi/analytics/clin_symptoms_by_label.sql, sql/tsql/analytics/clin_symptoms_by_label.sql) in docs/davt/03_analytics_cookbook.md#clin_symptoms_by_label
- Needs: SORMAS symptom fields joined to lineage; descriptive only.

### gen-divergence - How divergent sequenced genomes are from their nearest reference, by label

- Status: **available**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Are genomes drifting away from the references?
- Definition: Median and 10th percentile of k-mer containment in the nearest reference per label and segment.
- Grain: GenomicDivergenceFromReference: segment x label
- Required tables: GenomicDivergenceFromReference
- Required columns: GenomicDivergenceFromReference.Segment, GenomicDivergenceFromReference.Label, GenomicDivergenceFromReference.NGenomes, GenomicDivergenceFromReference.MedianContainment, GenomicDivergenceFromReference.Q10Containment
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: quantile bars
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: `diversity_divergence` (sql/ansi/analytics/diversity_divergence.sql, sql/tsql/analytics/diversity_divergence.sql) in docs/davt/03_analytics_cookbook.md#diversity_divergence

### gen-depth-quality - Depth and breadth quality of genomes by segment

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: How much of each genome is covered deeply enough?
- Definition: Genomes by share of segment at >=10x (bands), per segment.
- Grain: GenomicDepthBands: segment x breadth band
- Required tables: GenomicDepthBands
- Required columns: GenomicDepthBands.Segment, GenomicDepthBands.Breadth10xBand, GenomicDepthBands.NGenomes
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: stacked bars per segment
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `depth_bands` (sql/ansi/analytics/depth_bands.sql, sql/tsql/analytics/depth_bands.sql) in docs/davt/03_analytics_cookbook.md#depth_bands

### gen-ct-by-lineage - Ct distribution by lineage

- Status: **available**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Are some lineages found at lower viral load?
- Definition: Genomes by Ct band and label for each PCR target.
- Grain: GenomicCtBandByLineage: Ct target x band x label
- Required tables: GenomicCtBandByLineage
- Required columns: GenomicCtBandByLineage.Target, GenomicCtBandByLineage.CtBand, GenomicCtBandByLineage.Label, GenomicCtBandByLineage.NGenomes
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: stacked bars
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: `ct_by_lineage` (sql/ansi/analytics/ct_by_lineage.sql, sql/tsql/analytics/ct_by_lineage.sql) in docs/davt/03_analytics_cookbook.md#ct_by_lineage

### gen-age-sex-lineage - Lineage by age band and sex

- Status: **available**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: Who is infected with which lineage?
- Definition: Genomes by age band, sex and label.
- Grain: GenomicAgeSexBandByLineage: age band x sex x label
- Required tables: GenomicAgeSexBandByLineage
- Required columns: GenomicAgeSexBandByLineage.AgeBand, GenomicAgeSexBandByLineage.Sex, GenomicAgeSexBandByLineage.Label, GenomicAgeSexBandByLineage.NGenomes
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: small multiples
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: `demographics_age_sex` (sql/ansi/analytics/demographics_age_sex.sql, sql/tsql/analytics/demographics_age_sex.sql) in docs/davt/03_analytics_cookbook.md#demographics_age_sex

### gen-evolution-screens - Reassortment and recombination screens (counts)

- Status: **available**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: How many genomes trip the reassortment or recombination screen?
- Definition: Counts of each flag value per screen.
- Grain: GenomicEvolutionScreenSummary: screen x result
- Required tables: GenomicEvolutionScreenSummary
- Required columns: GenomicEvolutionScreenSummary.Screen, GenomicEvolutionScreenSummary.Result, GenomicEvolutionScreenSummary.NTested, GenomicEvolutionScreenSummary.NResult
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: bars
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: `evolution_screens` (sql/ansi/analytics/evolution_screens.sql, sql/tsql/analytics/evolution_screens.sql) in docs/davt/03_analytics_cookbook.md#evolution_screens

### gen-tmrca - Root date and clock rate with intervals

- Status: **needs_input**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run
- Question: When did the sampled lineages last share an ancestor?
- Definition: Posterior median and 95% HPD of the root date; clock rate with HPD; ESS flag.
- Grain: GenomicTmrcaSkygrid: segment x kind x time point
- Required tables: GenomicTmrcaSkygrid
- Required columns: GenomicTmrcaSkygrid.Segment, GenomicTmrcaSkygrid.Kind, GenomicTmrcaSkygrid.TimePoint, GenomicTmrcaSkygrid.Estimate, GenomicTmrcaSkygrid.Lo95, GenomicTmrcaSkygrid.Hi95, GenomicTmrcaSkygrid.Ess, GenomicTmrcaSkygrid.Converged
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: interval plot
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: BEAST run (--run_beast) with enough dated samples.

### gen-skygrid-vs-cases - Skygrid population size against reported cases over time

- Status: **needs_input**; tier: public; family: epi-model; owner: Biostatistician; refresh: per run
- Question: Does effective population size follow incidence?
- Definition: Skygrid Ne x generation time over calendar time against reported cases per month.
- Grain: GenomicTmrcaSkygrid: segment x kind x time point
- Required tables: GenomicTmrcaSkygrid
- Required columns: GenomicTmrcaSkygrid.Segment, GenomicTmrcaSkygrid.Kind, GenomicTmrcaSkygrid.TimePoint, GenomicTmrcaSkygrid.Estimate, GenomicTmrcaSkygrid.Lo95, GenomicTmrcaSkygrid.Hi95, GenomicTmrcaSkygrid.Ess, GenomicTmrcaSkygrid.Converged
- Required SORMAS fields: DateOfOnset, CaseId
- Minimum n: At least 20 cases per window for Rt; 8 weeks of history for the weekly rules.
- Method: Renewal-equation Rt (Cori-style Gamma posterior), reporting-delay nowcast, Farrington-style and EARS C2 weekly limits; see the epi models' caveats.
- Assumptions: The serial interval and delay distribution are known and stable; the series is incidence, not sampling effort.
- Known biases: From the sample table every result describes sampling, not incidence; the serial-interval default is a placeholder.
- Disclosure rules: Windows with fewer than k cases are hidden; intervals are given with every estimate.
- Recommended visual: two-axis line (with caution)
- QA checks: Provisional flag shown for incomplete recent windows. | Estimates carry intervals; Basis column checked (sample_table or case_counts).
- Pitfalls: Rt from sequenced samples is not incidence-based Rt. | Do not read a signal as an outbreak.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: BEAST run plus SORMAS case counts; Ne is not the number of cases.

### gen-first-detection - First month each lineage was sequenced, by place

- Status: **available**; tier: public; family: genomic; owner: Genomic epidemiologist; refresh: per run; since schema 1.0.0
- Question: When did each lineage first appear in our data?
- Definition: Minimum collection month per label and place in GenomicLineageByPeriod.
- Grain: GenomicLineageByPeriod: month x place x label
- Required tables: GenomicLineageByPeriod
- Required columns: GenomicLineageByPeriod.Period, GenomicLineageByPeriod.Place, GenomicLineageByPeriod.Label, GenomicLineageByPeriod.NGenomes
- Required SORMAS fields: none
- Minimum n: k genomes per group; 30 genomes over 4 months for a growth rate.
- Method: Descriptive summaries of genomes (medians, quantiles, counts); logistic regression for growth with Wald intervals.
- Assumptions: Alignments and lineage labels are those of this run.
- Known biases: Low-quality genomes inflate distances; shares depend on who is sequenced.
- Disclosure rules: Groups below k withheld; a rate only with MinN genomes over several months.
- Recommended visual: timeline
- QA checks: Group sizes shown; MinN rule applied.
- Pitfalls: Do not compare distances computed with different overlap thresholds.
- Cookbook: `first_detection` (sql/ansi/analytics/first_detection.sql, sql/tsql/analytics/first_detection.sql) in docs/davt/03_analytics_cookbook.md#first_detection

### gen-metadata-completeness - Completeness of the clinical and epidemiological fields in the sample table

- Status: **available**; tier: public; family: quality; owner: Data engineer; refresh: per run; since schema 1.0.0
- Question: Which clinical fields are poorly filled?
- Definition: ShareFilled per field (GenomicMetadataCompleteness).
- Grain: GenomicMetadataCompleteness: run x field
- Required tables: GenomicMetadataCompleteness
- Required columns: GenomicMetadataCompleteness.Field, GenomicMetadataCompleteness.NRecords, GenomicMetadataCompleteness.ShareFilled
- Required SORMAS fields: none
- Minimum n: k records.
- Method: Counts, proportions and reconciliation rules between tables.
- Assumptions: The sample table reflects the run completely.
- Known biases: Fields filled only for sequenced samples overstate completeness of all cases.
- Disclosure rules: Counts below k withheld; shares withheld when a complement is below k.
- Recommended visual: bars per field
- QA checks: Reconciliation checks pass (GenomicDataQualityChecks).
- Pitfalls: A complete field in sequenced records says nothing about unsequenced cases.
- Cookbook: `metadata_completeness` (sql/ansi/analytics/metadata_completeness.sql, sql/tsql/analytics/metadata_completeness.sql) in docs/davt/03_analytics_cookbook.md#metadata_completeness

### gov-payload-provenance - Provenance of every number: payload, batch, settings hash, versions

- Status: **available**; tier: public; family: governance; owner: Privacy officer; refresh: per run; since schema 1.0.0
- Question: Can I trace a number to its run and settings?
- Definition: PayloadId, BatchId, ParamsHash, versions in GenomicPipelineVersions and CHANGELOG.
- Grain: GenomicPipelineVersions: run x component
- Required tables: GenomicPipelineVersions
- Required columns: GenomicPipelineVersions.Component, GenomicPipelineVersions.Version, GenomicPipelineVersions.Kind
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Register dated.
- Cookbook: `provenance_footer` (sql/ansi/analytics/provenance_footer.sql, sql/tsql/analytics/provenance_footer.sql) in docs/davt/03_analytics_cookbook.md#provenance_footer

### gov-consent-register - Consent and data-use status of the data shared

- Status: **needs_input**; tier: internal; family: governance; owner: Privacy officer; refresh: per run
- Question: Is the data covered by consent and data-use terms?
- Definition: Register lookup per release.
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: Not applicable.
- Method: Registers and statuses; no statistics.
- Assumptions: Statuses are recorded by people.
- Known biases: Not applicable.
- Disclosure rules: No patient-level information.
- Recommended visual: table
- QA checks: Register dated.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: A register of consent scope and data-use terms; GenoSuv records only the release confirmation.

### contact-superspreading - Distribution of secondary cases per source case (superspreading)

- Status: **future_support**; tier: restricted; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: Do a few cases account for many secondary cases?
- Definition: Distribution of the number of recorded contacts who became cases per source case; linked to genomic clusters.
- Grain: GenomicContactLinkConcordance: genome pair (reserved)
- Required tables: GenomicContactLinkConcordance
- Required columns: GenomicContactLinkConcordance.PairKeyA, GenomicContactLinkConcordance.PairKeyB, GenomicContactLinkConcordance.PairKeyKind, GenomicContactLinkConcordance.Segment, GenomicContactLinkConcordance.SnpDistance, GenomicContactLinkConcordance.DaysApart, GenomicContactLinkConcordance.ContactLinked, GenomicContactLinkConcordance.ContactCategory
- Required SORMAS fields: CaseId
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: histogram (restricted)
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Contact tracing data are being added to SORMAS.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus

### contact-linked-share - Share of genomic clusters with at least one recorded contact link

- Status: **future_support**; tier: public; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: How often are genomic clusters backed by recorded contacts?
- Definition: Clusters with at least one recorded contact link / clusters, by SNP threshold.
- Grain: GenomicClusterConcordanceSummary: segment x SNP threshold x stratum (reserved)
- Required tables: GenomicClusterConcordanceSummary
- Required columns: GenomicClusterConcordanceSummary.Segment, GenomicClusterConcordanceSummary.SnpThreshold, GenomicClusterConcordanceSummary.Stratum, GenomicClusterConcordanceSummary.NPairs
- Required SORMAS fields: none
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: bars by threshold
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Contact tracing data are being added to SORMAS.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus

### contact-chain-vs-cluster - Does the size of a contact chain match the genomic cluster size?

- Status: **future_support**; tier: restricted; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: Do contact chains and genomic clusters have the same size?
- Definition: Chain size against genomic cluster size per chain.
- Grain: GenomicContactLinkConcordance: genome pair (reserved)
- Required tables: GenomicContactLinkConcordance
- Required columns: GenomicContactLinkConcordance.PairKeyA, GenomicContactLinkConcordance.PairKeyB, GenomicContactLinkConcordance.PairKeyKind, GenomicContactLinkConcordance.Segment, GenomicContactLinkConcordance.SnpDistance, GenomicContactLinkConcordance.DaysApart, GenomicContactLinkConcordance.ContactLinked, GenomicContactLinkConcordance.ContactCategory
- Required SORMAS fields: none
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: scatter (restricted)
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: Contact tracing data are being added to SORMAS.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus

### contact-followup-completeness - Contact follow-up completeness and its effect on cluster detection

- Status: **future_support**; tier: public; family: contact; owner: Surveillance epidemiologist; refresh: per run
- Question: Is contact follow-up complete enough to read missing links?
- Definition: Share of listed contacts followed up to completion (SORMAS only).
- Grain: per run
- Required tables: none (a GenoSuv page or file)
- Required columns: none
- Required SORMAS fields: none
- Minimum n: k pairs per stratum.
- Method: Cross-tabulation of genomic closeness (SNP threshold) with recorded contact links; no inference.
- Assumptions: Contact tracing is complete enough to read absence of a link; the contact schema is confirmed by DAVT.
- Known biases: Close genomes without a link may be unrecorded contact, a shared source (rodents) or chance; recorded links depend on follow-up effort.
- Disclosure rules: Public tier: pair counts only, k-suppressed; pair-level data in the restricted tier only.
- Recommended visual: bars by region
- QA checks: Contact extract version recorded; pairs counted once.
- Pitfalls: Absence of a recorded link is not absence of contact.
- Cookbook: see docs/davt/03_analytics_cookbook.md#appendix-b-blocked-or-future-analytics
- Needs: SORMAS contact follow-up data only; listed because it limits every contact-linked analytic.
- Future support needs: Contact tracing data in SORMAS (field names are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema): contact pairs (CaseId/ContactId); ContactClassification; ContactProximity or ContactCategory; ContactStatus; LastContactDate; RelationToCase; FollowUpStatus
