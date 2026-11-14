"""Recipes that need only the GenoSuv payload tables (no SORMAS join).

Rules every recipe follows (details: docs/davt/04_governance_disclosure.md)
  * read current rows only:  IsCurrent = 1 AND IsDeleted = 0  ({CUR:alias})
  * a Suppressed row has NULL counts and means 'withheld', never zero; a Pooled row is not additive with the rows it absorbed
  * counts are summed across current runs; this is right only if runs hold different samples (see the multi-run pitfall)
  * medians are never averaged: where a period median must be combined, the recipe says so and labels the result approximate
"""
from . import Recipe, add

SMALL = "Cells below k = 5 are pooled or withheld by GenoSuv; a share built from visible cells can differ from the true share. Say 'among visible cells' on the chart."
MULTIRUN = "Counts are summed over every current run. If a sample can appear in two runs (a re-sequencing), restrict to one RunId or exclude the repeated run, or you count it twice."
PERIOD = "Periods are collection months, not onset or report months: compare with SORMAS only after choosing the same date on both sides."
WITHHELD = "Withheld (Suppressed) rows are not zero: draw them as hatched or 'withheld', and keep them out of denominators unless the recipe says otherwise."

# ---------------------------------------------------------------- run, funnel, QC
add(Recipe(
    id="run_summary", title="Run summary: sequenced, passing QC and the pass share with its 95 % interval", serves=["own-run-summary"],
    tables=["GenomicRunSummary"], columns=["RunId", "NSamples", "NSequenced", "NPass", "PassShare", "PassLo", "PassHi"],
    reads=("One row per run. PassShare = genomes passing QC among sequenced samples; PassLo and PassHi are the Wilson 95 % interval, which stays inside 0 to 1 and behaves for small n. "
           "NPass counts samples whose genome met the pass rule for the pathogen profile (see GenomicDimSegment and the profile's completeness cut-off)."),
    pitfalls=["Pass is defined per segment and then per sample by the pathogen profile: never compare pass shares between pathogens or profile versions.", WITHHELD],
    visual="Table with a dot-and-interval column; one row per run; footer: PayloadId and ParamsHash.", qa=["NPass + NPartial + NFail = NSequenced in the source row."],
    min_n="Show the interval whenever NSequenced < 100.", refresh="per payload",
    sql="""SELECT t.RunId, t.NSamples, t.NSequenced, t.NPass,
       ROUND(1.0E0 * t.NPass / t.NSequenced, 6) AS PassShare,
       ROUND({WLO:t.NPass,t.NSequenced}, 6) AS PassLo,
       ROUND({WHI:t.NPass,t.NSequenced}, 6) AS PassHi
FROM {G}GenomicRunSummary AS t
WHERE {CUR:t} AND t.Suppressed = 0 AND t.NSequenced > 0
ORDER BY t.RunId;"""))

add(Recipe(
    id="funnel_by_month", title="Sample funnel by month: received, sequenced, passing QC, lineage assigned", serves=["pipe-funnel", "life-throughput", "lab-sequencing-capacity"],
    tables=["GenomicSampleFunnel"], columns=["Period", "NReceived", "NSequenced", "NGenomePass", "NLineage", "SequencedShare", "PassShare"],
    reads=("One row per collection month with the count at each stage and two conversion shares: SequencedShare = sequenced / received and PassShare = genome_pass / sequenced. "
           "Throughput is the NSequenced column over time; capacity is its maximum."),
    pitfalls=["The month is the collection month: a batch sequenced in March can fill January's row.", "'deposited' is not part of the funnel here: GenoSuv sends no deposition data.", SMALL],
    visual="Stacked bars per month (received behind sequenced behind pass) with the two shares as a line on a secondary axis; label the axis 'collection month'.",
    qa=["NSequenced <= NReceived every month.", "Months with a withheld stage are flagged."], min_n="No share for a month with fewer than 20 received samples.",
    sql="""SELECT t.Period,
       SUM(CASE WHEN t.Stage = 'received'         THEN t.NSamples END) AS NReceived,
       SUM(CASE WHEN t.Stage = 'sequenced'        THEN t.NSamples END) AS NSequenced,
       SUM(CASE WHEN t.Stage = 'genome_pass'      THEN t.NSamples END) AS NGenomePass,
       SUM(CASE WHEN t.Stage = 'lineage_assigned' THEN t.NSamples END) AS NLineage,
       ROUND(1.0E0 * SUM(CASE WHEN t.Stage = 'sequenced' THEN t.NSamples END) / NULLIF(SUM(CASE WHEN t.Stage = 'received' THEN t.NSamples END), 0), 6) AS SequencedShare,
       ROUND(1.0E0 * SUM(CASE WHEN t.Stage = 'genome_pass' THEN t.NSamples END) / NULLIF(SUM(CASE WHEN t.Stage = 'sequenced' THEN t.NSamples END), 0), 6) AS PassShare
FROM {G}GenomicSampleFunnel AS t
WHERE {CUR:t}
GROUP BY t.Period
ORDER BY t.Period;"""))

add(Recipe(
    id="segment_quality", title="Genome quality by segment (S and L are never collapsed)", serves=["qc-gates", "own-segment-quality"],
    tables=["GenomicSegmentSummary"], columns=["Segment", "NGenomes", "NPass", "NPartial", "NFail", "PassShare", "PassLo", "PassHi"],
    reads=("One row per segment (summed over runs). The large segment usually recovers worse than the small one: that is a property of the assay and the capture, and "
           "it carries different phylogenetic information, so the segments are reported side by side and never merged into one 'genome completeness'."),
    pitfalls=["A genome 'passing' for one segment says nothing about the other.", MULTIRUN, WITHHELD],
    visual="Two small multiples (one per segment): stacked bar pass / partial / fail with the Wilson interval on the pass share.", qa=["NPass + NPartial + NFail = NGenomes."],
    min_n="Interval always shown.",
    sql="""SELECT t.Segment, SUM(t.NGenomes) AS NGenomes, SUM(t.NPass) AS NPass, SUM(t.NPartial) AS NPartial, SUM(t.NFail) AS NFail,
       ROUND(1.0E0 * SUM(t.NPass) / SUM(t.NGenomes), 6) AS PassShare,
       ROUND({WLO:SUM(t.NPass),SUM(t.NGenomes)}, 6) AS PassLo,
       ROUND({WHI:SUM(t.NPass),SUM(t.NGenomes)}, 6) AS PassHi
FROM {G}GenomicSegmentSummary AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.Segment
ORDER BY t.Segment;"""))

add(Recipe(
    id="depth_bands", title="Breadth at 10x: how much of each genome is covered deeply enough", serves=["gen-depth-quality"],
    tables=["GenomicDepthBands"], columns=["Segment", "Breadth10xBand", "NGenomes", "ShareOfSegment"],
    reads="Genomes per band of breadth at 10x depth, by segment, with each band's share of the segment's genomes. A pile-up at '<50%' for the large segment is a laboratory signal, not an epidemiological one.",
    pitfalls=["Breadth is a laboratory quality measure: do not map it to places or lineages without a reason.", SMALL],
    visual="Horizontal 100 % stacked bar per segment, bands ordered from poor to complete in a sequential single-hue palette.", qa=["Shares per segment add to 1."],
    min_n="Not applicable.",
    sql="""SELECT t.Segment, t.Breadth10xBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfSegment
FROM {G}GenomicDepthBands AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.Segment, t.Breadth10xBand
ORDER BY t.Segment, t.Breadth10xBand;"""))

add(Recipe(
    id="qc_failure_reasons", title="Why samples did not give a genome", serves=["qc-failure-reasons"],
    tables=["GenomicQcFailureReasons"], columns=["Reason", "NSamples", "Share"],
    reads="The primary failure reason for samples that did not produce a usable genome, with each reason's share of all failures.",
    pitfalls=["Reasons are laboratory categories (low depth, too short, contamination): they guide the laboratory, not the epidemiology.", WITHHELD],
    visual="Sorted horizontal bar of counts; no pie.", qa=["Sum of reasons equals the number of failed samples."], min_n="Not applicable.",
    sql="""SELECT t.Reason, SUM(t.NSamples) AS NSamples,
       ROUND(1.0E0 * SUM(t.NSamples) / SUM(SUM(t.NSamples)) OVER (), 6) AS Share
FROM {G}GenomicQcFailureReasons AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.Reason
ORDER BY NSamples DESC, t.Reason;"""))

# ---------------------------------------------------------------- provenance and operations
add(Recipe(
    id="pipeline_versions", title="Software and settings behind each run", serves=["pipe-versions", "qa-version-history"],
    tables=["GenomicPipelineVersions"], columns=["RunId", "Kind", "Component", "Version"],
    reads="Every tool version, the GenoSuv version and the non-sensitive settings of each current run. When a number changes between payloads, this table says whether the software or the settings changed.",
    visual="Plain table grouped by Kind; show only on a methods page.", qa=["Every current run has a genosuv row."], min_n="Not applicable.",
    sql="""SELECT t.RunId, t.Kind, t.Component, t.Version
FROM {G}GenomicPipelineVersions AS t
WHERE {CUR:t}
ORDER BY t.RunId, t.Kind, t.Component;"""))

add(Recipe(
    id="provenance_footer", title="The provenance line for every published chart", serves=["gov-payload-provenance"],
    tables=["IngestLog"], columns=["RunId", "FooterText"],
    reads=("One line per current run, built from the ingest log: payload id, schema version, generation time and the first 12 characters of the settings hash. "
           "Print it as the footer of every chart so any number can be traced to the exact payload and settings that produced it."),
    pitfalls=["If a chart mixes runs, list every run's footer."], visual="Small grey caption under the chart.", qa=["Footer present on every published chart."], min_n="Not applicable.",
    sql="""WITH newest AS (
    SELECT l.*, ROW_NUMBER() OVER (PARTITION BY l.RunId ORDER BY l.GeneratedAt DESC) AS rn
    FROM {G}IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT n.RunId,
       {CONCAT:{CONCAT:{CONCAT:'GenoSuv payload ',n.PayloadId},{CONCAT:{CONCAT:' (schema ',n.SchemaVersion},{CONCAT:'; settings ',{LEFTN:n.ParamsHash,12}}}},')'} AS FooterText
FROM newest AS n
WHERE n.rn = 1
ORDER BY n.RunId;"""))

add(Recipe(
    id="payload_freshness", title="Is each run's data up to date?", serves=["payload-freshness"],
    tables=["IngestLog"], columns=["RunId", "LastGeneratedAt", "DaysSince", "Late"],
    reads=("The newest public payload per run and its age against an as-of date. In production replace the literal as-of date with today's date (CURRENT_DATE or SYSUTCDATETIME()); "
           "it is a literal here so the result is reproducible. 'Late' uses 35 days: set it to your sequencing cadence."),
    pitfalls=["A run that is finished and no longer updated will always look late: keep a list of closed runs and exclude them."],
    visual="Status table with a green / amber / red chip; no chart.", qa=["Every run you expect has a row."], min_n="Not applicable.", tier="internal",
    sql="""WITH p AS (SELECT '2026-05-15' AS AsOf),
newest AS (
    SELECT l.RunId, MAX(l.GeneratedAt) AS LastGeneratedAt
    FROM {G}IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
    GROUP BY l.RunId
)
SELECT n.RunId, n.LastGeneratedAt,
       {DAYS:n.LastGeneratedAt,p.AsOf} AS DaysSince,
       CASE WHEN {DAYS:n.LastGeneratedAt,p.AsOf} > 35 THEN 1 ELSE 0 END AS Late
FROM newest AS n CROSS JOIN p
ORDER BY n.RunId;"""))

add(Recipe(
    id="payload_changes", title="What changed since the previous payload of each run", serves=["dec-changes"],
    tables=["IngestLog", "IngestTableCounts"], columns=["RunId", "TableName", "PrevRows", "NRows", "Delta"],
    reads="For the newest payload of each run, the row count of every table against the previous payload of the same run. A large jump after a supersession is worth a look before publishing.",
    pitfalls=["Row counts move legitimately when a run gains months of data; read them with the data cut-off in the ingest log."],
    visual="Table sorted by absolute change.", qa=["Zero rows quarantined for the newest payload."], min_n="Not applicable.", tier="internal",
    sql="""WITH c AS (
    SELECT l.RunId, l.PayloadId, l.GeneratedAt, k.TableName, k.NRows,
           LAG(k.NRows) OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt) AS PrevRows,
           ROW_NUMBER() OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt DESC) AS rn
    FROM {G}IngestLog AS l
    JOIN {G}IngestTableCounts AS k ON k.PayloadId = l.PayloadId
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT c.RunId, c.TableName, c.PrevRows, c.NRows, c.NRows - c.PrevRows AS Delta
FROM c
WHERE c.rn = 1 AND c.PrevRows IS NOT NULL
ORDER BY c.RunId, c.TableName;"""))

add(Recipe(
    id="catalog_status", title="How much of the analytics catalog each status covers, by catalog version", serves=["dec-coverage", "dec-gap-closure"],
    tables=["GenomicCatalog"], columns=["CatalogVersion", "Status", "NAnalytics"],
    reads="Counts of catalog entries by status for every catalog version loaded. The move of entries from needs_input or future_support to available is the 'gap closure' trend.",
    visual="Stacked bar per catalog version.", qa=["The newest version has every status present or zero."], min_n="Not applicable.", tier="internal",
    sql="""SELECT t.CatalogVersion, t.Status, COUNT(*) AS NAnalytics
FROM {G}GenomicCatalog AS t
WHERE {CUR:t}
GROUP BY t.CatalogVersion, t.Status
ORDER BY t.CatalogVersion, t.Status;"""))

add(Recipe(
    id="sormas_field_map", title="Which SORMAS fields each analytic uses", serves=["sormas-schema-map"],
    tables=["GenomicCatalog"], columns=["AnalyticId", "Status", "SormasFields"],
    reads="From the newest catalog version: every analytic that needs SORMAS fields and the fields it names. Use it as the checklist for the SORMAS extract and for what a field change would break.",
    visual="Matrix of analytics by field (a dot where used).", qa=["Every listed field exists in your SORMAS table."], min_n="Not applicable.", tier="internal",
    sql="""SELECT t.AnalyticId, t.Status, t.SormasFields
FROM {G}GenomicCatalog AS t
WHERE {CUR:t} AND t.SormasFields IS NOT NULL
  AND t.CatalogVersion = (SELECT MAX(x.CatalogVersion) FROM {G}GenomicCatalog AS x WHERE {CUR:x})
ORDER BY t.AnalyticId;"""))

add(Recipe(
    id="metadata_completeness", title="How complete are the clinical and epidemiological fields of the sequenced samples?", serves=["sormas-field-coverage", "gen-metadata-completeness", "dq-completeness-trend"],
    tables=["GenomicMetadataCompleteness"], columns=["Field", "NRecords", "ShareFilled", "BelowTarget"],
    reads=("Per field: records and the record-weighted share filled, summed over current runs. BelowTarget = 1 when under 80 %. Missing fields limit which analytics are honest "
           "(for example outcome analyses with 22 % missing outcomes)."),
    pitfalls=["A high share only says the field is filled, not that it is right.", MULTIRUN],
    visual="Horizontal bars of ShareFilled with a vertical line at 80 %.", qa=["Fields named here exist in the sample table."], min_n="Not applicable.",
    sql="""SELECT t.Field, SUM(t.NRecords) AS NRecords,
       ROUND(1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords), 6) AS ShareFilled,
       CASE WHEN 1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords) < 0.8 THEN 1 ELSE 0 END AS BelowTarget
FROM {G}GenomicMetadataCompleteness AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.Field
ORDER BY t.Field;"""))

# ---------------------------------------------------------------- genomic structure
add(Recipe(
    id="snp_distance_distribution", title="Pairwise SNP distance distribution", serves=["tx-snp-distribution"],
    tables=["GenomicSnpDistanceDistribution"], columns=["Segment", "Scope", "BinLabel", "NPairs", "ShareOfScope"],
    reads=("How many genome pairs fall in each SNP-distance bin, and each bin's share within its scope (all pairs, within a place, between places). A heavy left side means many closely related "
           "genomes; it does not by itself say they are linked by transmission."),
    pitfalls=["Close genomes can come from a common animal source (Lassa is mostly rodent-to-human): distance is not a transmission link.", "Pairs scale with n squared: compare shapes, not counts, between runs."],
    visual="Histogram with the bins in order; one panel per scope.", qa=["Shares within a scope add to 1."], min_n="Not applicable.",
    sql="""WITH b AS (
    SELECT t.Segment, t.Scope, t.BinLabel, MIN(t.BinLow) AS BinLow, SUM(t.NPairs) AS NPairs
    FROM {G}GenomicSnpDistanceDistribution AS t
    WHERE {CUR:t} AND t.Suppressed = 0
    GROUP BY t.Segment, t.Scope, t.BinLabel
)
SELECT b.Segment, b.Scope, b.BinLabel, b.NPairs,
       ROUND(1.0E0 * b.NPairs / SUM(b.NPairs) OVER (PARTITION BY b.Segment, b.Scope), 6) AS ShareOfScope
FROM b
ORDER BY b.Segment, b.Scope, b.BinLow;"""))

add(Recipe(
    id="cluster_sizes", title="Cluster sizes (no membership)", serves=["tx-clusters"],
    tables=["GenomicClusterSummary"], columns=["Segment", "SizeBand", "NGenomes", "NClusters", "ShareOfGenomes"],
    reads="Clusters of closely related genomes by size band, and the share of genomes in each band. Singletons are genomes with no close relative in the run.",
    pitfalls=["Cluster boundaries depend on the SNP threshold and on who was sequenced: more sequencing makes bigger clusters.", "Membership is never shared; do not try to rebuild it."],
    visual="Bar of genomes by size band.", qa=["Genomes across bands equal the segment's genomes."], min_n="Not applicable.",
    sql="""SELECT t.Segment, t.SizeBand, SUM(t.NGenomes) AS NGenomes, SUM(t.NClusters) AS NClusters,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfGenomes
FROM {G}GenomicClusterSummary AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.Segment, t.SizeBand
ORDER BY t.Segment, t.SizeBand;"""))

add(Recipe(
    id="migration_top_routes", title="The best-supported movements between places on the tree", serves=["tx-migration"],
    tables=["GenomicPhylogeographyTransitions"], columns=["RunId", "Segment", "Rank", "FromPlace", "ToPlace", "ExpectedChanges"],
    reads=("The three largest expected numbers of changes of place along the tree, per run and segment. These describe the sequences you have, not the route of spread: "
           "places that sequence more are over-represented, and direction depends on the tree root."),
    pitfalls=["Never write 'spread from A to B'. Write 'lineages sampled in B are closest to lineages sampled in A'.", "Expected changes are not counts of people moving."],
    visual="Ranked table or an arc chart with a mandatory caveat line.", qa=["Places named exist in GenomicDimPlace."], min_n="Routes with fewer than 5 expected changes are descriptive only.",
    sql="""WITH r AS (
    SELECT t.RunId, t.Segment, t.FromPlace, t.ToPlace, t.ExpectedChanges,
           ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Segment ORDER BY t.ExpectedChanges DESC, t.FromPlace, t.ToPlace) AS Rnk
    FROM {G}GenomicPhylogeographyTransitions AS t
    WHERE {CUR:t} AND t.Suppressed = 0
)
SELECT r.RunId, r.Segment, r.Rnk AS Rank, r.FromPlace, r.ToPlace, r.ExpectedChanges
FROM r
WHERE r.Rnk <= 3
ORDER BY r.RunId, r.Segment, r.Rnk;"""))

# ---------------------------------------------------------------- lineage composition and turnover
add(Recipe(
    id="lineage_by_month", title="Lineage composition by collection month", serves=["spread-cases-lineage", "turnover-frequency"],
    tables=["GenomicLineageByPeriod"], columns=["Period", "Label", "NGenomes", "PeriodTotal", "Share"],
    reads=("Per month: genomes by label (a lineage when LabelIsLineage is true, otherwise a nearest-reference group) and the label's share of that month's visible genomes. "
           "Place is summed out, pooled rows included, so label totals per month are complete."),
    pitfalls=["Shares describe the genomes sequenced, not all cases: if sequencing coverage changes (see coverage_share_of_cases) the mix can change without any change in the epidemic.",
              "Months with few genomes give unstable shares: grey out months with a PeriodTotal under 20.", PERIOD, WITHHELD],
    visual="100 % stacked area or bars by month; order labels by name, not by size; mark months with a total under 20 as low-n.", qa=["PeriodTotal equals the month's NSequenced in GenomicSequencingByPeriodPlace (visible rows) within the withheld cells."],
    min_n="Shares only where PeriodTotal >= 20.",
    sql="""WITH x AS (
    SELECT t.Period, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM {G}GenomicLineageByPeriod AS t
    WHERE {CUR:t} AND t.Suppressed = 0
    GROUP BY t.Period, t.Label
)
SELECT x.Period, x.Label, x.NGenomes,
       SUM(x.NGenomes) OVER (PARTITION BY x.Period) AS PeriodTotal,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.Period), 6) AS Share
FROM x
ORDER BY x.Period, x.Label;"""))

add(Recipe(
    id="lineage_by_zone", title="Lineage by geopolitical zone", serves=["own-lineage-place"],
    tables=["GenomicLineageByPeriod", "GenomicDimPlace"], columns=["Zone", "Label", "NGenomes"],
    reads="Genomes by geopolitical zone and label. Pooled places and places GenoSuv could not map are reported under 'Pooled or unmatched' so they stay visible.",
    pitfalls=["A zone's mix reflects where sequencing happened: use coverage by place next to it.", "'Pooled or unmatched' is not a place: do not draw it on a map."],
    visual="Small multiples by zone; no choropleth of lineage shares for zones with fewer than 20 genomes.", qa=["Total equals the lineage_by_month total."], min_n="Zone panels need at least 20 genomes.",
    sql="""SELECT COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched') AS Zone, t.Label, SUM(t.NGenomes) AS NGenomes
FROM {G}GenomicLineageByPeriod AS t
LEFT JOIN {G}vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched'), t.Label
ORDER BY Zone, t.Label;"""))

add(Recipe(
    id="lineage_growth", title="Is a lineage growing or shrinking among sequenced genomes?", serves=["turnover-growth"],
    tables=["GenomicGrowthRates"], columns=["Label", "GrowthRatePerYear", "Lo95", "Hi95", "NGenomes", "Reading"],
    reads=("GenoSuv's logistic growth rate of the label against the rest (log-odds per year) with its 95 % interval. Reading: 'interval above zero' when Lo95 > 0, "
           "'interval below zero' when Hi95 < 0, otherwise 'interval includes zero'. This is growth in the share of sequenced genomes, not growth in cases."),
    pitfalls=["Changes in who is sequenced can mimic growth: check coverage by place first.", "Do not fit this again in SQL: the logistic fit belongs in R or Python and GenoSuv already provides it."],
    visual="Forest-style dot and interval per label with a zero line.", qa=["NGenomes >= MinN for every label shown."], min_n="Only labels with NGenomes >= MinN (the table carries it).",
    needs_python="Logistic regression is not computed in SQL: use GenomicGrowthRates, or refit with genosuv/davt/reference.py (logistic_growth).",
    sql="""SELECT t.Label, t.GrowthRatePerYear, t.Lo95, t.Hi95, t.NGenomes,
       CASE WHEN t.Lo95 > 0 THEN 'interval above zero'
            WHEN t.Hi95 < 0 THEN 'interval below zero'
            ELSE 'interval includes zero' END AS Reading
FROM {G}GenomicGrowthRates AS t
WHERE {CUR:t} AND t.Suppressed = 0 AND t.NGenomes >= t.MinN
ORDER BY t.Label;"""))

add(Recipe(
    id="first_detection", title="First month each lineage was sequenced, by place", serves=["gen-first-detection"],
    tables=["GenomicLineageByPeriod"], columns=["Place", "Label", "FirstPeriod"],
    reads="The first collection month in which a label appears in a place. It is a detection date in the sequenced data, not an introduction date.",
    pitfalls=["Absence of earlier sequencing is not absence of the lineage: a place sequenced for the first time will show everything as 'new'.", "Pooled places are excluded because they mix places."],
    visual="Dot per place and label at the first month, ordered by date.", qa=["No pooled place in the output."], min_n="Not applicable.",
    sql="""SELECT t.Place, t.Label, MIN(t.Period) AS FirstPeriod
FROM {G}GenomicLineageByPeriod AS t
WHERE {CUR:t} AND t.Suppressed = 0 AND t.Pooled = 0 AND t.NGenomes > 0
GROUP BY t.Place, t.Label
ORDER BY t.Place, t.Label;"""))

# ---------------------------------------------------------------- reproduction number and early warning from GenoSuv
add(Recipe(
    id="rt_latest", title="Latest reproduction-number estimate per place and basis", serves=["rt-sequenced", "rt-table"],
    tables=["GenomicRtEstimates"], columns=["Place", "Basis", "WindowEnd", "Rt", "RtLo95", "RtHi95", "Provisional", "Reading"],
    reads=("The most recent window per place and basis. Reading: 'interval above 1' when RtLo95 > 1, 'interval below 1' when RtHi95 < 1, otherwise 'interval includes 1'. "
           "Basis = sample_table means the estimate comes from sequenced samples only (not incidence); case_counts means reported incidence."),
    pitfalls=["Provisional windows use incomplete recent data and tend to read low.", "A sample-based Rt reflects sequencing effort as much as transmission: never publish it as the national Rt.",
              "The serial interval behind Rt is a placeholder unless the run set it: read the Caveat in the payload."],
    visual="Dot and interval per place with a reference line at 1; hatch provisional windows.", qa=["WindowEnd is week-level."], min_n="Hide places with fewer than 20 cases in the window.",
    needs_python="Rt is estimated outside SQL (renewal-equation methods). For Rt from SORMAS incidence see rt_incidence_input and genosuv/davt/reference.py (rt_cori).",
    sql="""WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Place, t.Basis ORDER BY t.WindowEnd DESC) AS rn
    FROM {G}GenomicRtEstimates AS t
    WHERE {CUR:t} AND t.Suppressed = 0
)
SELECT r.Place, r.Basis, r.WindowEnd, r.Rt, r.RtLo95, r.RtHi95, r.Provisional,
       CASE WHEN r.RtLo95 > 1 THEN 'interval above 1'
            WHEN r.RtHi95 < 1 THEN 'interval below 1'
            ELSE 'interval includes 1' END AS Reading
FROM r
WHERE r.rn = 1
ORDER BY r.Place, r.Basis;"""))

add(Recipe(
    id="ews_signals", title="Early-warning weeks flagged by GenoSuv", serves=["ews-aberration", "ews-active", "ews-history"],
    tables=["GenomicEarlyWarningSignals"], columns=["Place", "WeekStart", "Method", "Observed", "UpperLimit", "Signal"],
    reads="Every week GenoSuv evaluated, newest first, with the observed count, the upper limit of the expected range and whether the week exceeded it. 'Active' = Signal is 1 in the latest weeks.",
    pitfalls=["A flag is a prompt to look, not an outbreak: about 5 % of normal weeks exceed a 95 % limit by chance.", "The observed count is cases or sequenced samples: read the Caveat in the payload."],
    visual="Weekly line with the limit as a band and flagged weeks as filled dots.", qa=["WeekStart is a Monday (ISO) or a Sunday, as stated by the payload."], min_n="Never flag weeks with fewer than 5 observed.",
    sql="""SELECT t.Place, t.WeekStart, t.Method, t.Observed, t.UpperLimit, t.Signal
FROM {G}GenomicEarlyWarningSignals AS t
WHERE {CUR:t} AND t.Suppressed = 0
ORDER BY t.WeekStart DESC, t.Place, t.Method;"""))

# ---------------------------------------------------------------- who was sequenced, variants, outcome
add(Recipe(
    id="demographics_age_sex", title="Age and sex of sequenced cases", serves=["equity-age", "gen-age-sex-lineage"],
    tables=["GenomicSequencedDemographics"], columns=["AgeBand", "Sex", "NSequenced", "Share"],
    reads="Sequenced cases by age band and sex with each cell's share of all sequenced cases. Compare with SORMAS cases (cov_representativeness) before reading it as 'who gets Lassa'.",
    pitfalls=["This is who was sequenced: age and sex differences may come from who is tested and referred.", SMALL],
    visual="Population pyramid (counts) with a single colour per sex and shares on hover.", qa=["Shares add to 1 over visible cells."], min_n="Show a band only if its count is visible.",
    sql="""SELECT t.AgeBand, t.Sex, SUM(t.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(t.NSequenced) / SUM(SUM(t.NSequenced)) OVER (), 6) AS Share
FROM {G}GenomicSequencedDemographics AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.AgeBand, t.Sex
ORDER BY t.AgeBand, t.Sex;"""))

add(Recipe(
    id="variant_frequency", title="Amino-acid substitution frequency by quarter", serves=["escape-baseline", "escape-log"],
    tables=["GenomicVariantFrequencyByPeriod"], columns=["Period", "Variant", "NGenomes", "NCarriers", "Frequency", "Lo95", "Hi95"],
    reads="For each substitution and quarter: genomes with the change over genomes sequenced, with the Wilson 95 % interval. Read it as a baseline of what circulates, not as evidence of immune escape.",
    pitfalls=["Lassa has no licensed vaccine: there is nothing to escape yet, so this is a pre-rollout baseline only.", "A rising frequency can follow a lineage shift: show it next to lineage_by_month.",
              "Numbering follows the 'ProteinNumbering' column: do not mix numberings."],
    visual="Line per substitution with interval bands; direct labels.", qa=["NCarriers <= NGenomes."], min_n="Show a point only if NGenomes >= 20.",
    sql="""SELECT t.Period, t.Variant, SUM(t.NGenomes) AS NGenomes, SUM(t.NCarriers) AS NCarriers,
       ROUND(1.0E0 * SUM(t.NCarriers) / SUM(t.NGenomes), 6) AS Frequency,
       ROUND({WLO:SUM(t.NCarriers),SUM(t.NGenomes)}, 6) AS Lo95,
       ROUND({WHI:SUM(t.NCarriers),SUM(t.NGenomes)}, 6) AS Hi95
FROM {G}GenomicVariantFrequencyByPeriod AS t
WHERE {CUR:t} AND t.Suppressed = 0 AND t.NGenomes > 0
GROUP BY t.Period, t.Variant
ORDER BY t.Variant, t.Period;"""))

add(Recipe(
    id="diversity_divergence", title="Diversity and divergence by group", serves=["own-diversity", "gen-divergence"],
    tables=["GenomicDiversityByGroup", "GenomicDivergenceFromReference"], columns=["Segment", "GroupLabel", "NGenomes", "PiPerSite", "TajimasD", "MedianContainment"],
    reads="Nucleotide diversity (pi per site) and Tajima's D by group, next to how much of each genome the nearest reference contains. Low containment means the genome is far from anything in the reference panel.",
    pitfalls=["Tajima's D with few genomes is noise: do not interpret it below 20 genomes.", "Diversity depends on sampling: more places sampled means higher diversity without any change in the virus."],
    visual="Small table; do not rank groups by Tajima's D.", qa=["Groups exist in GenomicDimLineage."], min_n="Interpret D only for NGenomes >= 20.",
    sql="""SELECT d.Segment, d.GroupLabel, d.NGenomes, d.PiPerSite, d.TajimasD, v.MedianContainment
FROM {G}GenomicDiversityByGroup AS d
LEFT JOIN {G}GenomicDivergenceFromReference AS v
       ON v.RunId = d.RunId AND v.Segment = d.Segment AND v.Label = d.GroupLabel AND {CUR:v}
WHERE {CUR:d} AND d.Suppressed = 0
ORDER BY d.Segment, d.GroupLabel;"""))

add(Recipe(
    id="outcomes_by_lineage", title="Outcome among sequenced cases by lineage (descriptive)", serves=["own-outcomes"],
    tables=["GenomicOutcomeByLineage"], columns=["Label", "NKnown", "NDied", "DiedShare", "DiedLo", "DiedHi", "UnknownShare"],
    reads=("For each label: sequenced cases with a known outcome, how many died, the died share with its Wilson interval, and the share whose outcome is unknown. "
           "This is 'outcome among sequenced test-positives', not a case-fatality rate."),
    pitfalls=["Never call it CFR: sequencing, testing and reporting are selective.", "A high unknown share means the died share can move a lot: show UnknownShare next to every bar.",
              "No tests of difference between lineages are given: small numbers and confounding by age and place make them misleading."],
    visual="Dot and interval per label; unknown share as a thin grey bar under each dot; mandatory caveat text.", qa=["NKnown = NDied + NSurvived."], min_n="Hide a label with NKnown < 20.",
    sql="""WITH o AS (
    SELECT t.Label,
           SUM(CASE WHEN t.Outcome <> 'Unknown' THEN t.NGenomes END) AS NKnown,
           SUM(CASE WHEN t.Outcome = 'Died' THEN t.NGenomes END) AS NDied,
           SUM(CASE WHEN t.Outcome = 'Unknown' THEN t.NGenomes END) AS NUnknown,
           SUM(t.NGenomes) AS NAll
    FROM {G}GenomicOutcomeByLineage AS t
    WHERE {CUR:t} AND t.Suppressed = 0
    GROUP BY t.Label
)
SELECT o.Label, o.NKnown, o.NDied,
       ROUND(1.0E0 * o.NDied / o.NKnown, 6) AS DiedShare,
       ROUND({WLO:o.NDied,o.NKnown}, 6) AS DiedLo,
       ROUND({WHI:o.NDied,o.NKnown}, 6) AS DiedHi,
       ROUND(1.0E0 * o.NUnknown / o.NAll, 6) AS UnknownShare
FROM o
WHERE o.NKnown > 0
ORDER BY o.Label;"""))

add(Recipe(
    id="negatives_summary", title="PCR-negative cohort: what sequencing found", serves=["own-negatives"],
    tables=["GenomicNegativesAuditSummary"], columns=["Call", "NSamples", "ControlPresent"],
    reads="Counts of PCR-negative samples by sequencing evidence call. Without a negative control on the run, every 'candidate' is uncontrolled and cannot be called a detection.",
    pitfalls=["'Candidate' is not 'false negative'. Read ControlPresent first.", WITHHELD],
    visual="Bars with a banner when ControlPresent is false.", qa=["ControlPresent is 1 on every row you publish as a finding."], min_n="Not applicable.",
    sql="""SELECT t.Call, SUM(t.NSamples) AS NSamples, MAX(CAST(t.ControlPresent AS INT)) AS ControlPresent
FROM {G}GenomicNegativesAuditSummary AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.Call
ORDER BY t.Call;"""))

add(Recipe(
    id="evolution_screens", title="Reassortment and recombination screens (counts)", serves=["gen-evolution-screens"],
    tables=["GenomicEvolutionScreenSummary"], columns=["Screen", "Result", "NTested", "NResult", "Share"],
    reads="How many samples were screened and how many were screen hits. A hit is a lead for read-level validation, never a confirmed reassortant or recombinant.",
    pitfalls=["Screens have false positives (low depth, mixed infection, contamination).", "Never name a sample 'reassortant' from this table."],
    visual="Two numbers per screen, no chart.", qa=["NResult <= NTested."], min_n="Not applicable.",
    sql="""SELECT t.Screen, t.Result, SUM(t.NTested) AS NTested, SUM(t.NResult) AS NResult,
       ROUND(1.0E0 * SUM(t.NResult) / SUM(t.NTested), 6) AS Share
FROM {G}GenomicEvolutionScreenSummary AS t
WHERE {CUR:t} AND t.Suppressed = 0 AND t.NTested > 0
GROUP BY t.Screen, t.Result
ORDER BY t.Screen, t.Result;"""))

add(Recipe(
    id="ct_by_lineage", title="Ct (viral load proxy) by lineage", serves=["gen-ct-by-lineage"],
    tables=["GenomicCtBandByLineage"], columns=["Target", "Label", "CtBand", "NGenomes", "ShareOfLabel"],
    reads="Genomes by Ct band within each label. A lower Ct means more virus. Compare labels only within one target.",
    pitfalls=["Ct is not comparable across assays or laboratories, and it depends on the day of illness at sampling.", SMALL],
    visual="100 % stacked bar per label, bands as a sequential palette from low to high Ct.", qa=["Bands add to the label's genomes."], min_n="Not applicable.",
    sql="""SELECT t.Target, t.Label, t.CtBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Target, t.Label), 6) AS ShareOfLabel
FROM {G}GenomicCtBandByLineage AS t
WHERE {CUR:t} AND t.Suppressed = 0
GROUP BY t.Target, t.Label, t.CtBand
ORDER BY t.Target, t.Label, t.CtBand;"""))

# ---------------------------------------------------------------- timeliness and season from the payload
add(Recipe(
    id="turnaround_end_to_end", title="Time from onset to a sequenced genome (by stage)", serves=["time-end-to-end"],
    tables=["GenomicTurnaroundStages"], columns=["Stage", "NMonths", "TotalSamples", "ApproxMedianDays", "MaxP90Days"],
    reads=("For each stage, the sample-weighted mean of the monthly medians (APPROXIMATE: medians cannot be combined exactly), the total samples and the largest monthly 90th percentile. "
           "For a month-by-month view read GenomicTurnaroundStages directly."),
    pitfalls=["Never subtract medians to get another stage's median: use the stage that GenoSuv measured.", "Only samples with both dates are counted: a stage can describe a selected subset."],
    visual="Month-by-month line of median with a band to the 90th percentile; one panel per stage.", qa=["onset_to_sequencing is roughly the sum of the two shorter stages."], min_n="Months with fewer than 10 samples are greyed.",
    sql="""SELECT t.Stage, COUNT(*) AS NMonths, SUM(t.NSamples) AS TotalSamples,
       ROUND(1.0E0 * SUM(t.NSamples * t.MedianDays) / SUM(t.NSamples), 6) AS ApproxMedianDays,
       MAX(t.P90Days) AS MaxP90Days
FROM {G}GenomicTurnaroundStages AS t
WHERE {CUR:t} AND t.Suppressed = 0 AND t.NSamples > 0
GROUP BY t.Stage
ORDER BY t.Stage;"""))

add(Recipe(
    id="seasonality_sequenced", title="Sequenced samples in the assumed high-transmission season versus the rest", serves=["season-sequenced-by-month"],
    tables=["GenomicSequencingByPeriodPlace", "GenomicDimDate"], columns=["SeasonFlag", "NMonths", "NSequenced", "MeanPerMonth"],
    reads=("Sequenced samples in months flagged as the assumed high-transmission season (a setting, default December to March) against the other months, with the mean per month. "
           "The season is an assumption written into the date table, not a finding."),
    pitfalls=["Sequencing capacity can follow the season (more samples, more runs): this is not an incidence curve.", "With under two years of data one season is one observation."],
    visual="Month-of-year bars with the season shaded; say 'assumed season' in the legend.", qa=["Every month in the data has a SeasonFlag."], min_n="Do not interpret with fewer than 12 months.",
    sql="""WITH m AS (
    SELECT t.Period, SUM(t.NSequenced) AS NSequenced
    FROM {G}GenomicSequencingByPeriodPlace AS t
    WHERE {CUR:t} AND t.Suppressed = 0
    GROUP BY t.Period
),
s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM {G}GenomicDimDate AS d
    WHERE {CUR:d}
    GROUP BY d.Month
)
SELECT s.SeasonFlag, COUNT(*) AS NMonths, SUM(m.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(m.NSequenced) / COUNT(*), 6) AS MeanPerMonth
FROM m JOIN s ON s.Month = m.Period
GROUP BY s.SeasonFlag
ORDER BY s.SeasonFlag;"""))

add(Recipe(
    id="seasonality_lineage", title="Lineage mix in the assumed season versus the rest", serves=["season-lineage"],
    tables=["GenomicLineageByPeriod", "GenomicDimDate"], columns=["SeasonFlag", "Label", "NGenomes", "ShareInSeason"],
    reads="Genomes by label in season and out of season, with each label's share within its season group.",
    pitfalls=["A lineage that rose over time looks 'seasonal' if the season months come late in the data: look at lineage_by_month first.", SMALL],
    visual="Two 100 % bars (season, off-season).", qa=["Shares within a season group add to 1."], min_n="Interpret only with at least 20 genomes in each group.",
    sql="""WITH s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM {G}GenomicDimDate AS d
    WHERE {CUR:d}
    GROUP BY d.Month
),
x AS (
    SELECT s.SeasonFlag, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM {G}GenomicLineageByPeriod AS t
    JOIN s ON s.Month = t.Period
    WHERE {CUR:t} AND t.Suppressed = 0
    GROUP BY s.SeasonFlag, t.Label
)
SELECT x.SeasonFlag, x.Label, x.NGenomes,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.SeasonFlag), 6) AS ShareInSeason
FROM x
ORDER BY x.SeasonFlag, x.Label;"""))

# ---------------------------------------------------------------- data quality
add(Recipe(
    id="dq_reconciliation", title="Reconciliation: do the tables agree with each other?", serves=["dq-reconciliation"],
    tables=["GenomicDataQualityChecks", "GenomicLineageByPeriod", "GenomicSequencingByPeriodPlace"], columns=["Check", "Detail", "Value"],
    reads=("Two parts. (1) GenoSuv's own checks that did not pass. (2) An independent recomputation by DAVT: per month, the genomes in GenomicLineageByPeriod against the sequenced samples in "
           "GenomicSequencingByPeriodPlace (visible rows); the difference should be zero except for withheld cells. Trust, but verify."),
    pitfalls=["A non-zero difference is not always an error: a withheld cell removes counts from one table and not the other. Read it with the suppression report."],
    visual="Status list: green when the Value is 0.", qa=["No 'failed_check' rows on a payload you publish."], min_n="Not applicable.", tier="internal",
    sql="""SELECT 'failed_check' AS Check_, q.CheckId AS Detail, 1 AS Value
FROM {G}GenomicDataQualityChecks AS q
WHERE {CUR:q} AND q.Result = 'fail'
UNION ALL
SELECT 'month_difference', l.Period, l.NLineage - s.NSeq
FROM (SELECT t.Period, SUM(t.NGenomes) AS NLineage
      FROM {G}GenomicLineageByPeriod AS t WHERE {CUR:t} AND t.Suppressed = 0 GROUP BY t.Period) AS l
JOIN (SELECT t.Period, SUM(t.NSequenced) AS NSeq
      FROM {G}GenomicSequencingByPeriodPlace AS t WHERE {CUR:t} AND t.Suppressed = 0 GROUP BY t.Period) AS s ON s.Period = l.Period
WHERE l.NLineage <> s.NSeq
ORDER BY 1, 2;""".replace("Check_", "CheckKind")))

add(Recipe(
    id="suppression_transparency", title="What was pooled or withheld, and how much", serves=["dq-suppression-transparency"],
    tables=["GenomicSuppressionReport"], columns=["TableName", "Rule", "NCellsPooled", "NCellsSuppressed", "KAnonymity"],
    reads="Per table and rule: how many cells GenoSuv pooled into 'Other' and how many it withheld, and the k that applied. Publish it: it tells readers how much is hidden.",
    visual="Table; no chart.", qa=["k is the same on every row of a payload."], min_n="Not applicable.", tier="public",
    sql="""SELECT t.TableName, t.Rule, SUM(t.NCellsPooled) AS NCellsPooled, SUM(t.NCellsSuppressed) AS NCellsSuppressed, MAX(t.KAnonymity) AS KAnonymity
FROM {G}GenomicSuppressionReport AS t
WHERE {CUR:t}
GROUP BY t.TableName, t.Rule
ORDER BY t.TableName, t.Rule;"""))

add(Recipe(
    id="unmatched_places", title="Places that do not line up between GenoSuv and SORMAS", serves=[],
    tables=["vw_UnmatchedPlaces"], columns=["Issue", "Place", "NCases"],
    reads="The view vw_UnmatchedPlaces as a report: fix every genomic_unmatched place in the mapping and decide how to report sormas_without_genomic (a coverage gap).",
    visual="Table.", qa=["No genomic_unmatched rows before publishing a map."], min_n="Not applicable.", tier="internal",
    sql="""SELECT u.Issue, u.Place, u.NCases
FROM {G}vw_UnmatchedPlaces AS u
ORDER BY u.Issue, u.Place;"""))

# ---------------------------------------------------------------- restricted tier (case level)
add(Recipe(
    id="qc_failed_log", title="Failed genomes by month and lineage (restricted)", serves=["qc-failed-log"], tier="restricted",
    tables=["GenomicCaseResults"], columns=["CollectionMonth", "Lineage", "NFailed"],
    reads="Counts of genomes with status FAIL by collection month and lineage, from the restricted table. Counts only: the log of individual failures stays with the laboratory.",
    pitfalls=["Restricted tier: do not publish. Aggregate with the public QC failure reasons when you need a public number."],
    visual="Heat map month by lineage, internal only.", qa=["Counts add to the public QC failure total."], min_n="Internal.",
    sql="""SELECT g.CollectionMonth, COALESCE(g.Lineage, 'none') AS Lineage, COUNT(*) AS NFailed
FROM {R}GenomicCaseResults AS g
WHERE {CUR:g} AND g.GenomeStatus = 'FAIL'
GROUP BY g.CollectionMonth, COALESCE(g.Lineage, 'none')
ORDER BY g.CollectionMonth, Lineage;"""))
