"""Analytics that are shown from a GenoSuv page or file and have no payload table: documented here so every catalog entry has a cookbook reference.

They carry no SQL: nothing about them is computed on the DAVT side. Where DAVT wants them (for example on an operations page) the note says which GenoSuv file to read.
"""
from . import Recipe, add

add(Recipe(
    id="internal_pipeline_dag", kind="internal", tier="internal", title="Pipeline stages and what each produced (DAG)", serves=["pipe-dag"],
    note=("Source: GenoSuv's run folder (pipeline_info/ and stage_plan.tsv) and the run report. It is a picture of one run's steps, drawn by GenoSuv. "
          "DAVT does not need it: link to the run report from an operations page and show the software table (recipe pipeline_versions) next to it."),
    reads="Open the run report in GenoSuv. Nothing is loaded into DAVT.", visual="GenoSuv draws it; DAVT links to it.", qa=["The run report opens."], min_n="Not applicable."))

add(Recipe(
    id="internal_stage_latency", kind="internal", tier="internal", title="Pipeline stage duration (median, 95th percentile)", serves=["pipe-stage-latency"],
    note=("Source: pipeline_info/trace.txt of each run (Nextflow's trace). It describes compute time of pipeline steps, not the epidemic. If DAVT's data engineers want it, load trace.txt "
          "into a table of their own; GenoSuv does not send it because it identifies nothing and adds nothing to public analytics."),
    reads="Operational only: slow steps show where the laboratory or the computer is the bottleneck.", visual="Dot plot of the 95th percentile per step.", qa=["Runs are not compared across different computers."], min_n="Not applicable."))

add(Recipe(
    id="internal_auspice_export", kind="internal", tier="internal", title="Auspice export produced for this run", serves=["ns-auspice-export"],
    note=("Source: 18_auspice/ in the run folder (an Auspice JSON for a Nextstrain-style view). It is a file for a tree viewer, not a table, and it can carry sample names: "
          "it stays inside the laboratory unless the data-sharing review releases it. DAVT's public layer should not host it."),
    reads="A file listing, not an analytic.", visual="None.", qa=["The file exists after a run that built a tree."], min_n="Not applicable."))

add(Recipe(
    id="internal_field_mapping", kind="internal", tier="internal", title="Sample field mapping between GenoSuv and SORMAS", serves=["sormas-field-mapping"],
    note=("The mapping is documented, not computed: docs/davt_sormas_extract.sql lists the SORMAS columns that matter and docs/davt_data_dictionary.md lists, per payload table, the SORMAS columns "
          "it is designed to join with. The recipe sormas_field_map prints the fields every analytic needs; mapping_checklist in docs/davt/02_sormas_joins.md walks through verifying them in your database."),
    reads="Use the checklist once per SORMAS version, and again when SORMAS changes a column.", visual="None.", qa=["Every field in sormas_field_map exists in your SORMAS tables."], min_n="Not applicable."))

add(Recipe(
    id="internal_ethics_blocked", kind="internal", tier="restricted", title="Sequences blocked from release and why", serves=["ethics-blocked"],
    note=("Source: the validation report of the submission package (28_submission/validation_report.tsv) and its withheld report. It names samples and the missing consent or fields, so it is restricted: "
          "the laboratory's data steward reads it in GenoSuv. DAVT never receives it. For a public number use only the counts in GenomicSuppressionReport."),
    reads="A governance work list owned by the laboratory.", visual="None.", qa=["Every blocked sequence has a reason."], min_n="Not applicable."))
