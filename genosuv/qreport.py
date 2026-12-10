"""Quarto report: `report.qmd` written from a run's results folder, then rendered to HTML and/or DOCX.

The default report of the pipeline stays the self-contained HTML one (`genosuv report`). This is the optional, richer, editable alternative
(`run_quarto`): the .qmd can be opened, edited and re-rendered by the user.

Design choices, all deliberate:

* **Pure markdown.** The .qmd has no code cells, so `quarto render` needs only the quarto binary: no Jupyter, no knitr, no R, no Python
  kernel. Tables are rendered here, in Python, as markdown pipe tables.
* **Discovery by folder.** Each numbered results folder that exists gets a section; a folder that does not exist is skipped, so the report
  fits whatever ran (FASTA-only runs, runs without dates, runs without the optional modules).
* **No patient-level rows by default.** Tables that have one row per sample (a sample/genome/lab id column) are *summarised* (row count,
  columns, min/median/max of numeric columns), not printed. The case counts by place, season and lineage use
  `export.federated_summary`, which suppresses every cell smaller than k (default 5, never below `export.MIN_K`). `per_sample=True` prints
  the per-sample rows (library ids only: never lab ids or exact dates) and is meant for the lab's own internal report.
* **Never fails the run.** If quarto is missing or a render fails, the .qmd is still written and `report_status.txt` says what happened and
  how to render it by hand.

Not a validated clinical or regulatory document: the report says so in its own text.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import os
import re
import shutil
import statistics
import subprocess
from pathlib import Path

from . import __version__

# columns that mean "this table has one row per sample / specimen"; such tables are summarised, not printed, unless per_sample=True
SAMPLE_KEYS = ("sample_id", "sample", "sample_alias", "genome", "seqname", "lab_id", "isolate", "name", "tip", "id", "label")
# columns that must never be printed, even with per_sample=True (direct identifiers and finer-than-month dates)
NEVER_PRINT = ("lab_id", "name", "patient", "phone", "address", "onset", "hospital", "collection_date", "date_of_", "lga", "age")
MAX_ROWS = 25
MAX_COLS = 12
MAX_FIGURES = 12
MAX_FIGURE_BYTES = 2_000_000

# folder -> (title, what it is, caveat). Order = order in the report.
MODULES = [
    ("05_genome_qc", "Genome quality", "Completeness and ambiguity of each consensus genome, per segment.",
     "A PASS threshold is an operational default, not a validated cut-off."),
    ("06_nextclade", "Nextclade calls", "Clade/lineage and QC from Nextclade datasets.", "Only as good as the dataset used."),
    ("07_phylo", "Alignment and trees", "Per-segment alignments and maximum-likelihood trees (IQ-TREE).",
     "References are context, never a substitute for your own genomes; a tree is only built when enough samples pass QC."),
    ("08_clusters", "SNP clusters", "Groups of genomes within a SNP distance.",
     "A cluster is a similarity statement, not proof of a transmission link."),
    ("09_assays", "Diagnostic assay check", "Primer/probe mismatches against each genome.", "A mismatch is a hypothesis about a false negative, not proof."),
    ("10_gpc", "Gene of interest (GPC)", "Mutations, glycosylation sites and epitope hits in the antigen gene.",
     "Empty epitope templates mean 'not assessed', not 'no escape found'."),
    ("14_negatives_audit", "PCR-negative audit", "Was the target missed in PCR-negatives?", "Needs negative controls to be interpretable."),
    ("15_evolution", "Evolution and diversity", "Reassortment, recombination screens and diversity.", "Screens, not confirmations."),
    ("16_isnv", "Within-host variants", "Minority variants (iSNV).", "Exploratory with capture data: errors and capture bias look like low-frequency variants."),
    ("19_forecast", "Forecast", "Exploratory short-term projection.", "Exploratory; do not use for planning without validation."),
    ("20_treetime", "Time-scaled tree (TreeTime)", "Dated phylogeny, rate and root date.",
     "Needs collection dates and real temporal signal; without it the numbers come from the model, not the data."),
    ("21_benchmark", "Comparison with a reference pipeline", "Concordance of consensus, variants, lineage and runtime against another pipeline on the same samples.",
     "Concordance, not accuracy: neither pipeline is truth. Written by `genosuv benchmark-plan --collect`, not by the workflow."),
    ("21_gpc_selection", "Selection on the gene of interest", "Site-wise selection (HyPhy FEL/MEME).",
     "Raw p-values over hundreds of sites over-call: treat the list as leads."),
    ("22_phylo_signal", "Temporal and spatial signal", "Root-to-tip regression and isolation by distance.", "A precondition check, not a result."),
    ("22_phylogeo", "Places on the tree", "Do sequences from the same place cluster?",
     "Describes the sequences you have, not the route of spread: places that sequence more are over-represented."),
    ("23_beast", "Bayesian dated phylogeny (BEAST)", "Skygrid population-size trajectory and dated tree.",
     "Check convergence (ESS) before reading any number; a skygrid from few samples is mostly the prior."),
    ("24_transmission", "Transmission reconstruction", "Who-infected-whom from a dated tree or alignment.",
     "Assumes person-to-person spread; where cases are mostly separate animal-to-human spillovers (Lassa virus, for example) a chain is not "
     "what the data show, so treat as hypotheses."),
    ("25_denovo", "De novo assembly", "Assemblies for samples that did not map well to the references.", "Contigs are not curated genomes; check them before use."),
    ("26_epitopes", "Epitope prediction", "Predicted binding of antigen peptides, reference versus observed.",
     "Predictions, not measurements; the allele panel is a choice, not the local population."),
]
SURV = "12_surveillance"


# ---------------------------------------------------------------- reading
def _read(path: Path) -> list:
    """A tsv/csv as a list of dicts; unreadable or empty files give []."""
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    if not text.strip():
        return []
    delim = "\t" if text.splitlines()[0].count("\t") >= text.splitlines()[0].count(",") and "\t" in text.splitlines()[0] else ","
    try:
        return list(csv.DictReader(text.splitlines(), delimiter=delim))
    except csv.Error:
        return []


def _num(x):
    try:
        v = float(str(x).strip())
        return v if v == v else None
    except (TypeError, ValueError):
        return None


def _md_escape(x) -> str:
    return str(x if x is not None else "").replace("|", "\\|").replace("\r", " ").replace("\n", " ").strip()


def md_table(rows: list, cols: list | None = None, limit: int = MAX_ROWS) -> str:
    """A markdown pipe table (first `limit` rows, first MAX_COLS columns), with a note when it was cut."""
    if not rows:
        return "_No data._\n"
    cols = (cols or list(dict.fromkeys(k for r in rows for k in r)))
    cut_cols = len(cols) > MAX_COLS
    cols = cols[:MAX_COLS]
    out = ["| " + " | ".join(_md_escape(c) for c in cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows[:limit]:
        out.append("| " + " | ".join(_md_escape(r.get(c, "")) for c in cols) + " |")
    note = []
    if len(rows) > limit:
        note.append(f"first {limit} of {len(rows)} rows")
    if cut_cols:
        note.append(f"first {MAX_COLS} columns shown")
    return "\n".join(out) + "\n" + (f"\n_{'; '.join(note)}._\n" if note else "")


def _is_per_sample(rows: list) -> bool:
    return bool(rows) and any(k.lower() in SAMPLE_KEYS for k in rows[0])


def _drop_never(cols: list) -> list:
    return [c for c in cols if not any(n in c.lower() for n in NEVER_PRINT)]


def summarise_table(rows: list) -> str:
    """For a one-row-per-sample table: the shape and the numeric summaries, without the rows."""
    cols = list(dict.fromkeys(k for r in rows for k in r))
    lines = [f"{len(rows)} rows (one per sample; rows are not printed in this report). Columns: {', '.join(_drop_never(cols)[:30])}.\n"]
    stats = []
    for c in _drop_never(cols):
        v = [x for x in (_num(r.get(c)) for r in rows) if x is not None]
        if len(v) >= max(3, len(rows) // 2):
            stats.append({"column": c, "n": len(v), "min": round(min(v), 4), "median": round(statistics.median(v), 4), "max": round(max(v), 4)})
    if stats:
        lines.append(md_table(stats, limit=15))
    cats = []
    for c in _drop_never(cols):
        vals = [r.get(c, "") for r in rows if r.get(c, "") != ""]
        if vals and not all(_num(x) is not None for x in vals):
            distinct = sorted(set(vals))
            if 1 < len(distinct) <= 6 and all(len(str(d)) < 30 for d in distinct):
                cats.append({"column": c, **{str(d): sum(1 for x in vals if x == d) for d in distinct}})
    for cr in cats[:6]:
        col = cr.pop("column")
        lines.append(f"**{col}**: " + ", ".join(f"{k} {v}" for k, v in cr.items()) + "\n")
    return "\n".join(lines)


def table_block(path: Path, per_sample: bool = False) -> str:
    rows = _read(path)
    if not rows:
        return "_Empty._\n"
    if _is_per_sample(rows) and not per_sample:
        return summarise_table(rows)
    cols = _drop_never(list(dict.fromkeys(k for r in rows for k in r)))
    return md_table([{c: r.get(c, "") for c in cols} for r in rows], cols)


# ---------------------------------------------------------------- provenance
def _find(run_dir: Path, results: Path, names: list) -> Path | None:
    for base in (results / "pipeline_info", results, run_dir, run_dir.parent):
        for n in names:
            p = base / n
            if p.is_file():
                return p
    return None


def provenance(results: Path, run_dir: Path, run_name: str) -> list:
    """Lines for the provenance section: run name, versions, the parameters the run used."""
    L = [f"- **Run:** `{run_name}`", f"- **GenoSuv:** {__version__}", f"- **Report written:** {dt.datetime.now():%Y-%m-%d %H:%M}"]
    pu = _find(run_dir, results, ["params_used.json"])
    if pu:
        try:
            P = json.loads(pu.read_text(encoding="utf-8"))
            L.append(f"- **Pathogen / settings file:** `{pu.name}` ({len(P)} settings)")
        except (OSError, ValueError):
            P = {}
    else:
        P = {}
    vp = _find(run_dir, results, ["VERSIONS.txt"]) or (Path("/opt/genosuv/VERSIONS.txt") if Path("/opt/genosuv/VERSIONS.txt").is_file() else None)
    out = ["\n".join(L), ""]
    if P:
        keep = [{"setting": k, "value": ("" if v in (None, "") else str(v)[:80])} for k, v in sorted(P.items()) if not _secret(k)]
        out += ["### Settings used\n", md_table(keep, limit=80), ""]
    else:
        out += ["_No `params_used.json` was found next to the results, so the settings used are not recorded here._", ""]
    if vp:
        wanted = ("fastp", "minimap2", "samtools", "bcftools", "mafft", "iqtree", "treetime", "nextclade", "hyphy", "kraken2", "mosdepth",
                  "spades", "megahit", "beast", "quarto", "r-base", "python", "genosuv_rev")
        rows = []
        for line in vp.read_text(encoding="utf-8", errors="replace").splitlines():
            parts = line.split()
            if line.startswith("genosuv_rev="):
                rows.append({"tool": "genosuv build", "version": line.split("=", 1)[1]})
            elif len(parts) >= 2 and not line.startswith("#") and parts[0].lower() in wanted:
                rows.append({"tool": parts[0], "version": parts[1]})
        if rows:
            out += ["### Software versions\n", md_table(rows, limit=40), ""]
    else:
        out += ["_No VERSIONS.txt was found: the software versions that produced these results are not recorded in this report._", ""]
    return out


def _secret(key: str) -> bool:
    return any(w in key.lower() for w in ("salt", "key", "token", "password", "secret"))


# ---------------------------------------------------------------- the report
def _summary_counts(rows: list) -> list:
    seq = [r for r in rows if r.get("sample_id")]
    pos = [r for r in seq if r.get("result") == "POSITIVE"]
    neg = [r for r in seq if r.get("result") == "NEGATIVE"]
    cnt = lambda s: sum(1 for r in seq if r.get("genome_status") in s)          # noqa: E731
    return [{"sequenced": len(seq), "PCR positive": len(pos), "PCR negative": len(neg), "genome PASS": cnt(("PASS",)),
             "genome PARTIAL": cnt(("PARTIAL",)), "genome FAIL / none": cnt(("FAIL", "NO_GENOME")),
             "not sequenced": sum(1 for r in rows if r.get("genome_status") == "NOT_SEQUENCED")}]


def _figures(folder: Path, dest: Path, html_only_svg: bool = True) -> list:
    """Copy a module folder's existing png/jpg/svg figures into the report folder; return markdown for them."""
    out = []
    dest.mkdir(parents=True, exist_ok=True)
    for p in sorted(folder.rglob("*")):
        if len(out) >= MAX_FIGURES:
            break
        if not p.is_file() or p.suffix.lower() not in (".png", ".jpg", ".jpeg", ".svg") or p.stat().st_size > MAX_FIGURE_BYTES:
            continue
        name = f"{folder.name}_{re.sub(r'[^A-Za-z0-9_.-]+', '_', p.name)}"
        shutil.copy2(p, dest / name)
        cap = p.stem.replace("_", " ")
        md = f"![{cap}](figures/{name}){{fig-alt=\"{cap}\"}}"
        out.append(f"::: {{.content-visible when-format=\"html\"}}\n{md}\n:::\n" if p.suffix.lower() == ".svg" and html_only_svg else md + "\n")
    return out


def _pathogen_id(run_dir) -> str:
    """The pathogen of the run, from its params_used.json; lassa when it says nothing (the pipeline's default)."""
    try:
        import json
        return str(json.loads((Path(run_dir) / "params_used.json").read_text(encoding="utf-8")).get("pathogen") or "lassa")
    except (OSError, ValueError, AttributeError):
        return "lassa"


def build_qmd(results: str | Path, outdir: str | Path | None = None, run_name: str | None = None, run_dir: str | Path | None = None,
              k: int = 5, per_sample: bool = False, title: str | None = None) -> dict:
    """Write `report.qmd` (+ `figures/`) into `outdir` (default `<results>/27_quarto`). Returns {qmd, sections, warnings}."""
    from . import export
    results = Path(results)
    run_dir = Path(run_dir) if run_dir else results.parent
    outdir = Path(outdir) if outdir else results / "27_quarto"
    outdir.mkdir(parents=True, exist_ok=True)
    run_name = run_name or run_dir.name or results.name
    warnings, sections = [], []
    k = max(int(k), export.MIN_K)

    table_path = next((p for p in (results / "11_summary" / "sample_table.tsv", results / "sample_table.tsv") if p.is_file()), None)
    rows = _read(table_path) if table_path else []
    if not rows:
        warnings.append("no sample table (11_summary/sample_table.tsv) was found: the report has no case counts")

    md = []
    ttl = title or f"GenoSuv report: {run_name}"
    md.append("---\n" + f'title: "{ttl.replace(chr(34), chr(39))}"\n' + f'subtitle: "Genomic surveillance run {run_name.replace(chr(34), chr(39))}"\n'
              + f'date: "{dt.date.today().isoformat()}"\n' + "format:\n  html:\n    toc: true\n    toc-depth: 2\n    embed-resources: true\n    number-sections: false\n"
              + "  docx:\n    toc: true\n---\n")

    md.append("## What this report is, and is not {#sec-caveats}\n")
    md.append("This report was produced automatically from the run's result files. **It is exploratory, not validated.**\n\n"
              "- The numbers describe the samples that were sequenced, not the whole outbreak: who is sequenced is not random.\n"
              "- Thresholds (genome completeness, SNP clusters, minority-variant depth and frequency) are operational defaults, not validated cut-offs. "
              "State the values used (see Settings) for anything you report.\n"
              "- A lineage is only a lineage when it comes from a curated dataset (Nextclade/CLASV); a nearest-reference group is not.\n"
              "- Predictions and reconstructions (dating, transmission, epitopes) are hypotheses to test, not findings.\n"
              "- Nothing here has been confirmed by an orthogonal method.\n"
              + ("" if per_sample else f"- Tables with one row per sample are summarised, not listed, and case counts below {k} are suppressed, so that this "
                 "report can be shared more widely than the line list. Even so, read your data-sharing agreement before passing it on.\n"))
    sections.append("caveats")

    md.append("\n## Provenance {#sec-provenance}\n")
    md += provenance(results, run_dir, run_name)
    sections.append("provenance")

    if rows:
        md.append("\n## Samples {#sec-samples}\n")
        md.append(md_table(_summary_counts(rows)))
        try:
            agg, issues = export.federated_summary(rows, by="state", k=k)
            md.append("\n### Genomes by state, season and lineage\n")
            md.append(md_table(agg, limit=40))
            md.append("\n" + " ".join(f"_{i['issue']}._" for i in issues if i.get("level") == "info" and "suppressed" in i["issue"]) + "\n")
        except ValueError as e:
            warnings.append(f"case counts omitted: {e}")
        sections.append("samples")

    sd = results / SURV
    if sd.is_dir():
        md.append("\n## Surveillance tables {#sec-surveillance}\n")
        shown = 0
        for name in ("counts_state.tsv", "counts_genome_status.tsv", "counts_lineage.tsv", "counts_ref_group.tsv", "counts_sex.tsv", "epi_curve_month.tsv",
                     "age_by_result.tsv", "turnaround.tsv", "sequencing_selection.tsv", "outcome_by_result.tsv"):
            p = sd / name
            if p.is_file():
                rws = _read(p)
                masked = 0
                for r in rws:                       # small cells are masked, not dropped: a count of one is a person
                    for kk in ("n", "count", "cases"):
                        v = _num(r.get(kk))
                        if v is not None and 0 < v < k:
                            r[kk], masked = f"<{k}", masked + 1
                md.append(f"\n### {name[:-4].replace('_', ' ')}\n")
                md.append(md_table(rws) if not (_is_per_sample(rws) and not per_sample) else summarise_table(rws))
                if masked:
                    md.append(f"\n_{masked} count(s) below {k} are shown as <{k}._\n")
                shown += 1
        if shown:
            sections.append("surveillance")

    figdir = outdir / "figures"
    pathogen = _pathogen_id(run_dir)
    for folder, ttl2, what, caveat in MODULES:
        if folder == "10_gpc" and pathogen != "lassa":
            ttl2 = "Gene of interest"                  # "GPC" is Lassa virus's glycoprotein; another pathogen's gene is named in its profile
        d = results / folder
        if not d.is_dir():
            continue
        files = sorted(p for p in d.rglob("*") if p.is_file() and p.suffix.lower() in (".tsv", ".csv") and p.stat().st_size < 5_000_000)
        figs = _figures(d, figdir)
        if not files and not figs:
            continue
        md.append(f"\n## {ttl2} {{#sec-{folder}}}\n")
        md.append(f"{what}\n\n> **Caveat.** {caveat}\n")
        for p in files[:8]:
            rel = p.relative_to(d)
            md.append(f"\n### {rel.as_posix()}\n")
            md.append(table_block(p, per_sample))
        if len(files) > 8:
            md.append(f"\n_{len(files) - 8} more table(s) in `{folder}/` are not shown here._\n")
        md += ["\n" + f for f in figs]
        sections.append(folder)

    md.append("\n## Files {#sec-files}\n")
    md.append("The result folders, for finding the full tables:\n\n" + "\n".join(
        f"- `{p.name}/`" for p in sorted(results.iterdir()) if p.is_dir() and re.match(r"\d\d_", p.name)) + "\n")

    qmd = outdir / "report.qmd"
    qmd.write_text("\n".join(md), encoding="utf-8")
    return {"qmd": str(qmd), "sections": sections, "warnings": warnings, "n_rows": len(rows)}


# ---------------------------------------------------------------- rendering
def find_quarto() -> str | None:
    """The quarto binary: GENOSUV_QUARTO, then PATH, then the environment GenoSuv creates (~/.genosuv/envs/genosuv-quarto)."""
    cands = [os.environ.get("GENOSUV_QUARTO") or "", shutil.which("quarto") or "",
             str(Path.home() / ".genosuv" / "envs" / "genosuv-quarto" / "bin" / "quarto"),
             str(Path.home() / ".genosuv" / "envs" / "genosuv-quarto" / "Scripts" / "quarto.exe")]
    for c in cands:
        if c and Path(c).is_file():
            return c
    return None


def conda_activation_env(quarto: str) -> dict:
    """Variables a conda environment's activation scripts export. conda-forge's quarto package finds its deno/pandoc/typst through them
    (QUARTO_DENO, QUARTO_PANDOC, ...); running the binary without activating the environment fails with "tools/x86_64/deno: No such file".
    Only plain `export NAME=value` lines are read; nothing is executed."""
    prefix = Path(quarto).resolve().parent.parent
    d = prefix / "etc" / "conda" / "activate.d"
    env: dict = {}
    if (prefix / "conda-meta").is_dir() and d.is_dir():
        for f in sorted(d.glob("*.sh")):
            for line in f.read_text(encoding="utf-8", errors="replace").splitlines():
                m = re.match(r"\s*export\s+([A-Z_][A-Z0-9_]*)=(['\"]?)([^$`'\"\s]*)\s*$", line)
                if m:
                    env[m.group(1)] = m.group(3)
        env["PATH"] = str(prefix / "bin") + os.pathsep + os.environ.get("PATH", "")
    return env


def render(qmd: str | Path, formats=("html",), quarto: str | None = None, timeout: int = 600) -> dict:
    """Render the .qmd. Never raises: returns {rendered: [paths], status: text}. Writes report_status.txt next to the .qmd."""
    qmd = Path(qmd)
    q = quarto or find_quarto()
    lines, done = [], []
    if not q:
        lines.append("quarto was not found, so report.qmd was written but not rendered. Install it (conda: `micromamba create -n genosuv-quarto -c conda-forge "
                     "quarto`, or https://quarto.org/docs/get-started/) and run: quarto render report.qmd --to html   (or --to docx)")
    else:
        env = dict(os.environ, QUARTO_PRINT_STACK="true", **conda_activation_env(q))
        for f in formats:
            try:
                r = subprocess.run([q, "render", qmd.name, "--to", f], cwd=str(qmd.parent), capture_output=True, text=True, timeout=timeout, env=env)
            except (OSError, subprocess.TimeoutExpired) as e:
                lines.append(f"{f}: could not run quarto ({e})")
                continue
            ext = {"html": ".html", "docx": ".docx", "pdf": ".pdf"}.get(f, "." + f)
            out = qmd.with_suffix(ext)
            if r.returncode == 0 and out.is_file():
                done.append(str(out))
                lines.append(f"{f}: rendered {out.name} ({out.stat().st_size // 1024} KB)")
            else:
                lines.append(f"{f}: quarto failed (exit {r.returncode}): " + (r.stderr or r.stdout).strip()[-400:].replace("\n", " "))
    status = "\n".join(lines)
    try:
        (qmd.parent / "report_status.txt").write_text(status + "\n", encoding="utf-8")
    except OSError:
        pass
    return {"rendered": done, "status": status, "quarto": q}
