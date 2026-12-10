"""The command catalogue, read from the real argument parser so it cannot drift from the code.

`build()` returns {command: {summary, options: [...]}} for every subcommand; `render()` turns that into docs/COMMANDS.md.
tools/gen_commands.py writes the file and tests/test_command_catalog.py fails when it is stale or a command has no help text.
"""
from __future__ import annotations

import argparse
import re

PIPE = r"\|"


class _Captured(Exception):
    def __init__(self, parser):
        super().__init__("captured")
        self.parser = parser


def get_parser() -> argparse.ArgumentParser:
    """Run the CLI's own setup and stop at parse_args, so the parser is exactly the one a user gets."""
    from . import cli
    real = argparse.ArgumentParser.parse_args

    def grab(self, *a, **k):
        raise _Captured(self)

    argparse.ArgumentParser.parse_args = grab
    try:
        cli.main(["prepare"])
    except _Captured as c:
        return c.parser
    finally:
        argparse.ArgumentParser.parse_args = real
    raise RuntimeError("could not capture the parser")


def _opt(a: argparse.Action) -> dict:
    positional = not a.option_strings
    flags = a.metavar or a.dest if positional else ", ".join(a.option_strings)
    if a.nargs == 0:
        kind = "flag"
    elif positional:
        kind = "positional"
    else:
        t = getattr(a, "type", None)
        kind = a.metavar or (getattr(t, "__name__", "") if t else "") or "text"
    d = a.default
    default = "" if d is None or d is False or d == argparse.SUPPRESS else str(d)
    return {"flags": flags, "kind": kind, "required": bool(getattr(a, "required", False)) or positional,
            "default": default, "help": " ".join((a.help or "").replace("%(default)s", default).split()),
            "choices": [str(c) for c in a.choices] if a.choices else []}


def build() -> dict:
    p = get_parser()
    sub = next(a for a in p._actions if isinstance(a, argparse._SubParsersAction))
    helps = {c.dest: (c.help or "") for c in sub._choices_actions}
    out = {}
    for name, sp in sorted(sub.choices.items()):
        opts = [_opt(a) for a in sp._actions if not isinstance(a, (argparse._HelpAction, argparse._SubParsersAction)) and a.dest != "cmd"]
        out[name] = {"summary": " ".join(helps.get(name, "").split()) or " ".join((sp.description or "").split()),
                     "options": opts, "subcommands": _nested(sp), "details": _details(sp)}
    return out


def _nested(sp) -> list:
    """The sub-subcommands of a command that has its own (`hpc init`, `share plan`, ...), each with its options."""
    inner = next((a for a in sp._actions if isinstance(a, argparse._SubParsersAction)), None)
    if inner is None:
        return []
    ih = {c.dest: (c.help or "") for c in inner._choices_actions}
    rows = []
    for n, s in inner.choices.items():
        rows.append({"name": n, "summary": " ".join(ih.get(n, "").split()) or " ".join((s.description or "").split()),
                     "options": [_opt(a) for a in s._actions if not isinstance(a, (argparse._HelpAction, argparse._SubParsersAction))]})
    return rows


def _details(sp) -> str:
    """Usage and exit codes, from the docstring of the command's own module (only for dedicated cli_*.py modules, whose docstring is about that command)."""
    import importlib
    f = (getattr(sp, "_defaults", {}) or {}).get("f")
    mod = getattr(f, "__module__", "") or ""
    leaf = mod.rsplit(".", 1)[-1]
    if not leaf.startswith("cli_") or leaf == "cli_extra":
        return (getattr(f, "__doc__", "") or "").strip() if f else ""
    return (importlib.import_module(mod).__doc__ or "").strip()


_GROUPS = [
    ("Set up and check", r"^(setup|doctor|install|env|preflight|check|selfcheck|app|wizard|web|serve|help|repro|hardware)"),
    ("Inputs and sample sheets", r"^(prepare|import|inputs|detect|metadata|samplesheet|demux|study|fetch|basespace|bs)"),
    ("Consensus and quality", r"^(consensus|qc|genome|ampliconclip|primer|isnv|posmap|nanopore|host|pathogen|negative|neg)"),
    ("Lineage, trees and evolution", r"^(lineage|nextclade|tree|phylo|clock|treetime|beast|bdsky|place|evolution|selection|hyphy|recomb|reassort|conservation|forecast|denovo|epitope|gpc)"),
    ("Epidemiology and models", r"^(epi|rt|nowcast|seir|transmission|cluster|serial|surveillance|model|benchmark|compare)"),
    ("Drug-target (AMR) and assays", r"^(amr|assay|catalog|curation|review|literature)"),
    ("Outputs, dashboards and sharing", r"^(dashboard|davt|report|export|publish|submit|share|drill|summar|quarto|sormas)"),
]


_EXTRA = {
    "Set up and check": "clean diagnose disk doctor fix hpc lock ops-selftest plan readiness runtime selftest support-bundle verify wsl desktop-icon demo baseline-lock".split(),
    "Inputs and sample sheets": "context ingest split-segments repair".split(),
    "Consensus and quality": "build-refs codon-align consensus-qc sample-stats read-benchmark read-sim simulate partial-genome run-yield".split(),
    "Lineage, trees and evolution": "auspice codetect discordance diversity dn-ds glyco-scan mantel structure vaccine-match haplotype-check haplotype-link haplotype-merge wastewater-check wastewater-deconvolve".split(),
    "Epidemiology and models": "cohort ct-mismatch onset-intervals variant-outcome cluster-link cluster-kmer".split(),
    "Drug-target (AMR) and assays": "curate-panel validation".split(),
    "Outputs, dashboards and sharing": "federated-summary fhir-export integration-export qreport submission-table training-table".split(),
}


def _group(name: str) -> str:
    for title, names in _EXTRA.items():
        if name in names:
            return title
    for title, pat in _GROUPS:
        if re.match(pat, name):
            return title
    return "Other commands"


def render(cat: dict) -> str:
    lines = ["# GenoSuv command reference", "",
             "<!-- generated by tools/gen_commands.py from the real argument parser; do not edit by hand -->", "",
             f"{len(cat)} commands. Every command also accepts `--pathogen <id>` (or the `GENOSUV_PATHOGEN` environment variable) to choose the pathogen profile, "
             "and `-h` for its own help. Run as `genosuv <command> [options]`.", ""]
    groups: dict = {}
    for n in cat:
        groups.setdefault(_group(n), []).append(n)
    order = [g for g, _ in _GROUPS] + ["Other commands"]
    lines += ["## Contents", ""]
    for g in order:
        if g in groups:
            lines.append(f"- **{g}**: " + ", ".join(f"[`{n}`](#{n})" for n in groups[g]))
    lines.append("")
    for g in order:
        if g not in groups:
            continue
        lines += [f"## {g}", ""]
        for n in groups[g]:
            c = cat[n]
            lines += [f'### <a id="{n}"></a>`genosuv {n}`', "", c["summary"] or "_No description._", ""]
            if c["options"]:
                lines += ["| Option | Takes | Default | What it does |", "|---|---|---|---|"]
                for o in c["options"]:
                    req = " (required)" if o["required"] else ""
                    ch = f" One of: {', '.join(o['choices'])}." if o["choices"] else ""
                    h = (o["help"] + ch).replace("|", PIPE) or "-"
                    dflt = f"`{o['default']}`" if o["default"] else ""
                    lines.append(f"| `{o['flags']}`{req} | {o['kind']} | {dflt} | {h} |")
                lines.append("")
            for s in c.get("subcommands", []):
                lines += [f'#### `genosuv {n} {s["name"]}`', "", s["summary"] or "_No description._", ""]
                if s["options"]:
                    lines += ["| Option | Takes | Default | What it does |", "|---|---|---|---|"]
                    for o in s["options"]:
                        req = " (required)" if o["required"] else ""
                        ch = f" One of: {', '.join(o['choices'])}." if o["choices"] else ""
                        h = (o["help"] + ch).replace("|", PIPE) or "-"
                        dflt = f"`{o['default']}`" if o["default"] else ""
                        lines.append(f"| `{o['flags']}`{req} | {o['kind']} | {dflt} | {h} |")
                    lines.append("")
            if c.get("details"):
                lines += ["<details><summary>Usage and exit codes</summary>", "", "```text", c["details"], "```", "", "</details>", ""]
    return "\n".join(lines).rstrip() + "\n"
