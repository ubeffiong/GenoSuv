"""Static wiring checks for the Nextflow sources (no Nextflow runtime needed).

Catches the mistakes that are cheap to find offline: unbalanced braces, processes included but undefined (or
defined but never called), wrong number of inputs at call sites, `.out.<name>` references to emits that do not
exist, and `params.<x>` used in the workflow but not declared in nextflow.config.
It is NOT a substitute for `nextflow run -preview`, which parses the DSL for real."""
from __future__ import annotations

import re
import sys
from pathlib import Path


def strip_comments_strings(src: str) -> str:
    """Remove // and /* */ comments while respecting '...', "..." and triple-quoted strings."""
    out, i, n = [], 0, len(src)
    while i < n:
        c = src[i]
        if src.startswith('"""', i) or src.startswith("'''", i):
            q = src[i:i + 3]
            j = src.find(q, i + 3)
            j = n if j < 0 else j + 3
            out.append(src[i:j])
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and src[j] != c:
                j += 2 if src[j] == "\\" else 1
            out.append(src[i:j + 1])
            i = j + 1
        elif src.startswith("//", i):
            while i < n and src[i] != chr(10):
                i += 1
        elif src.startswith("/*", i):
            j = src.find("*/", i + 2)
            i = n if j < 0 else j + 2
        else:
            out.append(c)
            i += 1
    return "".join(out)


def balanced(src: str):
    """Brace/paren balance outside of quotes (triple-quoted script bodies are dropped first)."""
    s = re.sub(r'"""(.*?)"""', lambda m: '"' + re.sub(r"[^\n]", " ", m.group(1)) + '"', src, flags=re.S)
    s = re.sub(r"'''(.*?)'''", "''", s, flags=re.S)
    s = re.sub(r'"(?:\\.|[^"\\\n])*"', '""', s)
    s = re.sub(r"'(?:\\.|[^'\\\n])*'", "''", s)
    stack, pairs = [], {")": "(", "}": "{", "]": "["}
    for n, line in enumerate(s.splitlines(), 1):
        for ch in line:
            if ch in "({[":
                stack.append((ch, n))
            elif ch in pairs:
                if not stack or stack[-1][0] != pairs[ch]:
                    return f"unbalanced '{ch}' at line {n}"
                stack.pop()
    return f"unclosed '{stack[-1][0]}' from line {stack[-1][1]}" if stack else None


def parse_processes(src: str) -> dict:
    procs = {}
    for m in re.finditer(r"(?m)^process\s+(\w+)\s*\{", src):
        start = m.end()
        depth, i = 1, start
        while depth and i < len(src):
            depth += {"{": 1, "}": -1}.get(src[i], 0)
            i += 1
        body = src[start:i - 1]
        inp = re.search(r"(?ms)^\s*input:\s*(.*?)(?=^\s*(?:output|script|exec|shell|when):)", body)
        out = re.search(r"(?ms)^\s*output:\s*(.*?)(?=^\s*(?:script|exec|shell|when):)", body)
        n_in = len([l for l in (inp.group(1).splitlines() if inp else []) if re.match(r"\s*(path|val|tuple|env|stdin)\b", l)])
        emits = re.findall(r"emit:\s*(\w+)", out.group(1)) if out else []
        procs[m.group(1)] = {"inputs": n_in, "emits": set(emits), "body": body}
    return procs


def split_args(s: str) -> list:
    args, depth, cur = [], 0, ""
    for ch in s:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            args.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        args.append(cur.strip())
    return args


def find_calls(src: str, names: set) -> list:
    calls = []
    for n in names:
        for m in re.finditer(rf"(?<![\w.]){n}\(", src):
            i, depth = m.end(), 1
            while depth and i < len(src):
                depth += {"(": 1, ")": -1}.get(src[i], 0)
                i += 1
            calls.append((n, split_args(src[m.end():i - 1]), src[:m.start()].count("\n") + 1))
    return calls


def lint(root: Path) -> list:
    wf = root / "workflows"
    problems = []
    mods = sorted((wf / "modules").glob("*.nf"))            # every module file: new optional modules are linted without editing this list
    files = [wf / "main.nf", *mods, wf / "nextflow.config"]
    texts = {}
    for f in files:
        if not f.exists():
            problems.append(f"missing file {f}")
            continue
        texts[f.name] = f.read_text()
        b = balanced(strip_comments_strings(texts[f.name]))
        if b:
            problems.append(f"{f.name}: {b}")
    if problems:
        return problems
    procs = {}
    for n in [m.name for m in mods]:
        procs.update(parse_processes(strip_comments_strings(texts[n])))
    main = strip_comments_strings(texts["main.nf"])
    included = set(re.findall(r"\b([A-Z][A-Z0-9_]+)\b", " ".join(re.findall(r"include\s*\{([^}]*)\}", main))))
    for n in sorted(included - set(procs)):
        problems.append(f"main.nf includes undefined process {n}")
    wfblock = main[main.index("workflow {"):]
    calls = find_calls(wfblock, included & set(procs))
    called = {c[0] for c in calls}
    for n in sorted(included - called):
        problems.append(f"{n} is included but never called")
    for n in sorted(set(procs) - included):
        problems.append(f"{n} is defined but not included in main.nf")
    for name, args, line in calls:
        if len(args) != procs[name]["inputs"]:
            problems.append(f"main.nf~{line}: {name} called with {len(args)} args but declares {procs[name]['inputs']} inputs")
    for proc, em in re.findall(r"\b([A-Z][A-Z0-9_]+)\.out\.(\w+)", wfblock):
        if proc in procs and em not in procs[proc]["emits"]:
            problems.append(f"main.nf references {proc}.out.{em} but {proc} has no such emit (has {sorted(procs[proc]['emits'])})")
    declared = set(re.findall(r"(?m)^\s{4}(\w+)\s*=", texts["nextflow.config"][texts["nextflow.config"].index("params {"):
                                                                          texts["nextflow.config"].index("process {")]))
    used = set()
    for n in ("main.nf", "processes.nf", "extras.nf"):
        used |= set(re.findall(r"\bparams\.(\w+)", strip_comments_strings(texts[n])))
    for p in sorted(used - declared - {"help"}):
        problems.append(f"params.{p} is used but not declared in nextflow.config")
    # every `genosuv <subcommand>` used in a script must exist in the CLI
    sys.path.insert(0, str(root))
    from genosuv.cli import main as _main  # noqa
    import argparse
    import genosuv.cli as cli
    parser_cmds = set()
    try:
        _main(["--help"])
    except SystemExit:
        pass
    cmds_in_cli = set(re.findall(r'sp\.add_parser\("([\w-]+)"', Path(cli.__file__).read_text()))
    extra = set(re.findall(r'add\("([\w-]+)"', (root / "genosuv" / "cli_extra.py").read_text()))
    known = cmds_in_cli | extra
    for f in (root / "genosuv").glob("cli_*.py"):      # the optional-module command files (cli_lineage_tools.py ...) register their own commands
        known |= set(re.findall(r'(?:sp\.add_parser|add)\("([\w-]+)"', f.read_text(encoding="utf-8")))
    for n in ("processes.nf", "extras.nf"):
        for sub in re.findall(r"genosuv\s+([a-z][\w-]+)", texts[n]):
            if sub not in known:
                problems.append(f"{n}: unknown genosuv subcommand '{sub}'")
    return problems


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
    probs = lint(root)
    for p in probs:
        print("LINT:", p)
    print("nf_lint:", "FAILED" if probs else "OK")
    sys.exit(1 if probs else 0)
