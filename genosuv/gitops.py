"""Git from the UI: initialise, stage, commit, branch, add a remote, pull and push, without typing git commands.

Design rules (this project handles patient-derived data, so the defaults are conservative):
  * git is always called with an argument LIST (never through a shell) and `GIT_TERMINAL_PROMPT=0` (no hidden prompts that hang);
  * a managed .gitignore block keeps run data, FASTQ/BAM/BCL, spreadsheets, logs and credentials out of the repository;
  * every commit is scanned first: patient-data-like files, secrets, and files over GitHub's 100 MB limit block the commit
    (patient data/secrets can only be overridden by typing an explicit sentence; the size limit cannot);
  * remote URLs may not contain embedded credentials (tokens in a URL end up in .git/config in plain text);
  * there is no force-push and no history rewriting here: destructive git operations stay on the command line;
  * output shown to the user is redacted for tokens.
Long operations (fetch, pull, push, clone, GitHub sign-in/repository creation) are returned as argument lists so the web server can
run them as jobs with a live log.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

OVERRIDE_SENTENCE = "I UNDERSTAND THIS MAY EXPOSE PATIENT DATA OR SECRETS"
MAX_FILE = 100 * 2**20
WARN_FILE = 20 * 2**20

SAFE_IGNORE = """# --- GenoSuv safety block (managed: keeps patient data, large raw files and credentials out of git) ---
runs/
work/
results/
.nextflow*
.genosuv/
__pycache__/
*.egg-info/
lassa_upload/bs.exe
lassa_upload/*.log
lassa_upload/*.txt
*.fastq
*.fastq.gz
*.fq
*.fq.gz
*.bam
*.bai
*.cram
*.crai
*.sam
*.bcf
*.csi
*.tbi
*.sra
*.fast5
*.pod5
*.paf
*.gfa
*.h5
*.npz
*.sqlite
*.ckp.gz
*.mldist
*.bionj
*.bcl
*.bcl.bgzf
*.cbcl
*.bgzf
*.vcf.gz
.env
*.pem
*.key
*.pfx
id_rsa*
id_ed25519*
.pytest_cache/
lassa_upload/
configs/params_*.json
# real metadata/sample sheets (synthetic test data under tests/data is allowed)
*Lassa*metadata*
*SampleSheet*.csv
*.xlsx
*.xls
metadata.clean.tsv
crosswalk.tsv
!tests/data/SampleSheet.csv
!tests/data/*.xlsx
# --- end GenoSuv safety block ---
"""

# A run folder holds patient-level data, so a repository of a RUN records only the run itself: its settings, the stage plan and the
# provenance of public records. Everything that can identify a person stays out: sequences and reads, alignments and trees (tip names are
# sample IDs), metadata, sample sheets and tables, line lists and exports, reports (they name samples), and Nextflow's own reports.
# The block is a deny-list at the END, so an allow line added above it can never let these through. Your own lines outside the block are yours.
RUNS_IGNORE = """# --- GenoSuv runs block (managed: a run's record only; nothing that can identify a person) ---
*
!*/
!.gitignore
!params_used.json
!run_state.json
!stage_plan.tsv
!**/stage_plan.tsv
!**/tree_input_status.tsv
!**/phylo_signal_status.tsv
!**/fetch.json
!**/context.json
# >>> your rules (edited in GenoSuv: they apply after the list above and before the never-list below)
# <<< your rules
# never, whatever is allowed above:
*.fasta
*.fasta.gz
*.fa
*.fa.gz
*.fna
*.faa
*.gb
*.gbk
*.fastq
*.fastq.gz
*.fq
*.fq.gz
*.bam
*.bai
*.cram
*.sam
*.bcl
*.cbcl
*.vcf
*.vcf.gz
*.bcf
*.crai
*.csi
*.tbi
*.sra
*.fast5
*.pod5
*.paf
*.gfa
*.h5
*.npz
*.sqlite
*.db
*.ckp.gz
*.mldist
*.bionj
*.gz
*.zip
*.tar
*.tgz
*.aln
*.nwk
*.treefile
*.newick
*.xlsx
*.xls
*.html
*.pdf
*sample*sheet*
*metadata*
*crosswalk*
*sample_table*
*line*list*
*sormas*
*dhis2*
*public_release*
prepare/
reads/
consensus/
work/
nfwork/
tmp/
**/tmp/
**/04_consensus/
**/pipeline_info/
.nextflow*
.env
*.pem
*.key
*.pfx
id_rsa*
id_ed25519*
# --- end GenoSuv runs block ---
"""
RUNS_MARKER = "GenoSuv runs block"
USER_BEGIN = "# >>> your rules"
USER_END = "# <<< your rules"
PROGRAM_ROOT = Path(__file__).resolve().parent.parent

# what must never be committed from a run repository (checked on what is staged, whatever the .gitignore says)
HEAVY_PATTERN = (re.compile(r"\.(bam|bai|cram|crai|sam|bcf|csi|tbi|sra|fast5|pod5|paf|gfa|h5|npz|sqlite|ckp\.gz|mldist|bionj)$", re.I),
                 "a heavy alignment, signal or assembly file (a rerun re-creates it)")
MAX_RUN_FILE = 5 * 2**20                  # a run's record is small: anything bigger is data, not a record

RUN_DATA_PATTERNS = [
    (re.compile(r"\.(fastq|fq|bam|cram|sam|bcl|cbcl|bgzf|bcf)(\.gz|\.bgzf)?$", re.I), "raw sequencing data"),
    (re.compile(r"\.(fasta|fa|fna|faa|gb|gbk)(\.gz)?$", re.I), "sequences (they carry sample names)"),
    (re.compile(r"\.vcf(\.gz)?$", re.I), "variant calls (can identify a person)"),
    (re.compile(r"\.(aln|nwk|newick|treefile)$", re.I), "an alignment or tree (its names are sample IDs)"),
    (re.compile(r"\.(xlsx|xls)$", re.I), "spreadsheet (may hold patient information)"),
    (re.compile(r"sample[ _-]?sheet|metadata|crosswalk|sample_table|line[ _-]?list|sormas|dhis2|public_release", re.I), "sample or patient table"),
    (re.compile(r"(^|/)(prepare|reads|consensus|work|nfwork|tmp|pipeline_info|04_consensus)/"), "run data folder"),
    (re.compile(r"\.(html|pdf)$", re.I), "a report (it names samples)"),
]

DATA_PATTERNS = [
    (re.compile(r"\.(fastq|fq|bam|cram|sam|bcl|cbcl|bgzf|bcf)(\.gz|\.bgzf)?$", re.I), "raw sequencing data"),
    (re.compile(r"\.vcf(\.gz)?$", re.I), "variant calls (can identify a person)"),
    (re.compile(r"(^|/)(runs|work|results)/"), "run output folder (patient-level data)"),
    (re.compile(r"(^|/)\.genosuv/"), "GenoSuv working data"),
    (re.compile(r"sample[ _-]?sheet", re.I), "sample sheet (sample identifiers)"),
    (re.compile(r"metadata.*\.(xlsx|xls|csv|tsv)$", re.I), "metadata workbook (patient information)"),
    (re.compile(r"\.(xlsx|xls)$", re.I), "spreadsheet (may hold patient information)"),
]
SECRET_PATTERNS = [
    (re.compile(r"\.(pem|key|pfx|p12)$", re.I), "private key / certificate file"),
    (re.compile(r"(^|/)\.env(\.|$)", re.I), "environment file with secrets"),
    (re.compile(r"(^|/)(id_rsa|id_ed25519|credentials)", re.I), "credentials file"),
    (re.compile(r"\.basespace"), "BaseSpace login configuration"),
    (re.compile(r"\.(exe|dll)$", re.I), "Windows binary (not source code)"),
]
SECRET_CONTENT = [
    (re.compile(r"ghp_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{30,}|gho_[A-Za-z0-9]{30,}"), "GitHub token"),
    (re.compile(r"AKIA[0-9A-Z]{16}"), "AWS access key"),
    (re.compile(r"-----BEGIN (RSA |OPENSSH |EC |DSA )?PRIVATE KEY-----"), "private key"),
    (re.compile(r"xox[baprs]-[A-Za-z0-9-]{10,}"), "Slack token"),
    (re.compile(r"(?i)(access[_-]?token|api[_-]?key|secret)\s*[:=]\s*['\"]?[A-Za-z0-9_\-]{24,}"), "access token or key"),
]
# Content that identifies people. The scan previously looked only for secrets, so a TSV of
# patient rows with no token in it passed straight through.
IDENTIFIER_CONTENT = [
    (re.compile(r"(?im)^.*\b(patient[_ ]?name|full[_ ]?name|surname|first[_ ]?name|next[_ ]?of[_ ]?kin|"
                r"telephone|mobile[_ ]?number|home[_ ]?address|national[_ ]?id|hospital[_ ]?number|"
                r"date[_ ]?of[_ ]?birth)\b.*$"), "a column of direct patient identifiers"),
    (re.compile(r"(?i)(?<![0-9])(?:\+?234|0)[789][01]\d{8}(?![0-9])"), "what looks like a Nigerian phone number"),
    (re.compile(r"(?im)^.*\b(ct_gpc|ct_l|onset_date|collection_date)\b.*$"),
     "patient-level laboratory/clinical columns"),
]

TOKEN_RE = re.compile(r"(?i)(ghp_|gho_|github_pat_)[A-Za-z0-9_]+|(?<=://)[^/@\s:]+:[^/@\s]+@|(?<=://)[A-Za-z0-9_\-]{20,}@")


class GitError(RuntimeError):
    pass


def redact(text: str) -> str:
    return TOKEN_RE.sub("<redacted>@" if False else "<redacted>", text or "")


def find_git() -> str | None:
    p = shutil.which("git")
    if p:
        return p
    for c in (r"C:\Program Files\Git\cmd\git.exe", r"C:\Program Files (x86)\Git\cmd\git.exe", "/usr/bin/git", "/usr/local/bin/git"):
        if Path(c).exists():
            return c
    return None


def find_gh() -> str | None:
    p = shutil.which("gh")
    if p:
        return p
    for c in (r"C:\Program Files\GitHub CLI\gh.exe", "/usr/bin/gh", "/usr/local/bin/gh"):
        if Path(c).exists():
            return c
    return None


def _env() -> dict:
    e = dict(os.environ)
    e["GIT_TERMINAL_PROMPT"] = "0"          # never wait on a hidden terminal prompt
    e["LC_ALL"] = "C"
    e.pop("GIT_ASKPASS", None)
    return e


def run(repo: str | Path | None, *args, timeout: int = 120, check: bool = True, input_text: str | None = None) -> subprocess.CompletedProcess:
    git = find_git()
    if not git:
        raise GitError("git is not installed (use Set up this computer > Git)")
    # A repository directory is attacker-controllable input (the user can point the UI at any
    # folder, and a .git/config there can name a program to run). These -c options disable the
    # config knobs that turn "reading a repository" into "executing its contents".
    safe = ["-c", "core.fsmonitor=false", "-c", "core.hooksPath=" + os.devnull,
            "-c", "protocol.ext.allow=never", "-c", "protocol.file.allow=user",
            "-c", "core.askPass=", "-c", "credential.helper=",
            "-c", "uploadpack.packObjectsHook=",
            "-c", "core.sshCommand=ssh -o BatchMode=yes"]
    cmd = [git] + safe + (["-C", str(repo)] if repo else []) + [str(a) for a in args]
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, errors="replace", timeout=timeout, env=_env(), input=input_text,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    except subprocess.TimeoutExpired:
        raise GitError("git took too long and was stopped")
    if check and p.returncode != 0:
        msg = redact((p.stderr or p.stdout).strip())
        if "dubious ownership" in msg:
            msg += "\nHint: the folder belongs to another user. Run once:  git config --global --add safe.directory <folder>"
        raise GitError(msg[:1500] or f"git {args[0]} failed (exit {p.returncode})")
    return p


# ---------------------------------------------------------------- validation
def valid_remote_url(url: str) -> str:
    u = (url or "").strip()
    if not u or re.search(r"\s", u) or u.startswith("-"):
        raise ValueError("enter the repository address (for example https://github.com/your-org/your-repo.git)")
    if re.match(r"^[a-z]+::", u) or u.lower().startswith(("ext:", "file:")):
        raise ValueError("that kind of address is not allowed")
    if re.match(r"^https?://[^/]*@", u):
        raise ValueError("do not put a user name, password or token in the address (it would be stored in plain text). "
                         "Sign in with the Sign-in button instead.")
    if re.match(r"^https://[A-Za-z0-9.-]+(:\d+)?/[\w.~/%-]+$", u) or re.match(r"^git@[A-Za-z0-9.-]+:[\w.~/-]+$", u) \
            or re.match(r"^ssh://git@[A-Za-z0-9.-]+(:\d+)?/[\w.~/-]+$", u):
        return u
    if re.match(r"^http://", u):
        raise ValueError("use https:// (plain http sends your sign-in unencrypted)")
    p = Path(u)
    if p.is_absolute() and p.exists():                       # a local or shared-drive bare repository
        return str(p)
    raise ValueError("that does not look like a git repository address (https://..., git@host:org/repo.git, or an existing local folder)")


def valid_branch(name: str) -> str:
    n = (name or "").strip()
    if not re.match(r"^(?!-)[A-Za-z0-9][A-Za-z0-9._/-]{0,100}$", n) or ".." in n or n.endswith((".lock", "/", ".")):
        raise ValueError("branch names use letters, numbers, . _ - / and cannot start with - or contain ..")
    return n


def valid_repo(path: str, allowed_roots=None) -> Path:
    """Validate a repository folder, optionally confining it to allowed roots.

    The UI passes the workspace as the allowed root: a repository elsewhere on the machine is
    outside what the user asked GenoSuv to manage, and opening an arbitrary folder as a git
    repository means reading a .git/config that somebody else may have written."""
    p = Path((path or "").strip().strip('"'))
    if not p.is_absolute():
        raise ValueError("give the full path of the folder")
    if not p.is_dir():
        raise ValueError("that folder does not exist")
    p = Path(os.path.realpath(p))
    if allowed_roots:
        roots = [Path(os.path.realpath(r)) for r in allowed_roots if r]
        if not any(p == r or r in p.parents for r in roots):
            raise ValueError("that folder is outside the GenoSuv working folder; "
                             "choose a folder inside it, or change the working folder first")
    return p


# ---------------------------------------------------------------- status
def info(repo: str | Path) -> dict:
    out: dict = {"installed": bool(find_git()), "gh": bool(find_gh()), "repo": str(repo), "is_repo": False, "files": [], "remotes": [],
                 "branch": None, "upstream": None, "ahead": 0, "behind": 0, "user": {}, "last": None, "state": ""}
    if not out["installed"]:
        return out
    out["version"] = run(None, "--version", check=False).stdout.strip().replace("git version ", "")
    out["kind"] = default_kind(repo)             # what a new repository here would be; an existing one reports what it is, below
    top = run(repo, "rev-parse", "--show-toplevel", check=False)
    cfg_name = run(repo, "config", "user.name", check=False).stdout.strip()
    cfg_mail = run(repo, "config", "user.email", check=False).stdout.strip()
    out["user"] = {"name": cfg_name, "email": cfg_mail}
    if top.returncode != 0:
        return out
    # A folder INSIDE another repository (a run folder under the program checkout, or a working folder under your home folder when that is a
    # repository) is not a repository of its own: git would silently act on the outer one. Say so, so it can be started as its own.
    if os.path.normcase(os.path.realpath(top.stdout.strip())) != os.path.normcase(os.path.realpath(repo)):
        out["inside"] = top.stdout.strip()
        return out
    out["is_repo"] = True
    out["kind"] = repo_kind(repo)
    out["root"] = top.stdout.strip()
    # 'normal' reports an untracked DIRECTORY once; 'all' walked every file inside it, so a
    # polled status recursed through runs/ (hundreds of thousands of files) every few seconds.
    st = run(repo, "status", "--porcelain=v2", "--branch", "--untracked-files=normal", "-z", check=False)
    recs = st.stdout.split("\0")
    i = 0
    files = []
    while i < len(recs):
        r = recs[i]
        i += 1
        if not r:
            continue
        if r.startswith("# branch.head "):
            out["branch"] = r.split(" ", 2)[2]
        elif r.startswith("# branch.upstream "):
            out["upstream"] = r.split(" ", 2)[2]
        elif r.startswith("# branch.ab "):
            m = re.match(r"# branch\.ab \+(\d+) -(\d+)", r)
            out["ahead"], out["behind"] = int(m[1]), int(m[2])
        elif r.startswith("# branch.oid") and r.endswith("(initial)"):
            out["no_commits"] = True
        elif r[0] == "1":
            p = r.split(" ", 8)
            files.append({"path": p[8], "x": p[1][0], "y": p[1][1]})
        elif r[0] == "2":
            p = r.split(" ", 9)
            files.append({"path": p[9], "x": p[1][0], "y": p[1][1], "from": recs[i] if i < len(recs) else ""})
            i += 1
        elif r[0] == "u":
            p = r.split(" ", 10)
            files.append({"path": p[10], "x": "U", "y": "U", "conflict": True})
        elif r[0] == "?":
            files.append({"path": r[2:], "x": "?", "y": "?"})
    for f in files:
        f["staged"] = f["x"] not in (".", "?")
        f["unstaged"] = f["y"] not in (".",) and f["x"] != "?"
        f["untracked"] = f["x"] == "?"
    out["files"] = files[:1000]
    out["n_files"] = len(files)
    for line in run(repo, "remote", "-v", check=False).stdout.splitlines():
        m = re.match(r"(\S+)\s+(\S+)\s+\((fetch|push)\)", line)
        if m and m[3] == "fetch":
            out["remotes"].append({"name": m[1], "url": redact(m[2])})
    last = run(repo, "log", "-1", "--format=%h%x09%s%x09%an%x09%ar", check=False)
    if last.returncode == 0 and last.stdout.strip():
        h, s, a, w = (last.stdout.strip().split("\t") + ["", "", "", ""])[:4]
        out["last"] = {"hash": h, "subject": s, "author": a, "when": w}
    gd = Path(out["root"]) / ".git"
    out["state"] = ("merging" if (gd / "MERGE_HEAD").exists() else "rebasing" if (gd / "rebase-merge").exists() or (gd / "rebase-apply").exists() else "")
    return out


def log(repo, n: int = 30) -> list[dict]:
    """Recent commits, newest first, with what the history view colours and shows on hover (after PlasBench's version):
    head (the commit you are on), pushed (on a remote) or local only, merge commits, and branch/tag labels. Also each commit's message body and
    how much it changed (files, lines added, lines removed) for the hover text."""
    fmt = "%x1e%H%x1f%h%x1f%s%x1f%an%x1f%ae%x1f%ar%x1f%aI%x1f%P%x1f%D%x1f%b"
    p = run(repo, "log", f"-{max(1, min(int(n), 500))}", "--shortstat", f"--format={fmt}", check=False)
    local = set(run(repo, "rev-list", "HEAD", "--not", "--remotes", check=False).stdout.split())
    has_remote = bool(run(repo, "remote", check=False).stdout.strip())
    head = run(repo, "rev-parse", "HEAD", check=False).stdout.strip()
    stat_rx = re.compile(r"(\d+) files? changed(?:, (\d+) insertions?\(\+\))?(?:, (\d+) deletions?\(-\))?")
    rows = []
    for rec in p.stdout.split("\x1e"):
        if not rec.strip():
            continue
        h, s, subj, a, mail, w, iso, parents, refs, tail = (rec.split("\x1f") + [""] * 10)[:10]
        m = None
        for m in stat_rx.finditer(tail):                      # the shortstat line follows the message: take the last one, then cut it off the message
            pass
        body = (tail[:m.start()] if m else tail).strip()
        if len(body) > 700:
            body = body[:700].rstrip() + "…"
        par = parents.split()
        rows.append({"hash": h.strip(), "short": s, "subject": subj, "author": a, "email": mail, "when": w, "date": iso,
                     "parents": par, "merge": len(par) > 1, "head": h.strip() == head,
                     "refs": [r.strip() for r in refs.split(",") if r.strip()],
                     "pushed": has_remote and h.strip() not in local, "has_remote": has_remote,
                     "body": body, "files": int(m.group(1)) if m else None, "added": int(m.group(2) or 0) if m else None, "deleted": int(m.group(3) or 0) if m else None})
    return rows


def file_state(repo, path: str) -> dict:
    """One file's state, cheaply (for a diff tab): {changed, staged, unstaged, untracked}."""
    rel = _inside(repo, path)
    out = run(repo, "status", "--porcelain=v1", "--untracked-files=all", "--", rel, check=False).stdout
    line = next((l for l in out.splitlines() if l.strip()), "")
    if not line:
        return {"changed": False, "staged": False, "unstaged": False, "untracked": False}
    x, y = line[0], line[1]
    return {"changed": True, "untracked": x == "?", "staged": x not in (" ", "?"), "unstaged": (y != " " and x != "?") or x == "?"}


def commit_detail(repo, rev: str, limit: int = 400_000) -> dict:
    """One commit for its own tab: who, when, message, parents, labels, the files it changed and its patch (redacted)."""
    r = (rev or "").strip()
    if not re.match(r"^[0-9a-fA-F]{4,40}$", r):
        raise ValueError("not a commit id")
    meta = run(repo, "show", "-s", "--format=%H%x00%h%x00%an%x00%ae%x00%aI%x00%ar%x00%P%x00%D%x00%s%x00%b", r, check=False)
    if meta.returncode != 0:
        raise ValueError("no such commit")
    f = (meta.stdout.split("\0") + [""] * 10)[:10]
    names = run(repo, "show", "--no-color", "--format=", "--name-status", "-M", r, check=False).stdout
    files_ = []
    for line in names.splitlines():
        parts = line.split("\t")
        if len(parts) >= 2:
            files_.append({"status": parts[0][:1], "path": parts[-1], "from": parts[1] if len(parts) > 2 else ""})
    patch_text = run(repo, "show", "--no-color", "--no-ext-diff", "--format=", "--patch", "-M", r, check=False).stdout
    local = set(run(repo, "rev-list", "HEAD", "--not", "--remotes", check=False).stdout.split())
    return {"hash": f[0], "short": f[1], "author": f[2], "email": f[3], "date": f[4], "when": f[5],
            "parents": f[6].split(), "refs": [x.strip() for x in f[7].split(",") if x.strip()], "subject": f[8],
            "body": f[9].strip(), "files": files_, "pushed": f[0] not in local,
            "patch": redact(patch_text[:limit] + ("\n... (truncated)" if len(patch_text) > limit else ""))}


def files(repo, limit: int = 5000) -> dict:
    """The files git tracks in this repository (read-only `git ls-files`), at most `limit` of them."""
    p = run(repo, "ls-files", "-z", check=False)
    names = [n for n in p.stdout.split("\0") if n]
    return {"files": names[:limit], "total": len(names), "truncated": len(names) > limit}


def branches(repo) -> list[dict]:
    p = run(repo, "branch", "--format=%(HEAD)%09%(refname:short)%09%(upstream:short)", check=False)
    return [{"current": l[0] == "*", "name": l.split("\t")[1], "upstream": (l.split("\t") + [""])[2]} for l in p.stdout.splitlines() if "\t" in l]


def diff(repo, path: str, staged: bool = False, limit: int = 200_000) -> str:
    rel = _inside(repo, path)
    # --no-ext-diff: a repository's own config must not choose a program to run here
    args = ["diff", "--no-color", "--no-ext-diff"] + (["--cached"] if staged else []) + ["--", rel]
    p = run(repo, *args, check=False)
    text = p.stdout
    if not text and not staged:                      # untracked file: show it as an addition
        f = Path(repo) / rel
        if f.is_file() and f.stat().st_size < limit:
            try:
                text = "".join("+" + l for l in f.read_text(encoding="utf-8").splitlines(True))
            except UnicodeDecodeError:
                text = "(binary file)"
    return redact(text[:limit] + ("\n... (truncated)" if len(text) > limit else ""))


def _inside(repo, path: str) -> str:
    base = Path(os.path.realpath(repo))
    t = Path(os.path.realpath(base / path))
    if t != base and base not in t.parents:
        raise ValueError("that file is outside the repository")
    return str(t.relative_to(base)).replace("\\", "/")


# ---------------------------------------------------------------- operations
def repo_kind(repo) -> str:
    """'runs' for a repository of one run (the managed runs block), else 'program'."""
    try:
        return "runs" if RUNS_MARKER in (Path(repo) / ".gitignore").read_text(encoding="utf-8") else "program"
    except OSError:
        return "program"


def default_kind(repo) -> str:
    """What a new repository here should be: 'program' inside the GenoSuv source folder, 'runs' anywhere else (a run folder)."""
    try:
        r = Path(os.path.realpath(repo))
        root = Path(os.path.realpath(PROGRAM_ROOT))
        return "program" if r == root or root in r.parents else "runs"
    except OSError:
        return "runs"


def ensure_gitignore(repo, kind: str = "program") -> bool:
    """Add the managed block for this kind of repository if missing. Returns True if the file changed."""
    gi = Path(repo) / ".gitignore"
    cur = gi.read_text(encoding="utf-8") if gi.exists() else ""
    marker, block = (RUNS_MARKER, RUNS_IGNORE) if kind == "runs" else ("GenoSuv safety block", SAFE_IGNORE)
    if marker in cur:
        return False
    if kind == "runs":                                                  # the rules already in the file move into the block's own place for them
        gi.write_text(_runs_block(cur.replace("\r\n", "\n").strip("\n")), encoding="utf-8")
        return True
    gi.write_text((cur.rstrip("\n") + "\n\n" if cur.strip() else "") + block, encoding="utf-8")
    return True


def init(repo, branch: str = "main", first_commit: bool = False, message: str = "Initial commit", kind: str = "program") -> dict:
    repo = valid_repo(str(repo))
    branch = valid_branch(branch)
    if run(repo, "rev-parse", "--is-inside-work-tree", check=False).returncode == 0 and (repo / ".git").exists():
        raise GitError("this folder is already a git repository")
    run(repo, "init", "-b", branch)
    if kind not in ("program", "runs"):
        raise GitError("unknown kind of repository")
    changed = ensure_gitignore(repo, kind)
    res = {"initialised": True, "gitignore_updated": changed, "kind": kind}
    if first_commit:
        run(repo, "add", "-A")
        res.update(commit(repo, message))
    return res


def set_identity(repo, name: str, email: str, scope: str = "local"):
    name, email = (name or "").strip(), (email or "").strip()
    if not name or not re.match(r"^[^@\s]+@[^@\s]+\.[^@\s]+$", email):
        raise ValueError("enter your name and a valid e-mail address")
    if scope not in ("local", "global"):
        raise ValueError("scope must be local or global")
    run(repo if scope == "local" else None, "config", f"--{scope}", "user.name", name)
    run(repo if scope == "local" else None, "config", f"--{scope}", "user.email", email)


def stage(repo, paths: list[str] | None):
    """paths None or ['.'] => everything; otherwise those files (each must be inside the repo)."""
    ensure_gitignore(repo) if not (Path(repo) / ".gitignore").exists() else None
    if not paths:
        run(repo, "add", "-A")
    else:
        run(repo, "add", "--", *[_inside(repo, p) for p in paths])


def unstage(repo, paths: list[str] | None):
    has_head = run(repo, "rev-parse", "--verify", "HEAD", check=False).returncode == 0
    targets = [_inside(repo, p) for p in paths] if paths else ["."]
    if has_head:
        run(repo, "reset", "-q", "HEAD", "--", *targets)
    else:
        run(repo, "rm", "-r", "--cached", "-q", "--", *targets, check=False)


def scan_staged(repo) -> list[dict]:
    """Findings for what is currently staged: [{path, level: block|warn, kind: data|secret|size, why}]."""
    p = run(repo, "diff", "--cached", "--name-only", "-z", "--diff-filter=ACMR", check=False)
    findings = []
    is_runs = repo_kind(repo) == "runs"
    patterns = [HEAVY_PATTERN] + (RUN_DATA_PATTERNS if is_runs else DATA_PATTERNS)
    for rel in [x for x in p.stdout.split("\0") if x]:
        norm = rel.replace("\\", "/")
        f = Path(repo) / rel
        exempt = norm.startswith("tests/data/")
        if not exempt:
            for pat, why in patterns:
                if pat.search(norm):
                    findings.append({"path": rel, "level": "block", "kind": "data", "why": why}); break
        for pat, why in SECRET_PATTERNS:
            if pat.search(norm):
                findings.append({"path": rel, "level": "block", "kind": "secret", "why": why}); break
        try:
            size = f.stat().st_size
        except OSError:
            continue
        if size > MAX_FILE:
            findings.append({"path": rel, "level": "block", "kind": "size", "why": f"{size / 2**20:.0f} MB: over GitHub's 100 MB limit (cannot be overridden)"})
        elif is_runs and size > MAX_RUN_FILE:
            findings.append({"path": rel, "level": "block", "kind": "size", "why": f"{size / 2**20:.0f} MB is too big for a run record (over {MAX_RUN_FILE // 2**20} MB: that is data, not a record; cannot be overridden)"})
        elif size > WARN_FILE:
            findings.append({"path": rel, "level": "warn", "kind": "size", "why": f"{size / 2**20:.0f} MB is large for a source repository"})
        if size <= 1_000_000 and f.suffix.lower() in (".py", ".md", ".txt", ".json", ".yml", ".yaml", ".toml", ".cfg", ".ini", ".sh", ".ps1", ".nf", ".html", ".js", ".csv", ".tsv", ".env", ""):
            try:
                text = f.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            hit = False
            for pat, why in SECRET_CONTENT:
                if pat.search(text):
                    findings.append({"path": rel, "level": "block", "kind": "secret", "why": f"looks like it contains a {why}"})
                    hit = True
                    break
            if hit:
                continue
            for pat, why in IDENTIFIER_CONTENT:
                if pat.search(text):
                    findings.append({"path": rel, "level": "block", "kind": "patient_data",
                                     "why": f"contains {why}"})
                    break
    return findings


AI_ATTRIBUTION = re.compile(
    r"^\s*(?:co-authored-by:.*(?:claude|anthropic|copilot|chatgpt|openai|gemini|gpt-|llm)|"
    r"(?:\U0001F916\s*)?generated with .*(?:claude|copilot|chatgpt|codex|cursor|ai)\b|"
    r"assisted-by:.*|signed-off-by:.*\b(?:claude|anthropic|copilot|chatgpt)\b).*$",
    re.IGNORECASE)


def strip_ai_attribution(message: str) -> str:
    """Remove AI co-author / 'generated with' trailers.

    Project rule (CONTRIBUTING.md): no AI model is ever recorded as an author or co-author of this
    repository, whatever tool produced the message."""
    kept = [l for l in (message or "").splitlines() if not AI_ATTRIBUTION.match(l)]
    while kept and not kept[-1].strip():
        kept.pop()
    return "\n".join(kept).strip()


def commit(repo, message: str, override: str = "") -> dict:
    ensure_gitignore(repo)          # the safety block is re-checked on every commit, not only at init
    msg = strip_ai_attribution(message)
    if not msg:
        raise ValueError("write a commit message")
    if run(repo, "diff", "--cached", "--quiet", check=False).returncode == 0:
        raise GitError("nothing is staged: stage some changes first")
    findings = scan_staged(repo)
    blocks = [f for f in findings if f["level"] == "block"]
    hard = [f for f in blocks if f["kind"] == "size"]
    if hard:
        raise GitError("commit blocked: " + "; ".join(f"{f['path']} ({f['why']})" for f in hard))
    if blocks and override != OVERRIDE_SENTENCE:
        raise GitError("commit blocked to protect patient data and secrets: " + "; ".join(f"{f['path']} ({f['why']})" for f in blocks[:8])
                       + ". Unstage these files, or add them to .gitignore. (To commit them anyway you must type the confirmation sentence.)")
    if not run(repo, "config", "user.name", check=False).stdout.strip() or not run(repo, "config", "user.email", check=False).stdout.strip():
        raise GitError("git does not know who you are yet: save your name and e-mail first")
    run(repo, "commit", "-m", msg)
    h = run(repo, "rev-parse", "--short", "HEAD").stdout.strip()
    return {"committed": h, "warnings": [f for f in findings if f["level"] == "warn"], "overridden": bool(blocks)}


def create_branch(repo, name: str, switch: bool = True):
    n = valid_branch(name)
    run(repo, "check-ref-format", "--branch", n)
    run(repo, "switch", "-c", n) if switch else run(repo, "branch", n)


def checkout(repo, name: str):
    n = valid_branch(name)
    if any(f["staged"] or f["unstaged"] for f in info(repo)["files"] if not f["untracked"]):
        raise GitError("you have uncommitted changes: commit them first (switching branches could overwrite them)")
    run(repo, "switch", n)


def set_remote(repo, name: str, url: str):
    n = valid_branch(name or "origin")
    u = valid_remote_url(url)
    if run(repo, "remote", "get-url", n, check=False).returncode == 0:
        run(repo, "remote", "set-url", n, u)
    else:
        run(repo, "remote", "add", n, u)


def remove_remote(repo, name: str):
    run(repo, "remote", "remove", valid_branch(name))


# ---------------------------------------------------------------- long operations: argument lists for the job engine
# Config knobs that turn "run git in this folder" into "run what the folder says". run() already
# sets them; the long-running network operations built by argv() ran without them, so a hostile
# .git/config (core.fsmonitor, hooks, an ext:: transport) was honoured on fetch/pull/push/clone.
# The credential helper and ssh settings are deliberately left alone: pushing needs them.
SAFE_NET = ["-c", "core.fsmonitor=false", "-c", "core.hooksPath=" + os.devnull,
            "-c", "protocol.ext.allow=never", "-c", "uploadpack.packObjectsHook="]


def argv(op: str, repo, **kw) -> list[str]:
    git = find_git()
    if op in ("fetch", "pull", "push"):
        if not git:
            raise GitError("git is not installed")
        i = info(repo)
        if not i["is_repo"]:
            raise GitError("this folder is not a git repository yet")
        if not i["remotes"]:
            raise GitError("no remote is set: add the repository address first")
        if op == "push":
            if i.get("no_commits"):
                raise GitError("there is nothing to push: make a commit first")
            remote = kw.get("remote") or (i["remotes"][0]["name"])
            branch = i["branch"]
            if not branch or branch == "(detached)":
                raise GitError("you are not on a branch")
            return [git, *SAFE_NET, "-C", str(repo), "push"] + ([] if i["upstream"] else ["-u", remote, branch])
        if op == "pull":
            return [git, *SAFE_NET, "-C", str(repo), "pull", "--ff-only"]
        return [git, *SAFE_NET, "-C", str(repo), "fetch", "--all", "--prune"]
    if op == "clone":
        url = valid_remote_url(kw["url"])
        dest = Path(kw["dest"])
        if not dest.is_absolute():
            raise ValueError("give the full path of the folder to clone into")
        if dest.exists() and any(dest.iterdir()):
            raise ValueError("the destination folder is not empty")
        return [git, *SAFE_NET, "clone", "--", url, str(dest)]
    gh = find_gh()
    if op == "gh_login":
        if not gh:
            raise GitError("GitHub CLI is not installed (Set up this computer > GitHub CLI)")
        return [gh, "auth", "login", "--web", "--hostname", "github.com", "--git-protocol", "https"]
    if op == "gh_setup_git":
        return [gh, "auth", "setup-git"]
    if op == "gh_create":
        if not gh:
            raise GitError("GitHub CLI is not installed")
        name = (kw.get("name") or "").strip()
        if not re.match(r"^([A-Za-z0-9-]{1,39}/)?[A-Za-z0-9._-]{1,100}$", name):
            raise ValueError("repository name: letters, numbers, . _ - (optionally owner/name)")
        vis = "--public" if kw.get("visibility") == "public" else "--private"
        return [gh, "repo", "create", name, vis, "--source", str(repo), "--remote", "origin"]
    raise ValueError("unknown git operation")


def show(repo, rev: str, limit: int = 200_000) -> str:
    """A commit's message, file list and patch (for the history view)."""
    r = (rev or "").strip()
    if not re.match(r"^[0-9a-fA-F]{4,40}$", r):
        raise ValueError("not a commit id")
    p = run(repo, "show", "--no-color", "--stat", "--patch", "--format=%H%n%an <%ae>%n%ad%n%n%s%n%n%b", r, check=False)
    t = p.stdout
    return redact(t[:limit] + ("\n... (truncated)" if len(t) > limit else ""))


def gh_logged_in() -> bool:
    gh = find_gh()
    if not gh:
        return False
    try:
        return subprocess.run([gh, "auth", "status"], capture_output=True, timeout=30, env=_env(),
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


MAX_VIEW = 2 * 2**20


def read_file(repo, path: str) -> dict:
    """A file inside the repository for a tab: {name, path, size, truncated, kind: table|text, text}. Refuses files that may hold a secret
    and files that are not text, so the viewer never shows a key or a binary dump."""
    rel = _inside(repo, path)
    f = Path(os.path.realpath(repo)) / rel
    if not f.is_file():
        raise ValueError("no such file")
    for pat, why in SECRET_PATTERNS:
        if pat.search(rel):
            raise ValueError(f"not shown: it may hold a secret ({why}). Open it in your editor if you need it")
    size = f.stat().st_size
    with open(f, "rb") as fh:
        raw = fh.read(MAX_VIEW)
    if b"\0" in raw[:8192]:
        raise ValueError("not shown: this is not a text file")
    text = raw.decode("utf-8", errors="replace").replace("\r\n", "\n")
    return {"name": f.name, "path": str(f), "size": size, "truncated": size > MAX_VIEW, "text": redact(text),
            "kind": "table" if f.suffix.lower() in (".tsv", ".csv") else "text"}


# ---------------------------------------------------------------- the .gitignore the user may edit
BLOCK_START = re.compile(r"^# --- GenoSuv (safety|runs) block")
BLOCK_END = re.compile(r"^# --- end GenoSuv (safety|runs) block")
MAX_IGNORE = 64 * 1024
# a rule that would let these back in (the managed block stops them, and the commit check still blocks them)
RISKY_NEGATION = re.compile(r"(fast[aq]|\.fa\b|\.fna|\.bam|\.sam|\.cram|\.vcf|\.bcf|sample|metadata|crosswalk|xlsx?|\.env|\.pem|\.key|reads|consensus|prepare|\.nwk|treefile|\.aln)", re.I)


def _runs_block(user: str = "") -> str:
    """The runs block with the user's rules in their marked place."""
    head, _, tail = RUNS_IGNORE.partition(USER_BEGIN)
    first, _, rest = tail.partition("\n")                              # the rest of the begin line
    _, _, after = rest.partition(USER_END + "\n")
    mid = (user.strip("\n") + "\n") if user.strip() else ""
    return head + USER_BEGIN + first + "\n" + mid + USER_END + "\n" + after


def _split_ignore(text: str):
    """(outside lines, block lines, inside-the-user-place lines) of a .gitignore."""
    outside, block, mine, inside, in_user = [], [], [], False, False
    for ln in text.replace("\r\n", "\n").split("\n"):
        if BLOCK_START.match(ln):
            inside = True
        if inside:
            if ln.startswith(USER_BEGIN):
                in_user = True
                block.append(ln)
                continue
            if in_user and ln.startswith(USER_END):
                in_user = False
            if in_user:
                mine.append(ln)
                continue
            block.append(ln)
            if BLOCK_END.match(ln):
                inside = False
        else:
            outside.append(ln)
    return outside, block, mine


def read_ignore(repo) -> dict:
    """The repository's .gitignore: the user's own rules (editable) and the managed block (read-only). In a runs repository the user's rules live inside
    the block, after its allow-list and before its never-list; anywhere else they are the lines outside the block."""
    gi = Path(repo) / ".gitignore"
    text = gi.read_text(encoding="utf-8", errors="replace") if gi.exists() else ""
    outside, block, mine = _split_ignore(text)
    mine_text = "\n".join(mine + outside).strip("\n")                  # a runs file may also have lines outside the block: they are the user's too
    if not mine and not outside:
        mine_text = ""
    return {"user": mine_text, "managed": "\n".join(block).strip("\n"), "has_block": bool(block), "kind": repo_kind(repo), "exists": gi.exists(),
            "warnings": ignore_warnings(mine_text),
            "where": ("after the allow-list and before the never-list in the block" if repo_kind(repo) == "runs" else "above the block")}


def ignore_warnings(user_text: str) -> list:
    """Plain-language cautions about the user's rules: a negation that would let patient data or heavy files through."""
    out = []
    for n, ln in enumerate((user_text or "").split("\n"), 1):
        t = ln.strip()
        if t.startswith("!") and RISKY_NEGATION.search(t):
            out.append({"line": n, "rule": t, "why": "this would let sequences, sample or patient tables, heavy files or credentials back in. The managed block "
                                                      "below still ignores them and a commit that includes them is still blocked"})
    return out


def write_ignore(repo, user_text: str) -> dict:
    """Save the user's rules. In a runs repository they go into the block's marked place: after its allow-list (so they can allow more files) and
    BEFORE its never-list (so nothing can allow sequences, patient tables, heavy files or credentials). In a program repository they go above the
    block. The block itself is rewritten from GenoSuv's own text, so it can never be edited here and always carries the current never-list."""
    if not isinstance(user_text, str):
        raise ValueError("the rules must be text")
    if len(user_text.encode("utf-8")) > MAX_IGNORE:
        raise ValueError(f"the rules are too long (over {MAX_IGNORE // 1024} KB)")
    if "\0" in user_text:
        raise ValueError("the rules must be plain text")
    for n, ln in enumerate(user_text.split("\n"), 1):
        if len(ln) > 500:
            raise ValueError(f"line {n} is too long (over 500 characters)")
        if BLOCK_START.match(ln) or BLOCK_END.match(ln) or ln.startswith(USER_BEGIN) or ln.startswith(USER_END):
            raise ValueError(f"line {n}: that is one of the managed block's own markers; leave the block to GenoSuv")
    cur = read_ignore(repo)
    body = user_text.replace("\r\n", "\n").strip("\n")
    gi = Path(repo) / ".gitignore"
    if cur["kind"] == "runs" and cur["has_block"]:
        gi.write_text(_runs_block(body), encoding="utf-8")
    else:
        parts = ([body] if body else []) + ([cur["managed"]] if cur["has_block"] else [])
        gi.write_text("\n\n".join(parts) + ("\n" if parts else ""), encoding="utf-8")
    return {"saved": True, "warnings": ignore_warnings(body), "has_block": cur["has_block"]}


def check_ignored(repo, path: str) -> dict:
    """Is this path ignored, and by which rule? (`git check-ignore -v`, read-only)"""
    rel = _inside(repo, path)
    p = run(repo, "check-ignore", "-v", "--no-index", "--", rel, check=False)
    line = p.stdout.strip().split("\n")[0] if p.stdout.strip() else ""
    if not line:
        return {"ignored": False, "path": rel, "rule": "", "source": ""}
    src, _, rest = line.partition("\t")
    parts = src.split(":", 2)
    rule = parts[2] if len(parts) == 3 else ""
    return {"ignored": not rule.startswith("!"), "path": rel, "rule": rule, "source": f"{parts[0]} line {parts[1]}" if len(parts) == 3 else ""}
