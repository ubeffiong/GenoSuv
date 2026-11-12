"""A stand-in for the BaseSpace CLI used only by the tests. Implements the subset of `bs` that genosuv calls, with state kept in a JSON file
($FAKE_BS_STATE), the real service's quirks (list = summary records, a single item is an object not an array, app sessions report
`ExecutionStatus` while `Status` is empty) and failure injection through environment variables:

  FAKE_BS_SAMPLES=S1,S2,S3     samples that "BCL Convert" produces
  FAKE_BS_UPLOAD_FAIL=1        `upload run` leaves a partial run (status Uploading) and exits 1
  FAKE_BS_APP_FAIL=1           the app session ends Aborted ('return code 1') and its output log contains FAKE_BS_FAIL_LOG
  FAKE_BS_FAIL_LOG=<text>      text written into the failed session's output log (for the diagnosis tests)
  FAKE_BS_DL_FAIL_ONCE=1       the first `download appsession` writes one file then fails with a network error
  FAKE_BS_DL_SHORT_ONCE=1      the first download leaves one FASTQ truncated (size differs from the listing)
  FAKE_BS_NOT_LOGGED_IN=1      whoami fails
  FAKE_BS_LICENSE=1            launching an app is refused: the license is not accepted
  FAKE_BS_NO_STATS=1           uploaded runs have no SequencingStats
"""
import fnmatch
import gzip
import json
import os
import sys
from pathlib import Path

ST = Path(os.environ["FAKE_BS_STATE"])
S = json.loads(ST.read_text()) if ST.exists() else {"runs": [], "projects": [], "datasets": [], "appsessions": [], "calls": [], "next": 1000,
                                                    "polls": {}, "dl_failed": False, "short_done": False, "biosamples": []}
args = sys.argv[1:]
S["calls"].append(args[:3])

BCL = {"Id": "19017999", "Name": "BCL Convert", "VersionNumber": "4.6.2000"}
META = {"Id": "18174156", "Name": "DRAGEN Metagenomics Pipeline", "VersionNumber": "3.7.0"}
APPS = [{"Id": "18982964", "Name": "DRAGEN Germline Enrichment from BCLs", "VersionNumber": "4.5.4"}, BCL, META,
        {"Id": "19000000", "Name": "BCL Convert", "VersionNumber": "4.2.7"}]
SCHEMAS = {
    "19017999": [
        {"Option": "app-session-name", "Help": "", "Type": "TextBox", "Choices": ["<String>"], "Default": "Example [LocalDateTime]", "Multiselect": False, "Required": True},
        {"Option": "run_folder", "Help": "", "Type": "RunChooser", "Choices": ["<Run>"], "Default": "", "Multiselect": False, "Required": True},
        {"Option": "sample_sheet", "Help": "", "Type": "FileChooser", "Choices": ["<File>"], "Default": "", "Multiselect": False, "Required": False},
        {"Option": "ICAPipelineParameter__tiles", "Help": "", "Type": "TextBox", "Choices": ["<String>"], "Default": "<unknown>", "Multiselect": False, "Required": False},
        {"Option": "ICAPipelineParameter__exclude_tiles", "Help": "", "Type": "TextBox", "Choices": ["<String>"], "Default": "<unknown>", "Multiselect": False, "Required": False}],
    "18174156": [
        {"Option": "app-session-name", "Help": "", "Type": "TextBox", "Choices": ["<String>"], "Default": "Example [LocalDateTime]", "Multiselect": False, "Required": True},
        {"Option": "project-id", "Help": "", "Type": "ProjectChooser", "Choices": ["<Project>"], "Default": "", "Multiselect": False, "Required": True},
        {"Option": "sample-id", "Help": "", "Type": "SampleChooser", "Choices": ["<Sample>"], "Default": "", "Multiselect": True, "Required": True},
        {"Option": "db", "Help": "", "Type": "Select", "Choices": ["minikraken20200312", "full"], "Default": "minikraken20200312", "Multiselect": False, "Required": False},
        {"Option": "checkbox-dummy-name", "Help": "", "Type": "CheckBox", "Choices": None, "Default": "", "Multiselect": False, "Required": False},
        {"Option": "dehost-checkbox", "Help": "", "Type": "CheckBox", "Choices": ["1"], "Default": "1", "Multiselect": False, "Required": False},
        {"Option": "basespace-labs-disclaimer", "Help": "", "Type": "CheckBox", "Choices": ["Accepted"], "Default": "", "Multiselect": False, "Required": True},
        {"Option": "aln-min-score", "Help": "", "Type": "Numeric", "Choices": ["<Number>"], "Default": "50", "Multiselect": False, "Required": True}],
}


def save():
    ST.write_text(json.dumps(S))


def opt(*names, default=None, multi=False):
    out = []
    for i, a in enumerate(args):
        if a in names and i + 1 < len(args):
            out.append(args[i + 1])
    return out if multi else (out[0] if out else default)


def nid():
    S["next"] += 1
    return str(S["next"])


def emit(obj):
    print(json.dumps(obj))
    save()


def fq_bytes(sid, lane, mate):
    return gzip.compress(f"@{sid}.L{lane}.R{mate}\nACGT\n+\nIIII\n".encode())


def samples():
    return [s for s in os.environ.get("FAKE_BS_SAMPLES", "S1,S2").split(",") if s]


REPORT = lambda: "Lane,SampleID,Index,# Reads\n" + "".join(f"{l},{s},AAA,1\n" for l in (1, 2) for s in samples())


def session_files():
    out = []
    for lane in (1, 2):
        for k, sid in enumerate(samples(), 1):
            for mate in (1, 2):
                out.append({"Path": f"Data/{sid}_S{k}_L00{lane}_R{mate}_001.fastq.gz", "Size": len(fq_bytes(sid, lane, mate))})
    out.append({"Path": "Data/Undetermined_S0_L001_R1_001.fastq.gz", "Size": len(gzip.compress(b"@u\nNNNN\n+\n####\n"))})
    out.append({"Path": "Reports/Demultiplex_Stats.csv", "Size": len(REPORT().encode())})
    return out


cmd = args[:2]
if args[0] == "whoami":
    sys.exit(1 if os.environ.get("FAKE_BS_NOT_LOGGED_IN") else 0)
if args[0] == "--version":
    print("BaseSpaceCLI 1.7.1 (fake)")
    sys.exit(0)

if cmd == ["list", "runs"]:
    # like the real CLI, the listing is a SUMMARY: no DateUploadCompleted / file counts (only `get run` has them)
    emit([{k: v for k, v in r.items() if k in ("Id", "Name", "ExperimentName", "Status", "DateCreated")} for r in S["runs"]])
elif cmd == ["get", "run"]:
    r = next(x for x in S["runs"] if x["Id"] == opt("-i"))
    k = "run:" + r["Id"]
    S["polls"][k] = S["polls"].get(k, 0) + 1
    if r["Status"] == "Uploading" and r.get("finish_after") and S["polls"][k] >= r["finish_after"]:
        r.update(Status="Complete", DateUploadCompleted="2026-11-12T10:00:00Z")
    emit(r)
elif cmd == ["content", "run"]:
    r = next(x for x in S["runs"] if x["Id"] == opt("-i"))
    emit([{"Id": str(i), "Name": f"f{i}"} for i in range(r.get("files", 0))])
elif cmd == ["upload", "run"]:
    run_dir = Path(args[-1])
    files = [p for p in run_dir.rglob("*") if p.is_file() and p.suffix != ".xlsx" and not set(p.relative_to(run_dir).parts[:1]) & {"Images", "Thumbnail_Images"}]
    n = len(files)
    for i in range(1, n + 1):
        print(f"Uploaded {i} / {n} files ({100 * i / n:.2f} %)", flush=True)
    run = {"Id": nid(), "Name": run_dir.name, "ExperimentName": opt("-n", "--name"), "DateCreated": "2026-11-12T09:00:00Z",
           "Status": "Uploading", "DateUploadCompleted": None, "files": n, "TotalSize": sum(f.stat().st_size for f in files)}
    if not os.environ.get("FAKE_BS_NO_STATS"):
        run["SequencingStats"] = {"Clusters": 1000, "ClustersPf": 700}
    if not os.environ.get("FAKE_BS_UPLOAD_FAIL"):
        run.update(Status="Complete", DateUploadCompleted="2026-11-12T09:30:00Z")
    S["runs"].append(run)
    S["uploads"] = S.get("uploads", 0) + 1
    save()
    sys.exit(1 if os.environ.get("FAKE_BS_UPLOAD_FAIL") else 0)
elif cmd[0] == "delete" and cmd[1] in ("run", "appsession", "project", "dataset"):
    key = {"run": "runs", "appsession": "appsessions", "project": "projects", "dataset": "datasets"}[cmd[1]]
    S[key] = [x for x in S[key] if x["Id"] != opt("-i")]
    S["deleted"] = S.get("deleted", 0) + 1
    S.setdefault("trashed", []).append([cmd[1], opt("-i")])
    save()
elif cmd == ["list", "applications"]:
    term = opt("--filter-term", default="")
    emit([a for a in APPS if term.lower() in a["Name"].lower() or term == ""])
elif cmd == ["list", "projects"]:
    term = opt("--filter-term", default="")
    emit([p for p in S["projects"] if term in p["Name"]])
elif cmd == ["create", "project"]:
    p = {"Id": nid(), "Name": opt("-n", "--name")}
    S["projects"].append(p)
    emit(p)
elif cmd == ["upload", "dataset"]:
    typ = opt("-t", "--type", default="illumina.fastq.v1.8")
    src = Path(args[-1])
    paths = [p for p in (src.rglob("*") if src.is_dir() else [src]) if p.is_file()]
    ds = {"Id": nid(), "ProjectId": opt("-p"), "Type": typ,
          "files": [{"Id": nid(), "Name": p.name, "Size": p.stat().st_size} for p in paths]}
    S["datasets"].append(ds)
    if typ.startswith("illumina.fastq"):
        import re
        for p in paths:
            m = re.match(r"^(.+)_S\d+_L\d{3}_R[12]_001\.fastq\.gz$", p.name)
            if m and not any(b["Name"] == m.group(1) and b["ProjectId"] == opt("-p") for b in S["biosamples"]):
                S["biosamples"].append({"Id": nid(), "Name": m.group(1), "ProjectId": opt("-p")})
    save()
elif cmd == ["list", "datasets"]:
    emit([{"Id": d["Id"], "Name": d["files"][0]["Name"] if d["files"] else "", "ProjectId": d["ProjectId"]} for d in S["datasets"] if d["ProjectId"] == opt("--project-id")])
elif cmd == ["list", "biosamples"]:
    emit([{"Id": b["Id"], "BioSampleName": b["Name"]} for b in S["biosamples"] if not opt("--project-id") or b["ProjectId"] == opt("--project-id")])
elif cmd == ["content", "dataset"]:
    files = next(d for d in S["datasets"] if d["Id"] == opt("-i"))["files"]
    emit([dict(f, Path=f["Name"]) for f in files] if len(files) != 1 else dict(files[0], Path=files[0]["Name"]))   # one item -> an object, several -> an array
elif cmd == ["list", "appsessions"]:
    term = opt("--filter-term", default="")
    emit([{k: a.get(k) for k in ("Id", "Name", "ExecutionStatus", "Status", "StatusSummary", "DateCreated", "Application")} for a in S["appsessions"] if term in a["Name"]])
elif cmd == ["launch", "application"]:
    app_id = opt("-i")
    if "--list" in args:
        emit(SCHEMAS.get(app_id, []))
        sys.exit(0)
    if os.environ.get("FAKE_BS_LICENSE"):
        print("ERROR: *** BASESPACE.APIAPPLICATIONS.UNSIGNED_LICENSE_PREVENTS_API_APP_LAUNCH: You need to sign the license agreement "
              "associated with this application before you can launch it. Please visit https://basespace.illumina.com/apps/19017999 ***", file=sys.stderr)
        sys.exit(3)
    o = dict(x.split(":", 1) for x in (opt("-o", multi=True) or []))
    for spec in SCHEMAS.get(app_id, []):
        if spec["Required"] and spec["Option"] not in o and spec["Default"] in ("", None):
            print(f"ERROR: required option {spec['Option']} is missing", file=sys.stderr)
            sys.exit(2)
    if app_id == "19017999":
        if "run_folder" not in o or not any(r["Id"] == o["run_folder"] for r in S["runs"]):
            print("run_folder missing or unknown", file=sys.stderr); sys.exit(1)
        if "sample_sheet" in o and not any(f["Id"] == o["sample_sheet"] for d in S["datasets"] for f in d["files"]):
            print("sample_sheet file not found", file=sys.stderr); sys.exit(1)
    a = {"Id": nid(), "Name": o["app-session-name"], "ExecutionStatus": "Running", "Status": None, "StatusSummary": "demultiplexing", "opts": o,
         "Application": {"Name": next((x["Name"] for x in APPS if x["Id"] == app_id), "?"), "Id": app_id}, "RunningDuration": 0}
    S["appsessions"].append(a)
    S["launches"] = S.get("launches", 0) + 1
    emit(a)
elif cmd == ["get", "appsession"]:
    a = next(x for x in S["appsessions"] if x["Id"] == opt("-i"))
    k = "app:" + a["Id"]
    S["polls"][k] = S["polls"].get(k, 0) + 1
    if a["ExecutionStatus"] == "Running" and S["polls"][k] >= 2:
        if os.environ.get("FAKE_BS_APP_FAIL"):
            a.update(ExecutionStatus="Aborted", StatusSummary="return code 1")
        else:
            a.update(ExecutionStatus="Complete", StatusSummary="Completed", RunningDuration=42)
    emit(a)
elif cmd == ["kill", "appsession"]:
    a = next(x for x in S["appsessions"] if x["Id"] == opt("-i"))
    a.update(ExecutionStatus="Aborted", StatusSummary="aborted by user")
    S["killed"] = S.get("killed", 0) + 1
    save()
elif cmd == ["logs", "appsession"]:
    sid = next(a for a in args[2:] if a.isdigit())
    emit([{"Id": f"asn{sid}_1", "Path": "AppSession.json", "Size": 100}, {"Id": f"asn{sid}_2", "Path": "output-20260101.log", "Size": 500},
          {"Id": f"asn{sid}_3", "Path": "monitoring.log.gz", "Size": 50}])
elif cmd == ["download", "file"]:
    out = Path(opt("-o"))
    out.mkdir(parents=True, exist_ok=True)
    fid = opt("-i")
    if fid.endswith("_2"):
        text = "Host version information:\nCastle.Core: 3.3.0.0\n[APP_LOG]: Input Directory: /data/input\n"
        text += os.environ.get("FAKE_BS_FAIL_LOG", "[APP_LOG]: Exception caught: something unexpected")
        (out / "output-20260101.log").write_text(text + "\n")
elif cmd == ["content", "appsession"]:
    emit(session_files())
elif cmd == ["download", "appsession"]:
    out = Path(opt("-o"))
    exts = opt("--extension", multi=True) or []
    inc, exc = opt("--include", multi=True) or [], opt("--exclude", multi=True) or []
    fail_once = os.environ.get("FAKE_BS_DL_FAIL_ONCE") and not S["dl_failed"]
    short_once = os.environ.get("FAKE_BS_DL_SHORT_ONCE") and not S["short_done"]

    def wanted(rel: str) -> bool:
        if exts and not any(rel.endswith("." + e) for e in exts):
            return False
        ok = True
        for pat in exc:
            if fnmatch.fnmatch(rel, pat):
                ok = False
        for pat in inc:
            if fnmatch.fnmatch(rel, pat):
                ok = True
        return ok

    n = 0
    for lane in (1, 2):
        for k, sid in enumerate(samples(), 1):
            for mate in (1, 2):
                rel = f"Data/{sid}_S{k}_L00{lane}_R{mate}_001.fastq.gz"
                if not wanted(rel):
                    continue
                p = out / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                if not p.exists():
                    data = fq_bytes(sid, lane, mate)
                    if short_once and n == 1:
                        S["short_done"] = True
                        data = data[:-3]                                   # a truncated file: size differs from the listing
                    p.write_bytes(data)
                n += 1
                if fail_once and n == 2:
                    S["dl_failed"] = True
                    save()
                    print("read tcp: connection reset by peer", file=sys.stderr)
                    sys.exit(1)
    if wanted("Data/Undetermined_S0_L001_R1_001.fastq.gz"):
        u = out / "Data" / "Undetermined_S0_L001_R1_001.fastq.gz"
        u.parent.mkdir(parents=True, exist_ok=True)
        u.write_bytes(gzip.compress(b"@u\nNNNN\n+\n####\n"))
    if wanted("Reports/Demultiplex_Stats.csv"):
        rep = out / "Reports"
        rep.mkdir(parents=True, exist_ok=True)
        (rep / "Demultiplex_Stats.csv").write_bytes(REPORT().encode())      # exact bytes, like the real CLI (text mode would add CR characters on Windows)
    S["downloads"] = S.get("downloads", 0) + 1
    save()
else:
    print("fake bs: unsupported command " + " ".join(args), file=sys.stderr)
    sys.exit(2)
