"""Pipeline smoke test for the three non-BCL input modes (usage: python tools/smoke_inputs.py se|pe|fa). Needs WSL/Linux with Docker, Nextflow and the image."""
import gzip, json, os, shutil, subprocess, sys, time
case_ = sys.argv[1]
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))
os.environ["GENOSUV_HOME"] = os.environ.get("TEMP", "/tmp") + r"\gh_smoke"
from genosuv import wizard

T = Path(os.environ.get("TEMP", "/tmp")) / ("smoke_in_" + case_ + str(int(time.time())))

D = REPO / "tests" / "data"
pe, se, fa = T / "pe", T / "se", T / "fa"
for d in (pe, se, fa):
    d.mkdir(parents=True)
for f in (D / "fastq").iterdir():
    shutil.copy2(f, pe / f.name)
    if "_R1" in f.name:
        shutil.copy2(f, se / f.name)
shutil.copy2(D / "consensus.fasta", fa / "consensus.fasta")
print("pe:", sorted(x.name for x in pe.iterdir())[:4], "se:", sorted(x.name for x in se.iterdir())[:3])


case = sys.argv[1]
cfgs = {
    "se": dict(input_type="fastq", input_path=str(se)),
    "pe": dict(input_type="fastq", input_path=str(pe), metadata=str(D / "metadata.xlsx")),
    "fa": dict(input_type="fasta", input_path=str(fa)),
}
cfg = dict(cfgs[case], kind="all", run_name="smoke_" + case, mode="full", refs=str(D / "refs.fasta"),
           params={"max_cpus": 2, "nf_workdir": "run", **json.loads(os.environ.get("SMOKE_PARAMS", "{}"))})        # SMOKE_PARAMS: JSON of extra settings, e.g. optional steps on
runs = T / "runs"
runs.mkdir(exist_ok=True)
run, steps = wizard.build_plan(cfg, runs)
print("run", run)
for st in steps:
    print("STEP:", st["title"], flush=True)
    t = time.time()
    p = subprocess.run(st["argv"], capture_output=True, text=True, cwd=str(REPO))
    out = (p.stdout or "") + (p.stderr or "")
    (run / f"step_{steps.index(st)}.log").write_text(out, encoding="utf-8")
    print("  exit", p.returncode, f"{time.time()-t:.0f}s", flush=True)
    if p.returncode:
        print(out[-2500:])
        sys.exit(1)
res = run / "results"
print("results:", sorted(x.name for x in res.iterdir()) if res.exists() else "none")
