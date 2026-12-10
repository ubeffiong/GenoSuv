"""Setup, cluster and troubleshooting helpers: pure functions over synthetic facts, no cluster and no network."""
import pytest

from genosuv import cli_setup, diagnose, hpc, verify


def test_diagnose_rules_hit_and_destructive_is_flagged():
    cases = {"oom": "Command exit status: 137", "disk_full": "write failed: No space left on device",
             "lock": "Unable to acquire lock on session with ID abc", "docker_down": "Cannot connect to the Docker daemon at unix:///var/run/docker.sock",
             "network": "curl: (6) Could not resolve host: conda.anaconda.org", "crlf": "run.sh: line 3: $'" + chr(92) + "r': command not found",
             "cmd_not_found": "bash: samtools: command not found", "scheduler_limit": "slurmstepd: error: *** JOB 123 CANCELLED DUE TO TIME LIMIT ***"}
    for rid, text in cases.items():
        assert diagnose.diagnose_text(text)["headline"]["id"] == rid, rid
    d = diagnose.diagnose_text("ERROR: unable to resume, missing cache")["headline"]
    assert d["destructive"] and "shown" not in d["command"].lower()
    assert diagnose.diagnose_text("all good")["headline"] is None


def test_diagnose_reads_run_folder(tmp_path):
    (tmp_path / ".nextflow.log").write_text("x\nCommand exit status: 137\ny\n")
    res = diagnose.run(str(tmp_path))
    assert res["headline"]["id"] == "oom" and "Shown, not run" not in diagnose.render(res)
    assert "No log found" in diagnose.render(diagnose.run(str(tmp_path / "none")))


def test_hpc_validation_catches_bad_sites():
    ok = {**hpc.DEFAULT_SITE, "queue": "short", "sif_dir": "/shared/sif"}
    assert not [p for p in hpc.validate(ok) if p["level"] == "error"]
    bad = {**ok, "scheduler": "pbs", "time": "soon", "queue": "q; rm -rf /", "modules": ["ok", "bad name!"], "cpus": 0}
    f = {p["field"] for p in hpc.validate(bad) if p["level"] == "error"}
    assert {"scheduler", "time", "queue", "modules", "cpus"} <= f


@pytest.mark.parametrize("sch,needle", [("slurm", "#SBATCH --partition=short"), ("pbspro", "#PBS -q short"), ("sge", "#$ -q short"), ("lsf", "#BSUB -q short")])
def test_head_script_per_scheduler(sch, needle):
    s = {**hpc.DEFAULT_SITE, "scheduler": sch, "queue": "short", "account": "proj", "modules": ["apptainer"]}
    t = hpc.head_script(s, "main.nf -profile apptainer", "job", "/scratch/r", "/scratch/r/site.config")
    assert needle in t and "module load apptainer" in t and "-resume" in t and t.startswith("#!/usr/bin/env bash")
    assert "\r" not in t


def test_nextflow_config_for_site():
    s = {**hpc.DEFAULT_SITE, "queue": "short", "account": "proj", "sif_dir": "/shared/sif", "max_time": "48h", "scratch": "/scratch/u"}
    t = hpc.nextflow_config(s)
    assert "executor = 'slurm'" in t and "--account=proj" in t and "time: 48.h" in t and "apptainer {" in t and "workDir = '/scratch/u/genosuv-work'" in t
    assert "executor = 'local'" in hpc.nextflow_config({**hpc.DEFAULT_SITE, "scheduler": "local"})


def test_detect_with_fakes():
    which = lambda n: "/usr/bin/" + n if n in ("sbatch", "apptainer") else None
    d = hpc.detect(which, {}, "x y nfs z\nx y ext4 z")
    assert d["schedulers"] == ["slurm"] and d["apptainer"] and d["login_node_hint"] and d["shared_filesystems"] == ["nfs"]
    assert hpc.detect(which, {"SLURM_JOB_ID": "5"})["login_node_hint"] == ""


def test_verify_compare_and_exit_explanations():
    rows = verify.compare({"samtools": "1.20", "fastp": "0.23.4", "mafft": "7.5"},
                          {"samtools": (0, "samtools 1.20"), "fastp": (0, "fastp 0.24.0"), "mafft": (127, "")})
    st = {r["tool"]: r["status"] for r in rows}
    assert st == {"samtools": "ok", "fastp": "different", "mafft": "missing"}
    assert "memory" in cli_setup.explain_exit(137) and "code 9" in cli_setup.explain_exit(9)


def test_network_failure_regex_retries_only_network_errors():
    assert cli_setup.NETWORK_FAIL.search("curl: (28) Operation timed out")
    assert not cli_setup.NETWORK_FAIL.search("PackagesNotFoundError: samtools=9")
