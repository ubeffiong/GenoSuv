"""The preflight judge over recorded facts: no WSL, no network, no machine state."""
from genosuv import preflight as pf

GOOD = {"mem_total_mb": "8000", "mem_avail_mb": "5000", "swap_mb": "4000", "home_free_gb": "120", "home_writable": "1", "home_fs": "ext4",
        "has_curl": "1", "has_tar": "1", "has_bzip2": "1", "has_bash": "1", "has_git": "1", "java": 'openjdk version "17.0.21"',
        "nextflow": "nextflow version 26.10.5", "tools_env": "1", "procs": "0", "kernel": "5.15", "docker_cli": "", "docker_info": "", "epoch": ""}


def facts(**over):
    lx = {**GOOD, **{k: v for k, v in over.items() if k in GOOD}}
    f = {"os": "linux", "arch": "x86_64", "python": "3.12", "linux": lx, "linux_ok": True}
    f.update({k: v for k, v in over.items() if k not in GOOD})
    return f


def by(checks):
    return {c["id"]: c for c in checks}


def test_healthy_machine_has_no_failures():
    c = pf.evaluate(facts(), "conda")
    assert not [x for x in c if x["level"] == "fail"], [x["id"] for x in c if x["level"] == "fail"]
    assert pf.summarise(c)["fail"] == 0


def test_missing_tools_env_is_the_fixable_blocker():
    c = by(pf.evaluate(facts(tools_env="0"), "conda"))
    assert c["tools_env"]["level"] == "fail" and c["tools_env"]["item"] == "tools_env" and c["tools_env"]["cmd"]


def test_old_java_and_old_nextflow_fail_with_an_installer_item():
    c = by(pf.evaluate(facts(java='openjdk version "11.0.2"', nextflow="nextflow version 22.04.0"), "conda"))
    assert c["java"]["level"] == "fail" and c["java"]["item"] == "nextflow"
    assert c["nextflow"]["level"] == "fail" and "23.10" in c["nextflow"]["detail"]


def test_low_disk_and_memory_levels():
    c = by(pf.evaluate(facts(home_free_gb="5", mem_total_mb="3000", mem_avail_mb="1000"), "conda"))
    assert c["home_free"]["level"] == "fail" and c["linux_mem"]["level"] == "fail"
    assert by(pf.evaluate(facts(home_free_gb="20"), "conda"))["home_free"]["level"] == "warn"


def test_docker_is_only_required_in_docker_mode():
    assert by(pf.evaluate(facts(), "conda"))["docker"]["level"] == "info"
    assert by(pf.evaluate(facts(), "docker"))["docker"]["level"] == "fail"


def test_unanswered_linux_side_is_a_failure_not_silence():
    f = facts()
    f["linux_ok"] = False
    f["linux"] = {}
    assert by(pf.evaluate(f, "conda"))["linux_probe"]["level"] == "fail"


def test_workdir_rules():
    c = by(pf.evaluate(facts(workdir="C:/Users/x/OneDrive/data", workdir_free_gb=5.0, workdir_writable=False), "conda"))
    assert c["workdir_free"]["level"] == "fail" and c["workdir_cloud"]["level"] == "warn" and c["workdir_write"]["level"] == "fail"
    unc = chr(92) * 2 + "server" + chr(92) + "share"
    assert by(pf.evaluate(facts(workdir=unc), "conda"))["workdir_unc"]["level"] == "fail"


def test_network_dns_vs_offline_and_unreachable_service():
    down = {s: {"curl_rc": 6, "dns": False} for s in pf.SERVICES}
    c = by(pf.evaluate(facts(network=down), "conda"))
    assert c["network"]["level"] == "fail" and "DNS" in c["network"]["detail"]
    some = {s: {"curl_rc": 0, "dns": True} for s in pf.SERVICES}
    first = next(iter(pf.SERVICES))
    some[first] = {"curl_rc": 28, "dns": True}
    c = by(pf.evaluate(facts(network=some), "conda"))
    assert c["net_" + first]["level"] in ("fail", "warn") and "timeout" in c["net_" + first]["detail"]


def test_crlf_scripts_fail_and_clock_skew_warns():
    assert by(pf.evaluate(facts(crlf=["tools/a.sh"]), "conda"))["crlf"]["level"] == "fail"
    c = by(pf.evaluate(facts(epoch="1000000", time=1000000 + 3600), "conda"))
    assert c["clock"]["level"] == "warn"


def test_parsers_and_docker_states_and_proxy_mask():
    assert pf.parse_java('java version "1.8.0_292"') == 8 and pf.parse_java('openjdk version "21.0.1"') == 21 and pf.parse_java("") is None
    assert pf.parse_nextflow("nextflow version 25.04.7.5955") == (25, 4, 7)
    assert pf.classify_docker("", "", True, True)[0] == "wsl_integration_off"
    assert pf.classify_docker("/usr/bin/docker", "Cannot connect to the Docker daemon")[0] == "daemon_stopped"
    assert pf.classify_docker("/usr/bin/docker", "27.1.1")[0] == "ready"
    assert "secret" not in pf.mask_proxy("http://user:secret@proxy:3128")


def test_render_groups_and_hides_passes_when_asked():
    c = pf.evaluate(facts(tools_env="0"), "conda")
    full, quiet = pf.render(c), pf.render(c, quiet_ok=True)
    assert "[FAIL]" in full and "[ OK ]" in full and "[ OK ]" not in quiet and "[FAIL]" in quiet
