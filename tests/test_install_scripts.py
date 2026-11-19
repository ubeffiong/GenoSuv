"""The two install scripts: do they parse, and do they still promise what they were changed to promise?

An installer is the one piece of code that runs on a machine where nothing works yet, so it cannot be
tested by running it: a real run downloads three gigabytes and rewrites a home directory. What can be
checked, and is checked here, is that the scripts parse and that the three properties they were written for
are still in them.

* **A user never names a version.** There is no version flag and no tag written into either script. Pin that
  with a test, because adding one is the obvious way to "fix" an install problem and it puts the burden of
  knowing a tag back on the user, permanently.
* **The tools come with it.** The pipeline needs a dozen bioinformatics programs, and an install that cannot
  run the pipeline it documents is not an install. Tools are on by default, with one flag to opt out.
* **A failed tools install does not fail the install.** The program and the tools are separate things; three
  gigabytes of bioconda failing to solve must not leave someone thinking GenoSuv did not install.

The scripts are read as text. That is a weaker check than running them, and the comment at the top of each
says what has actually been exercised on a machine.
"""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SH = ROOT / "install.sh"
PS1 = ROOT / "install.ps1"


@pytest.fixture(scope="module")
def sh() -> str:
    return SH.read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def ps1() -> str:
    return PS1.read_text(encoding="utf-8")


# ---------------------------------------------------------------- they parse
def test_the_shell_installer_is_valid_shell():
    if not shutil.which("bash"):
        pytest.skip("no bash on this machine")
    text = SH.read_text(encoding="utf-8").replace("\r\n", "\n")
    got = subprocess.run(["bash", "-n"], input=text.encode(), capture_output=True)
    assert got.returncode == 0, got.stdout.decode("utf-8", "replace") + got.stderr.decode("utf-8", "replace")


def test_the_powershell_installer_parses():
    if not shutil.which("powershell") and not shutil.which("pwsh"):
        pytest.skip("no PowerShell on this machine")
    exe = shutil.which("pwsh") or shutil.which("powershell")
    script = (
        "$errs = $null; $toks = $null;"
        f"[void][System.Management.Automation.Language.Parser]::ParseFile('{PS1.as_posix()}',"
        "[ref]$toks, [ref]$errs);"
        "if ($errs.Count -gt 0) { $errs | ForEach-Object { $_.Message }; exit 1 } else { exit 0 }"
    )
    got = subprocess.run([exe, "-NoProfile", "-Command", script], capture_output=True)
    assert got.returncode == 0, got.stdout.decode("utf-8", "replace")


def _runnable_bash():
    """A bash that can see this repository, or None.

    On Windows `shutil.which("bash")` commonly finds WSL's bash.exe, which does not understand a C:\
    path and reports "No such file or directory" for a file that is plainly there. Rather than guess at
    path translation, probe it: a bash that cannot stat the script cannot run it either, and the two tests
    below skip. On Linux - which is where CI runs them - the probe passes and they execute for real.
    """
    exe = shutil.which("bash")
    if not exe:
        return None
    probe = subprocess.run([exe, "-c", f"test -f '{SH.as_posix()}'"], capture_output=True, timeout=120)
    return exe if probe.returncode == 0 else None


def test_the_shell_installer_prints_its_own_help_without_installing_anything():
    exe = _runnable_bash()
    if not exe:
        pytest.skip("no bash that can see this repository")
    got = subprocess.run([exe, SH.as_posix(), "--help"], capture_output=True, timeout=120)
    out = got.stdout.decode("utf-8", "replace")
    assert got.returncode == 0, got.stderr.decode("utf-8", "replace")
    assert "--no-tools" in out and "LATEST release" in out


def test_an_unknown_option_is_refused_rather_than_ignored():
    exe = _runnable_bash()
    if not exe:
        pytest.skip("no bash that can see this repository")
    got = subprocess.run([exe, SH.as_posix(), "--definitely-not-an-option"], capture_output=True, timeout=120)
    assert got.returncode == 2
    assert "unknown option" in got.stderr.decode("utf-8", "replace")


def test_the_option_loop_and_the_help_block_are_really_there(sh):
    """What the two tests above check by running, pinned statically so a skip is not a hole."""
    assert "for arg in \"$@\"; do" in sh
    assert "--no-tools|--python-only) TOOLS=no" in sh
    assert "-h|--help)" in sh
    assert "unknown option:" in sh and "exit 2" in sh


# ---------------------------------------------------------------- no version, ever
def test_neither_script_asks_the_user_for_a_version():
    for path in (SH, PS1):
        text = path.read_text(encoding="utf-8").lower()
        for flag in ("--version=", "--tag", "-tag ", "$version =", "--release="):
            assert flag not in text, f"{path.name} takes a version from the user: {flag!r}"


def test_both_scripts_resolve_the_latest_release_rather_than_a_pinned_one(sh, ps1):
    assert "releases/latest" in sh and "releases/latest" in ps1
    assert "gh release view" in sh and "gh release view" in ps1
    assert "tagName" in sh and "tagName" in ps1


def test_no_release_tag_is_written_into_either_script():
    """A hardcoded tag would silently freeze every future install on today's release."""
    import re
    for path in (SH, PS1):
        text = path.read_text(encoding="utf-8")
        hits = [m.group(0) for m in re.finditer(r"\bv\d+\.\d+\.\d+\b", text)]
        assert not hits, f"{path.name} names a release: {hits}"


def test_a_private_or_releaseless_repository_is_explained_rather_than_guessed_at(sh, ps1):
    """Both failures answer 404, so a message that names only one of them sends people the wrong way."""
    for text in (sh, ps1):
        assert "private" in text
        assert "gh auth login" in text and "GITHUB_TOKEN" in text
        assert "no published release" in text


def test_the_fork_can_be_changed_without_editing_the_script(sh, ps1):
    assert "GENOSUV_REPO" in sh and "GENOSUV_REPO" in ps1


# ---------------------------------------------------------------- the tools come with it
def test_the_tools_are_installed_by_default_and_can_be_skipped(sh, ps1):
    assert "--no-tools" in sh and "TOOLS=yes" in sh
    assert "-NoTools" in ps1 and "NoTools" in ps1


def test_both_scripts_call_the_pinned_tools_environment_rather_than_naming_tools_themselves(sh, ps1):
    """The version pins live in containers/environment.yml; an installer listing tools would drift from it."""
    for text in (sh, ps1):
        assert "setup_conda_env.sh" in text
    assert "environment.yml" in sh and "environment.yml" in ps1       # named in the header, for the reader
    for text in (sh, ps1):
        assert "bioconda" not in text.replace("from containers/environment.yml", "")


def test_a_failed_tools_install_does_not_sink_the_program_install(sh, ps1):
    for text in (sh, ps1):
        assert "IS installed" in text
    assert "or use Docker instead" in sh
    assert "Set up this computer" in ps1


def test_the_windows_script_puts_the_tools_in_wsl_because_they_do_not_run_natively(ps1):
    assert "wsl.exe -e bash" in ps1
    assert "/mnt/" in ps1                                              # the Windows path has to be translated
    assert "not available or is not responding" in ps1                 # and the honest fallback when it is not


# ---------------------------------------------------------------- the clone path still works
def test_a_clone_is_installed_editable_and_a_download_is_not(sh, ps1):
    """An editable install of a downloaded tarball would break the moment the unpack folder was cleaned."""
    assert "pip install --quiet -e" in sh and 'EDITABLE=yes' in sh
    assert "-e $Src" in ps1 and "$Editable" in ps1
    for text in (sh, ps1):
        assert "pyproject.toml" in text                                # how "is this a clone" is decided


# ---------------------------------------------------------------- the tools environment itself
TOOLS_SH = ROOT / "tools" / "setup_conda_env.sh"


def test_the_tools_environment_installs_genosuv_into_itself():
    """Found while wiring the installers, and it made the setup page wrong rather than loud.

    `envinfo.tools_env_ready()` proves the environment by looking for BOTH minimap2 and genosuv inside it,
    and in conda engine mode the pipeline's own steps call `genosuv ...` from in there. Nothing installed
    it: the environment file lists tools only, and the sed that once rewrote a pip entry had no entry left
    to rewrite. So a perfectly good 3 GB environment reported itself as missing, forever.
    """
    text = TOOLS_SH.read_text(encoding="utf-8")
    assert "pip install --no-deps --no-cache-dir -e" in text
    assert "$PREFIX/bin/python" in text


def test_what_proves_the_environment_is_what_the_script_puts_there():
    """The readiness check and the installer have to agree about what a finished environment contains."""
    from genosuv import envinfo

    import inspect
    check = inspect.getsource(envinfo.tools_env_ready)
    for program in ("minimap2", "genosuv"):
        assert program in check, f"the readiness check no longer looks for {program}"
    text = TOOLS_SH.read_text(encoding="utf-8")
    assert "minimap2" in (ROOT / "containers" / "environment.yml").read_text(encoding="utf-8")
    assert "genosuv" in text


def test_a_source_folder_with_no_project_file_is_reported_rather_than_silently_skipped():
    text = TOOLS_SH.read_text(encoding="utf-8")
    assert "has no pyproject.toml" in text
    assert "conda engine mode needs it" in text
