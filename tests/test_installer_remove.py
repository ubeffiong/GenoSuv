"""Removing and updating tools from the setup page.

Installing is additive: a mistake costs disk space. Removing is not, and the failures worth testing are the
ones that leave a machine half-built rather than the ones that throw.

* **Some things must never be removed from here.** Removing the Python that is running the removal, or the
  numpy GenoSuv reads data through, leaves the program installed and unable to start - a worse state than
  either end of the operation. Those refuse, with the reason in words.
* **Nothing is removed out from under something that needs it.** Removing Docker while the container image
  is still there leaves an image with no Docker; the plan refuses unless the dependent is going too.
* **Nothing is removed that was not there.** A remove step that runs on an absent tool still reports
  success, which teaches a reader to trust a message that means nothing.
* **The user is told exactly what will be deleted**, from the same code that does the deleting, so the
  confirmation cannot drift from the action.

Update is a thinner idea: for most items it is installing again, which is why the test checks it reuses the
install step rather than inventing a parallel one that can rot.
"""
from __future__ import annotations

import pytest

from genosuv import installer as I


def machine(ok_ids, manual=()):
    """A synthetic status list: items in ok_ids are installed; items in `manual` cannot be automated."""
    st = []
    for it in I.ITEMS:
        d = dict(it)
        d.update(ok=it["id"] in ok_ids, detail="", blocked_by=[],
                 auto=it["id"] not in manual and it["id"] != "python",
                 manual="do it by hand" if it["id"] in manual else "")
        st.append(d)
    return st


def reasons(plan):
    return {s["id"]: s["reason"] for s in plan["skipped"]}


# ---------------------------------------------------------------- what must never go
@pytest.mark.parametrize("item", ["python", "numpy"])
def test_the_program_cannot_remove_what_it_runs_on(item):
    can, why = I.removable(item)
    assert can is False
    assert why
    with pytest.raises(ValueError):
        I.removal_for(item)


def test_wsl_is_not_removed_from_here_and_says_where_to_do_it():
    can, why = I.removable("wsl")
    assert can is False
    assert "Optional features" in why or "unregister" in why


def test_asking_to_remove_the_unremovable_explains_rather_than_half_doing_it():
    plan = I.uninstall_plan(["python", "numpy", "wsl"], machine({"python", "numpy", "wsl"}))
    assert plan["steps"] == []
    assert plan["deletes"] == []
    got = reasons(plan)
    assert set(got) == {"python", "numpy", "wsl"}
    assert "running on this Python" in got["python"]


# ---------------------------------------------------------------- dependencies
def test_nothing_is_removed_out_from_under_something_that_needs_it():
    """Docker goes and the container image stays: an image with no Docker under it."""
    st = machine({"python", "numpy", "wsl", "docker", "image"})
    plan = I.uninstall_plan(["docker"], st)
    assert plan["steps"] == []
    got = reasons(plan)
    assert "still needed by" in got["docker"]
    assert "container image" in got["docker"].lower()


def test_removing_the_dependent_too_is_allowed_and_goes_first():
    st = machine({"python", "numpy", "wsl", "docker", "image"})
    plan = I.uninstall_plan(["docker", "image"], st)
    titles = [s["title"] for s in plan["steps"]]
    assert len(titles) == 2
    assert "image" in titles[0].lower(), titles                 # the dependent is removed first
    assert "docker" in titles[1].lower()


def test_an_uninstalled_dependent_does_not_block_anything():
    st = machine({"python", "numpy", "wsl", "docker"})           # no image
    plan = I.uninstall_plan(["docker"], st)
    assert len(plan["steps"]) == 1


# ---------------------------------------------------------------- what is not there
def test_a_tool_that_is_not_installed_is_not_removed():
    st = machine({"python", "numpy"})
    plan = I.uninstall_plan(["tools_env", "nextflow"], st)
    assert plan["steps"] == []
    assert set(reasons(plan)) == {"tools_env", "nextflow"}
    assert all(r == "not installed" for r in reasons(plan).values())


def test_an_unknown_item_is_refused_rather_than_ignored():
    with pytest.raises(ValueError, match="unknown item"):
        I.uninstall_plan(["not_a_tool"], machine(set()))
    with pytest.raises(ValueError, match="unknown item"):
        I.update_plan(["not_a_tool"], machine(set()))


# ---------------------------------------------------------------- what the user is told
def test_every_removal_names_what_it_deletes():
    st = machine({"python", "numpy", "wsl", "nextflow", "tools_env"})
    plan = I.uninstall_plan(["nextflow", "tools_env"], st)
    assert len(plan["steps"]) == 2
    what = {d["id"]: d["what"] for d in plan["deletes"]}
    assert set(what) == {"nextflow", "tools_env"}
    for value in what.values():
        assert value, "a removal with nothing to show the user cannot be confirmed honestly"
    assert "3 GB" in what["tools_env"] and "ten minutes" in what["tools_env"]
    assert "/tools/jdk" in what["nextflow"]


def test_the_delete_list_and_the_steps_describe_the_same_items():
    st = machine({"python", "numpy", "wsl", "nextflow", "tools_env", "basespace"})
    plan = I.uninstall_plan(["nextflow", "tools_env", "basespace"], st)
    assert len(plan["deletes"]) == len(plan["steps"])


def test_a_removal_step_never_carries_a_wildcard():
    """A remove step that expands a pattern can delete something nobody named."""
    st = machine({"python", "numpy", "wsl", "nextflow", "tools_env"})
    for iid in ("nextflow", "tools_env"):
        step = I.removal_for(iid)
        blob = " ".join(str(x) for x in step.get("argv", [])) + step.get("title", "")
        assert "*" not in blob
        assert "deletes" in step


def test_a_removal_step_is_a_real_step_the_job_runner_can_take():
    st = machine({"python", "numpy", "wsl", "nextflow"})
    plan = I.uninstall_plan(["nextflow"], st)
    step = plan["steps"][0]
    assert isinstance(step.get("argv"), list) and step["argv"]
    assert "title" in step and "progress" in step
    assert "deletes" not in step                                 # moved into the plan's own list


# ---------------------------------------------------------------- updating
def test_updating_reuses_the_install_step_rather_than_a_parallel_one():
    """Two code paths for the same job drift; one of them then installs the wrong version quietly."""
    install = I.step_for("tools_env")
    update = I.update_for("tools_env")
    assert install["argv"] == update["argv"]
    assert update["title"] != install["title"]
    assert "Update" in update["title"] or "Rebuild" in update["title"]


def test_a_tool_that_is_not_installed_is_not_updated():
    st = machine({"python", "numpy"})
    plan = I.update_plan(["tools_env"], st)
    assert plan["steps"] == []
    assert "install it rather than update it" in reasons(plan)["tools_env"]


def test_python_itself_is_not_updated_from_here():
    st = machine({"python", "numpy"})
    plan = I.update_plan(["python", "numpy"], st)
    assert [s["title"] for s in plan["steps"]] == ["Update numpy"]
    assert "python" in reasons(plan)


def test_an_update_that_cannot_be_automated_says_so_instead_of_running():
    st = machine({"python", "numpy", "git"}, manual={"git"})
    plan = I.update_plan(["git"], st)
    assert plan["steps"] == []
    assert reasons(plan)["git"] == "do it by hand"


def test_neither_plan_asks_for_a_restart():
    """Only installing WSL or Docker needs one, and neither of these paths installs them."""
    st = machine({"python", "numpy", "wsl", "nextflow"})
    assert I.uninstall_plan(["nextflow"], st)["needs_restart"] is False
    assert I.update_plan(["nextflow"], st)["needs_restart"] is False
