import pytest


@pytest.fixture(autouse=True)
def _isolated_home(tmp_path_factory, monkeypatch):
    """Tests must never read or write the developer's real ~/.genosuv (saved working folder, personal defaults)."""
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path_factory.mktemp("genosuv_home")))
    monkeypatch.delenv("GENOSUV_WORKDIR", raising=False)


@pytest.fixture(autouse=True)
def _clean_job_table():
    """JOBS is process-global; a job still finishing from a previous test must not make this test think a run is active."""
    from genosuv import web
    import time
    for _ in range(50):                                  # let jobs from the previous test finish (they are short)
        if not any(j["state"] == "running" for j in web.JOBS.values()):
            break
        time.sleep(0.2)
    web.JOBS.clear()
    yield
