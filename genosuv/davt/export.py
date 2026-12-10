"""Build and archive a DAVT payload from a results folder. Builds only: sending is `genosuv davt-push`, always an explicit separate step."""
from __future__ import annotations

from pathlib import Path

from ..dashboard import common as D
from . import builders, contract as C, envelope


class RestrictedRefused(PermissionError):
    pass


def export(results, out, tier: str = C.PUBLIC, confirm_restricted: bool = False, run_dir=None, k: int | None = None, geo_level: str | None = None,
           generated_at: str | None = None, submitter: dict | None = None, interface: str = "command line") -> dict:
    """Write <out>/payloads/<PayloadId>/ and return a summary. `submitter` {name, email, organisation, role, consent} overrides the saved profile. The restricted tier needs `confirm_restricted`; a public payload never carries
    restricted tables (the envelope validator enforces it)."""
    if tier not in (C.PUBLIC, C.RESTRICTED):
        raise ValueError("tier must be public or restricted")
    if tier == C.RESTRICTED and not confirm_restricted:
        raise RestrictedRefused("The restricted tier holds case-level results. It is built only with --confirm-restricted, and is sent only to an authenticated "
                                "endpoint on DAVT's secure side. Nothing was built.")
    from . import submitter as _sub
    R = D.Results(results, run_dir, k=k, geo_level=geo_level)
    c = builders.Ctx(R, k, geo_level)
    tables = builders.build_public(c) if tier == C.PUBLIC else builders.build_restricted(c)
    if not tables:
        raise ValueError("nothing could be built: " + "; ".join(f"{s['table']}: {s['reason']}" for s in c.skipped))
    env = envelope.make_envelope(tier=tier, run_id=c.run_id, pathogen=str(R.params.get("pathogen") or "lassa"), tables=tables, params=R.params, k=c.k,
                                 geo_level=c.geo, data_cutoff=builders.data_cutoff(c), out=Path(out), generated_at=generated_at,
                                 submitter=_sub.block(_sub.resolve(submitter, pipeline=R.params)), run_info=_sub.run_info(R.params, interface))
    folder = envelope.archive(env, out, notes=c.skipped)
    return {"payload_id": env["PayloadId"], "batch_id": env["BatchId"], "supersedes": env["Supersedes"], "folder": str(folder), "tier": tier,
            "kind": env["PayloadKind"], "schema_version": env["SchemaVersion"], "k": c.k, "geo_level": c.geo,
            "tables": {n: len(t["Rows"]) for n, t in env["Tables"].items()}, "skipped": c.skipped, "alerts": builders.link_id_alerts(c) + ([] if env.get("Submitter") else [
                "No submitter details (name, email, organisation) went into the payload (none given, or sharing was switched off): davt-push --send will refuse it. Set them with genosuv davt-submitter set."]),
            "data_cutoff": env["DataCutoff"], "submitter": (env.get("Submitter") or {}).get("Email")}
