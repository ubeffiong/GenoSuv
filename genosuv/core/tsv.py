"""One table reader. Nine modules each had their own `_read_tsv`, differing only in how they treat a missing file, comment lines, header
case and a row limit; this takes those as options so each caller keeps its behaviour and nothing else is copied.
"""
from __future__ import annotations

import csv
from pathlib import Path


def read_rows(path, *, delim: str = "\t", missing_ok: bool = True, comments: bool = False, normalise: bool = False,
              bom: bool = False, limit: int | None = None, errors: str = "strict", tolerant: bool = False) -> list:
    """The rows of a delimited file as dicts.

    missing_ok  a missing or empty file gives [] (False: the OSError propagates)
    comments    drop lines whose first non-blank character is '#'
    normalise   lower-case and strip header names, strip values, drop empty header cells (None values become '')
    bom         accept a UTF-8 byte-order mark
    limit       stop after this many rows
    errors      how undecodable bytes are handled ('strict' or 'replace')
    tolerant    an unreadable file or malformed CSV gives [] instead of raising
    """
    p = Path(path)
    try:
        if missing_ok and (not p.is_file() or p.stat().st_size == 0):
            return []
        with open(p, newline="", encoding="utf-8-sig" if bom or normalise else "utf-8", errors=errors) as fh:
            lines = (ln for ln in fh if not ln.lstrip().startswith("#")) if comments else fh
            out = []
            for i, r in enumerate(csv.DictReader(lines, delimiter=delim)):
                if limit is not None and i >= limit:
                    break
                if normalise:
                    r = {(k or "").strip().lower(): ("" if v is None else str(v).strip()) for k, v in r.items() if k}
                out.append(r)
            return out
    except (OSError, csv.Error, UnicodeDecodeError):
        if tolerant:
            return []
        raise
