"""Minimal, dependency-free .xlsx reader (first sheet or named sheet)."""
from __future__ import annotations
import re
import os
import zipfile
from pathlib import Path
import xml.etree.ElementTree as ET

_M = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def _col_index(ref: str) -> int:
    letters = re.match(r"[A-Z]+", ref).group(0)
    n = 0
    for ch in letters:
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_xlsx(path, sheet: str | None = None) -> list[list[str]]:
    """Return rows as lists of strings (empty string for blanks), column-aligned."""
    try:
        z = zipfile.ZipFile(path)
    except PermissionError:
        # Excel / a sync client may hold the file open; a copy (shared read) usually succeeds
        import shutil, tempfile
        tmp = Path(tempfile.mkdtemp()) / Path(path).name
        try:
            shutil.copyfile(path, tmp)
        except PermissionError as e:
            ok = False
            if os.name == "nt":  # Win32 CopyFile opens with different sharing than Python's open()
                import ctypes
                ok = bool(ctypes.windll.kernel32.CopyFileW(str(path), str(tmp), False))
            if not ok:
                raise PermissionError(f"cannot read {path}: close it in Excel (or copy it elsewhere) and try again") from e
        z = zipfile.ZipFile(tmp)
    with z:
        names = z.namelist()
        shared: list[str] = []
        if "xl/sharedStrings.xml" in names:
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall(_M + "si"):
                shared.append("".join(t.text or "" for t in si.iter(_M + "t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        sheets = wb.find(_M + "sheets").findall(_M + "sheet")
        target = sheets[0]
        if sheet:
            matches = [s for s in sheets if s.get("name") == sheet]
            if not matches:
                raise KeyError(f"sheet {sheet!r} not found; have {[s.get('name') for s in sheets]}")
            target = matches[0]
        rid = target.get(_R + "id")
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        part = None
        for rel in rels:
            if rel.get("Id") == rid:
                part = rel.get("Target")
        part = part.lstrip("/")
        if not part.startswith("xl/"):
            part = "xl/" + part
        rows: list[list[str]] = []
        for row in ET.fromstring(z.read(part)).iter(_M + "row"):
            cells: dict[int, str] = {}
            for c in row.findall(_M + "c"):
                idx = _col_index(c.get("r"))
                t = c.get("t")
                v = c.find(_M + "v")
                if t == "s" and v is not None:
                    val = shared[int(v.text)]
                elif t == "inlineStr":
                    val = "".join(x.text or "" for x in c.iter(_M + "t"))
                else:
                    val = v.text if v is not None and v.text is not None else ""
                cells[idx] = val
            if cells:
                width = max(cells) + 1
                rows.append([cells.get(i, "") for i in range(width)])
            else:
                rows.append([])
    return rows


def read_xlsx_records(path, sheet: str | None = None) -> list[dict[str, str]]:
    rows = read_xlsx(path, sheet)
    if not rows:
        return []
    header = [h.strip() for h in rows[0]]
    out = []
    for r in rows[1:]:
        if not any(x.strip() for x in r):
            continue
        r = r + [""] * (len(header) - len(r))
        out.append({h: r[i] for i, h in enumerate(header) if h})
    return out
