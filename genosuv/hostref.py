"""Download the host (human) reference genome from NCBI for host read removal.

Two references are offered, both from NCBI's public genome FTP over HTTPS (RefSeq assemblies):

  t2t     T2T-CHM13v2.0, GCF_009914755.1  (complete; the recommended default)
  grch38  GRCh38.p14,    GCF_000001405.40 (the long-standing reference; use it to match older work)

The file (about 0.9 GB compressed, about 3.1 GB as FASTA) is streamed to disk, checked against NCBI's own MD5 listing, unpacked to a plain .fna
(the settings check needs a file that starts with '>'), and the compressed copy is deleted. A finished, verified file is reused rather than
downloaded again. Nothing here is patient data; only a public reference is fetched. No file is ever left half-written under its final name.
"""
from __future__ import annotations

import gzip
import hashlib
import shutil
import urllib.request
from pathlib import Path

BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/"
HOSTS = {
    "t2t": {"label": "Human T2T-CHM13v2.0 (recommended)", "acc": "GCF_009914755.1", "dir": "GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0",
            "stem": "GCF_009914755.1_T2T-CHM13v2.0_genomic", "approx_gb": 3.1},
    "grch38": {"label": "Human GRCh38.p14", "acc": "GCF_000001405.40", "dir": "GCF/000/001/405/GCF_000001405.40_GRCh38.p14",
               "stem": "GCF_000001405.40_GRCh38.p14_genomic", "approx_gb": 3.2},
}
UA = {"User-Agent": "genosuv"}


class HostRefError(Exception):
    pass


def options() -> list:
    return [{"id": k, "label": v["label"], "accession": v["acc"], "approx_gb": v["approx_gb"]} for k, v in HOSTS.items()]


def _url(which: str, name: str) -> str:
    h = HOSTS[which]
    return f"{BASE}{h['dir']}/{name}"


def _open(url: str, opener=urllib.request.urlopen, timeout: int = 120):
    try:
        from . import ncbi
        url = ncbi.sign(url) if "eutils" in url else url
    except Exception:  # noqa: BLE001
        pass
    return opener(urllib.request.Request(url, headers=UA), timeout=timeout)


def expected_md5(which: str, opener=urllib.request.urlopen) -> str:
    """NCBI's md5checksums.txt lists '<md5>  ./<file>' for the folder; return the one for the genomic FASTA."""
    h = HOSTS[which]
    name = h["stem"] + ".fna.gz"
    with _open(_url(which, "md5checksums.txt"), opener) as r:
        for line in r.read().decode("utf-8", "replace").splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[1].lstrip("./") == name:
                return parts[0].lower()
    raise HostRefError(f"NCBI's checksum list has no entry for {name}")


def _looks_like_fasta(p: Path) -> bool:
    try:
        with open(p, "rb") as fh:
            return fh.read(1) == b">"
    except OSError:
        return False


def fetch(which: str, dest_dir, log=print, opener=urllib.request.urlopen, chunk: int = 1 << 20) -> dict:
    """Returns {path, which, accession, bytes, reused}. Raises HostRefError with a plain reason."""
    if which not in HOSTS:
        raise HostRefError(f"unknown reference '{which}' (choose: {', '.join(HOSTS)})")
    h = HOSTS[which]
    dest = Path(dest_dir)
    dest.mkdir(parents=True, exist_ok=True)
    final = dest / (h["stem"] + ".fna")
    marker = dest / (h["stem"] + ".fna.verified")           # written only after the checksum matched and the unpack finished
    if final.is_file() and marker.is_file() and final.stat().st_size > 1_000_000_000 and _looks_like_fasta(final):
        log(f"already downloaded and verified: {final}")
        return {"path": str(final), "which": which, "accession": h["acc"], "bytes": final.stat().st_size, "reused": True}
    free = shutil.disk_usage(dest).free
    need = int((h["approx_gb"] + 1.2) * 1e9)
    if free < need:
        raise HostRefError(f"not enough free space in {dest}: {free / 1e9:.1f} GB free, about {need / 1e9:.1f} GB needed (download plus unpacked file). "
                           "Choose another folder.")
    log(f"reading NCBI's checksum for {h['acc']} ...")
    try:
        want = expected_md5(which, opener)
    except HostRefError:
        raise
    except Exception as e:  # noqa: BLE001
        raise HostRefError(f"could not reach NCBI ({type(e).__name__}: {e}). Check the internet connection and try again.")
    gz = dest / (h["stem"] + ".fna.gz.part")
    md5 = hashlib.md5()
    done, last = 0, -1
    log(f"downloading {h['label']} ({h['acc']}) from NCBI to {dest} ...")
    try:
        with _open(_url(which, h["stem"] + ".fna.gz"), opener, timeout=300) as r, open(gz, "wb") as out:
            total = int(r.headers.get("Content-Length") or 0) if hasattr(r, "headers") else 0
            while True:
                b = r.read(chunk)
                if not b:
                    break
                out.write(b)
                md5.update(b)
                done += len(b)
                pct = int(100 * done / total) if total else -1
                if pct != last and (pct % 5 == 0 or pct < 0):
                    last = pct
                    log(f"  downloaded {done / 1e6:.0f} MB" + (f" of {total / 1e6:.0f} MB ({pct}%)" if total else ""))
    except Exception as e:  # noqa: BLE001
        gz.unlink(missing_ok=True)
        raise HostRefError(f"the download stopped ({type(e).__name__}: {e}). Nothing was kept; run it again.")
    if md5.hexdigest() != want:
        gz.unlink(missing_ok=True)
        raise HostRefError("the downloaded file does not match NCBI's checksum, so it was deleted (a network problem is the usual cause). Try again.")
    log("checksum matches NCBI's. Unpacking ...")
    part = dest / (h["stem"] + ".fna.part")
    try:
        with gzip.open(gz, "rb") as src, open(part, "wb") as dst:
            shutil.copyfileobj(src, dst, 1 << 22)
        if not _looks_like_fasta(part):
            raise HostRefError("the unpacked file is not a FASTA file")
        part.replace(final)
        marker.write_text(f"{h['acc']} md5(gz)={want}\n", encoding="utf-8")
    except HostRefError:
        part.unlink(missing_ok=True)
        raise
    except Exception as e:  # noqa: BLE001
        part.unlink(missing_ok=True)
        raise HostRefError(f"unpacking failed ({type(e).__name__}: {e}). Check the free space in {dest}.")
    finally:
        gz.unlink(missing_ok=True)
    log(f"ready: {final}")
    return {"path": str(final), "which": which, "accession": h["acc"], "bytes": final.stat().st_size, "reused": False}
