#!/usr/bin/env python3
"""Download LASV S/L segment sequences from NCBI and build the reference panel (see build_lasv_panel.py).

Network required. Sends only the tool name to NCBI (no personal details).
    python tools/fetch_lasv_panel.py --outdir runs/261031/refs
"""
import argparse, json, subprocess, sys, time, urllib.parse, urllib.request
from pathlib import Path

EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url, tries=4):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=180).read().decode()
        except Exception:
            time.sleep(3 * (i + 1))
    raise RuntimeError("NCBI request failed: " + url[:120])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--outdir", required=True)
    ap.add_argument("--rep-d", type=float, default=0.05)
    a = ap.parse_args()
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    fa, tt = open(out / "lasv_all.fasta", "w"), open(out / "lasv_all_titles.tsv", "w", encoding="utf-8")
    for seg, rng in (("S", "3200:3600"), ("L", "7000:7500")):
        term = f'txid11620[Organism] AND {rng}[SLEN] AND (segment {seg} OR "{seg} segment")'
        r = json.loads(get(EU + "esearch.fcgi?" + urllib.parse.urlencode(
            {"db": "nuccore", "term": term, "retmax": 3000, "retmode": "json", "tool": "genosuv"})))["esearchresult"]
        ids = r["idlist"]
        print(f"{seg}: {len(ids)} records", flush=True)
        for i in range(0, len(ids), 100):
            b = ",".join(ids[i:i + 100])
            s = json.loads(get(EU + "esummary.fcgi?" + urllib.parse.urlencode(
                {"db": "nuccore", "id": b, "retmode": "json", "tool": "genosuv"})))["result"]
            for u in s["uids"]:
                x = s[u]
                tt.write(f"{x['accessionversion']}\t{seg}\t{x['title']}\t{x.get('subname', '')}\t{x.get('createdate', '')}\n")
            txt = get(EU + "efetch.fcgi?" + urllib.parse.urlencode(
                {"db": "nuccore", "id": b, "rettype": "fasta", "retmode": "text", "tool": "genosuv"}))
            fa.write(txt if txt.endswith("\n") else txt + "\n")
            time.sleep(0.4)
    fa.close(); tt.close()
    subprocess.check_call([sys.executable, str(Path(__file__).with_name("build_lasv_panel.py")), "--fasta", str(out / "lasv_all.fasta"),
                           "--titles", str(out / "lasv_all_titles.tsv"), "--outdir", str(out), "--rep-d", str(a.rep_d)])
    print("PANEL_OK", out / "lasv_refs.fasta")


if __name__ == "__main__":
    main()
