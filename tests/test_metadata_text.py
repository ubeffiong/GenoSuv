"""prepare must accept a text metadata table, not only a workbook."""
from genosuv import metadata


def test_load_reads_tsv_and_csv(tmp_path):
    hdr = ["lab_id", "result", "state", "ct_gpc"]
    row = ["LAB/24/001", "POSITIVE", "edo", "21.5"]
    for name, sep in (("m.tsv", "\t"), ("m.csv", ",")):
        p = tmp_path / name
        p.write_text(sep.join(hdr) + "\n" + sep.join(row) + "\n", encoding="utf-8")
        recs, _ = metadata.load(p)
        assert len(recs) == 1 and recs[0]["lab_id"] == "LAB/24/001" and recs[0]["state"] == "Edo"
