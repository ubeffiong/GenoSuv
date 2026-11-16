"""A structure drawn in an offline page: read the file, join it to the variation, and renumber nothing.

The dashboard has no network, so a structure view can only show coordinates placed in the file when it was
built. That makes the reading the part worth testing, and three mistakes the part worth guarding:

* a ligand, a water or a second model treated as residues of the chain;
* a residue with an insertion code quietly renumbered, which shifts every position after it;
* a count of genomes at a residue shown below the small-cell limit.

The drawing itself is the browser's; what is checked here is that what reaches it is right.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import pdbio                                               # noqa: E402
from genosuv.cli import main                                           # noqa: E402

NL = chr(10)
TAB = chr(9)


def atom(serial, name, resname, chain, resnum, x, y, z, record="ATOM  ", alt=" ", icode=" "):
    """One PDB ATOM line, in the column positions the format fixes."""
    return (f"{record}{serial:5d} {name:^4s}{alt}{resname:>3s} {chain}{resnum:4d}{icode}   "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00")


def pdb_file(path: Path, lines) -> Path:
    path.write_text(NL.join(lines) + NL + "END" + NL, encoding="utf-8")
    return path


def chain_of(n=6, chain="A", start=1):
    return [atom(i, "CA", "ALA", chain, start + i - 1, float(i), float(i % 3), 0.0) for i in range(1, n + 1)]


# ---------------------------------------------------------------- reading PDB
def test_only_the_chains_own_alpha_carbons_are_read(tmp_path):
    lines = chain_of(4) + [
        atom(90, "CB", "ALA", "A", 2, 9.0, 9.0, 9.0),                   # not an alpha carbon
        atom(91, "CA", "HOH", "A", 300, 8.0, 8.0, 8.0, record="HETATM"),  # a water is not a residue
        atom(92, "CA", "ALA", "B", 1, 7.0, 7.0, 7.0),                   # another chain
    ]
    got = pdbio.read(pdb_file(tmp_path / "s.pdb", lines), chain="A")
    assert [r["resnum"] for r in got["residues"]] == [1, 2, 3, 4]
    assert got["chains"] == ["A", "B"]
    assert got["residues"][1]["x"] == 2.0


def test_only_the_first_model_is_read(tmp_path):
    lines = ["MODEL        1"] + chain_of(3) + ["ENDMDL", "MODEL        2"] + chain_of(3, start=1) + ["ENDMDL"]
    got = pdbio.read(pdb_file(tmp_path / "s.pdb", lines), chain="A")
    assert len(got["residues"]) == 3                                    # not 6


def test_one_position_per_residue_when_there_are_alternates(tmp_path):
    lines = chain_of(3) + [atom(50, "CA", "ALA", "A", 2, 99.0, 99.0, 99.0, alt="B")]
    got = pdbio.read(pdb_file(tmp_path / "s.pdb", lines), chain="A")
    assert len(got["residues"]) == 3
    assert all(r["x"] != 99.0 for r in got["residues"])                 # the first alternate wins, not the last


def test_an_insertion_code_is_reported_and_never_renumbered(tmp_path):
    lines = chain_of(3) + [atom(40, "CA", "GLY", "A", 2, 5.0, 5.0, 5.0, icode="A")]
    got = pdbio.read(pdb_file(tmp_path / "s.pdb", lines), chain="A")
    assert [r["resnum"] for r in got["residues"]] == [1, 2, 3]
    assert got["skipped_insertions"] == ["2A"]


def test_a_missing_chain_and_a_file_that_is_not_a_structure_both_say_so(tmp_path):
    f = pdb_file(tmp_path / "s.pdb", chain_of(3))
    with pytest.raises(pdbio.StructureError) as e:
        pdbio.read(f, chain="Z")
    assert "chain 'Z' is not in this structure" in str(e.value)
    plain = tmp_path / "notes.txt"
    plain.write_text("this is not a structure" + NL, encoding="utf-8")
    with pytest.raises(pdbio.StructureError):
        pdbio.read(plain, chain="A")


# ---------------------------------------------------------------- reading mmCIF
def test_mmcif_is_read_the_same_way(tmp_path):
    head = ["data_test", "loop_", "_atom_site.group_PDB", "_atom_site.id", "_atom_site.label_atom_id",
            "_atom_site.label_alt_id", "_atom_site.label_comp_id", "_atom_site.auth_asym_id",
            "_atom_site.auth_seq_id", "_atom_site.pdbx_PDB_ins_code", "_atom_site.Cartn_x",
            "_atom_site.Cartn_y", "_atom_site.Cartn_z", "_atom_site.pdbx_PDB_model_num"]
    rows = [f"ATOM {i} CA . ALA A {i} ? {float(i):.3f} 0.000 0.000 1" for i in range(1, 5)]
    rows += ["HETATM 90 CA . HOH A 300 ? 9.000 9.000 9.000 1",          # a water
             "ATOM 91 CA . ALA A 1 ? 50.000 0.000 0.000 2",             # the second model
             "ATOM 92 CB . ALA A 2 ? 9.000 9.000 9.000 1"]              # not an alpha carbon
    (tmp_path / "s.cif").write_text(NL.join(head + rows) + NL + "#" + NL, encoding="utf-8")
    got = pdbio.read(tmp_path / "s.cif", chain="A")
    assert [r["resnum"] for r in got["residues"]] == [1, 2, 3, 4]
    assert got["residues"][0]["x"] == 1.0


# ---------------------------------------------------------------- joining to the variation
def test_the_trace_is_centred_and_counts_below_k_are_withheld():
    residues = [{"chain": "A", "resnum": i, "icode": "", "resname": "ALA", "x": float(i), "y": 0.0, "z": 0.0}
                for i in range(1, 5)]
    sites = {1: {"n_samples": 9, "frequency": 0.3}, 2: {"n_samples": 2, "frequency": 0.07}, 99: {"n_samples": 8, "frequency": 0.2}}
    tr = pdbio.trace(residues, sites, offset=0, k=5, total=30)
    xs = [p["x"] for p in tr["points"]]
    assert abs(sum(xs)) < 1e-6                                          # centred on its own middle
    by_pos = {p["pos"]: p for p in tr["points"]}
    assert by_pos[1]["n"] == 9 and by_pos[1]["f"] == 0.3
    assert by_pos[2]["n"] is None and by_pos[2]["f"] == 0.07            # the share stays, the count goes
    assert by_pos[3]["n"] is None and by_pos[3]["f"] is None            # no substitution seen here
    assert tr["matched"] == 2 and tr["unmatched"] == [99]


def test_the_offset_converts_structure_numbering_to_the_genes_own():
    residues = [{"chain": "A", "resnum": 107, "icode": "", "resname": "SER", "x": 0.0, "y": 0.0, "z": 0.0}]
    tr = pdbio.trace(residues, {100: {"n_samples": 7, "frequency": 0.5}}, offset=7, k=5)
    assert tr["points"][0]["pos"] == 100 and tr["points"][0]["res"] == 107
    assert tr["points"][0]["n"] == 7 and tr["matched"] == 1


# ---------------------------------------------------------------- the command
def test_the_command_writes_a_trace_only_when_a_structure_is_given(tmp_path):
    sites = tmp_path / "gpc_site_frequencies.tsv"
    sites.write_text(TAB.join(["pos", "ref", "n_samples", "frequency"]) + NL
                     + TAB.join(["1", "A", "9", "0.3"]) + NL
                     + TAB.join(["2", "A", "2", "0.07"]) + NL, encoding="utf-8")
    out = tmp_path / "structure"
    assert main(["structure", str(sites), "--outdir", str(out)]) == 0
    assert (out / "gpc_variation.cxc").is_file()
    assert not (out / "gpc_structure_trace.tsv").exists()               # no structure, no trace

    f = pdb_file(tmp_path / "s.pdb", chain_of(4))
    assert main(["structure", str(sites), "--pdb", str(f), "--chain", "A", "--k", "5", "--outdir", str(out)]) == 0
    from genosuv import metadata
    trace = metadata.read_tsv(out / "gpc_structure_trace.tsv")
    assert len(trace) == 4
    by_pos = {int(r["pos"]): r for r in trace}
    assert by_pos[1]["n"] == "9" and by_pos[2]["n"] == ""               # 2 of 9 is withheld
    status = json.loads((out / "gpc_structure_status.json").read_text(encoding="utf-8"))
    assert status["chain"] == "A" and status["residues"] == 4 and status["sites_matched"] == 2


def test_the_command_refuses_a_chain_that_is_not_there(tmp_path, capsys):
    sites = tmp_path / "sites.tsv"
    sites.write_text(TAB.join(["pos", "ref", "n_samples", "frequency"]) + NL + TAB.join(["1", "A", "9", "0.3"]) + NL,
                     encoding="utf-8")
    f = pdb_file(tmp_path / "s.pdb", chain_of(3))
    assert main(["structure", str(sites), "--pdb", str(f), "--chain", "Q", "--outdir", str(tmp_path / "o")]) == 1
    assert "chain 'Q' is not in this structure" in capsys.readouterr().out


# ---------------------------------------------------------------- the panel
def test_the_panel_says_what_it_needs_and_then_draws_what_it_has(tmp_path):
    import dashrun
    from genosuv import dashboard

    fx = dashrun.make_results(tmp_path)
    panels = {pid: p for pk in dashboard.build(fx["results"], kind="lineage", generated="2026-01-01 00:00")["packs"]
              for pid, p in pk["panels"].items()}
    assert panels["gpc_structure"]["status"] == "not_assessed"
    assert "pdb_file" in panels["gpc_structure"]["need"]

    d = Path(fx["results"]) / "10_gpc" / "structure"
    d.mkdir(parents=True, exist_ok=True)
    (d / "gpc_structure_trace.tsv").write_text(
        TAB.join(["pos", "res", "name", "x", "y", "z", "n", "f"]) + NL
        + NL.join(TAB.join([str(i), str(i), "ALA", str(i * 1.0), "0.0", "0.0",
                            "9" if i == 1 else "", "0.3" if i == 1 else ("0.07" if i == 2 else "")])
                  for i in range(1, 6)) + NL, encoding="utf-8")
    (d / "gpc_structure_status.json").write_text(json.dumps(
        {"chain": "A", "residues": 5, "sites_matched": 2, "sites_unmatched": [99], "skipped_insertions": ["2A"],
         "offset": 7, "k": 5, "samples": 30, "source": "4ZJF.pdb"}), encoding="utf-8")
    panel = {pid: p for pk in dashboard.build(fx["results"], kind="lineage", generated="2026-01-01 00:00")["packs"]
             for pid, p in pk["panels"].items()}["gpc_structure"]
    assert panel["status"] == "ok", panel.get("need")
    assert len(panel["points"]) == 5 and panel["chain"] == "A"
    withheld = [p for p in panel["points"] if p["f"] and p["n"] is None]
    assert withheld and withheld[0]["p"] == 2
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    masked = [r for r in panel["table"]["rows"] if r[cols["Position"]] == 2]
    assert masked and str(masked[0][cols["Genomes"]]).startswith("<")
    assert "+7" in panel["note"] and "99" in panel["note"] and "insertion code" in panel["note"]
