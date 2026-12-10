"""partial-genome and the CLI's plain-language file errors."""
import json

import pytest

from genosuv import cli, partial


def _rows():
    return [
        {"sample": "S01", "total_reads": "9000", "mapped_reads": "10", "breadth_1X_R1|S": "0.8", "breadth_10X_R1|S": "0.2", "breadth_100X_R1|S": "0",
         "breadth_1X_R2|L": "0.1", "breadth_10X_R2|L": "0", "breadth_100X_R2|L": "0"},
        {"sample": "S02", "total_reads": "9000", "mapped_reads": "0", "breadth_1X_R1|S": "0", "breadth_10X_R1|S": "", "breadth_100X_R1|S": "0",
         "breadth_1X_R2|L": "0", "breadth_10X_R2|L": "0", "breadth_100X_R2|L": "0"},
    ]


def test_sensitivity_counts_and_blank_is_not_zero():
    t, segs, notes = partial.per_sample(_rows())
    assert segs == ["L", "S"]
    s = partial.sensitivity(t, segs)
    assert s["by_segment_and_depth"]["S_1X"]["reach"]["70%"] == 1
    assert s["by_segment_and_depth"]["S_10X"]["measured"] == 1       # the blank is unmeasured, not 0
    assert any("empty" in n for n in notes)
    assert "S01" not in json.dumps(s)                                # counts only


def test_bad_inputs_raise_a_sentence_that_says_what_to_do():
    for rows, word in (([], "empty"), ([{"x": "1"}], "'sample'"), ([{"sample": "a"}], "breadth")):
        with pytest.raises(partial.PartialError) as e:
            partial.per_sample(rows)
        assert word in str(e.value)


def test_missing_folder_and_file(tmp_path):
    with pytest.raises(partial.PartialError, match="not found"):
        partial.run(tmp_path / "nope")
    with pytest.raises(partial.PartialError, match="mapping step"):
        partial.run(tmp_path)


def test_cli_turns_file_errors_into_one_line(capsys):
    class A:
        cmd = "x"
        def f(self, a):
            raise FileNotFoundError(2, "No such file", "missing.tsv")
    assert cli._guarded(A()) == 1
    assert "missing.tsv" in capsys.readouterr().err
    class B:
        def f(self, a):
            raise ZeroDivisionError("a real bug")
    with pytest.raises(ZeroDivisionError):                           # bugs keep their traceback
        cli._guarded(B())
