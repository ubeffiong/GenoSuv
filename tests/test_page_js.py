"""The page's script must parse.

A JavaScript string broken across a line is a silent, total failure: the whole script stops
parsing, the page still renders, and nothing on it works. The only clue is one line in the
browser console. That exact mistake happened three times while the console was being built —
each time from a patch that wrote a real newline where it meant the two characters backslash-n
— so it is checked here rather than by opening a browser and clicking.
"""
from __future__ import annotations

from pathlib import Path

from genosuv import web

BACKSLASH = chr(92)
NEWLINE = chr(10)
SQ = chr(39)
DQ = chr(34)
BT = chr(96)


def unterminated_strings(script: str, base: int = 1) -> list:
    """Lines where a '...' or "..." string is still open at the end of the line.

    Walks the text tracking what it is inside: a string, a template literal (whose ${...} holds code, which
    may itself hold strings and templates), a regular-expression literal, a line comment, a block comment or
    an escape. A crude quote count flags every multi-line template, every apostrophe in a comment and every
    quote inside a regex such as /[&<>"]/. A broken string is reported once, on the line where it opens, and
    scanning goes on to its closing quote, so one mistake is one finding.
    """
    out: list = []
    stack: list = []                  # open template literals: each entry is the brace depth inside its current ${ }
    state = None                      # None (code) | ' | " | ` | // | /* | re
    in_class = False                  # inside [...] of a regex
    reported = False                  # the string now open has already been reported
    line = base
    prev = ""                         # last significant character of code, to tell division from a regex
    prev_word = ""
    i, n = 0, len(script)
    regex_after = set("(,=:[!&|?{};+-*%<>~^")
    while i < n:
        c = script[i]
        nxt = script[i + 1] if i + 1 < n else ""
        if c == NEWLINE:
            if state in (SQ, DQ):
                if not reported:
                    out.append(line)
                    reported = True   # one broken string is one finding; keep reading to its closing quote
            elif state in ("//", "re"):
                state = None
            line += 1
            i += 1
            continue
        if state in (SQ, DQ):
            if c == BACKSLASH:
                i += 2
                continue
            if c == state:
                state, prev, reported = None, "x", False
            i += 1
            continue
        if state == BT:
            if c == BACKSLASH:
                i += 2
                continue
            if c == BT:
                state, prev = None, "x"
            elif c == "$" and nxt == "{":
                stack.append(0)
                state = None
                prev = "{"
                i += 2
                continue
            i += 1
            continue
        if state == "/*":
            if c == "*" and nxt == "/":
                state = None
                i += 2
                continue
            i += 1
            continue
        if state == "//":
            i += 1
            continue
        if state == "re":
            if c == BACKSLASH:
                i += 2
                continue
            if c == "[":
                in_class = True
            elif c == "]":
                in_class = False
            elif c == "/" and not in_class:
                state, prev = None, "x"
            i += 1
            continue
        # ---- code
        if c in (SQ, DQ, BT):
            state = c
        elif c == "/" and nxt == "/":
            state = "//"
            i += 2
            continue
        elif c == "/" and nxt == "*":
            state = "/*"
            i += 2
            continue
        elif c == "/" and (prev in regex_after or prev == "" or prev_word in ("return", "typeof", "case", "in", "of")):
            state, in_class = "re", False
        elif c == "{" and stack:
            stack[-1] += 1
            prev = c
        elif c == "}" and stack:
            if stack[-1] == 0:
                stack.pop()
                state = BT            # back inside the template literal
            else:
                stack[-1] -= 1
                prev = c
        elif not c.isspace():
            prev = c
            if c.isalnum() or c in "_$":
                j = i
                while j < n and (script[j].isalnum() or script[j] in "_$"):
                    j += 1
                prev_word = script[i:j]
                prev = "x"
                i = j
                continue
        i += 1
    return out


def test_the_scanner_catches_the_mistake_it_is_meant_to_catch():
    """A guard nobody has seen fail is not a guard."""
    broken = "var a = " + SQ + "one" + NEWLINE + "two" + SQ + ";" + NEWLINE
    assert unterminated_strings(broken) == [1]


def test_the_scanner_does_not_cry_wolf():
    spans_lines = "var a = " + BT + "one" + NEWLINE + "two" + BT + ";" + NEWLINE
    assert unterminated_strings(spans_lines) == [], "template literals may span lines"
    comment = "/* it" + SQ + "s fine" + NEWLINE + "   here */" + NEWLINE
    assert unterminated_strings(comment) == [], "an apostrophe in a comment is not a string"
    line_comment = "// don" + SQ + "t" + NEWLINE + "var a = 1;" + NEWLINE
    assert unterminated_strings(line_comment) == []
    escaped = "var s = " + SQ + "it" + BACKSLASH + SQ + "s" + SQ + ";" + NEWLINE
    assert unterminated_strings(escaped) == []
    assert unterminated_strings("var a = 1;" + NEWLINE) == []
    regex = "const esc = s => s.replace(/[&<>" + DQ + "]/g, c => c);" + NEWLINE + "var b = 2;" + NEWLINE
    assert unterminated_strings(regex) == [], "a quote inside a regular expression is not a string"
    nested = "var h = " + BT + "<a>${x ? " + BT + "it" + SQ + "s ${y}" + BT + " : " + SQ + "n" + SQ + "}</a>" + BT + ";" + NEWLINE
    assert unterminated_strings(nested) == [], "templates nest inside ${...}"
    division = "var r = a / b; var s = " + SQ + "x" + SQ + " / 2;" + NEWLINE
    assert unterminated_strings(division) == []


def test_the_shipped_page_has_no_unterminated_string():
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    cut = page.index("<script>") + len("<script>")
    bad = unterminated_strings(page[cut:], base=page[:cut].count(NEWLINE) + 1)
    lines = page.split(NEWLINE)
    assert not bad, "unterminated string literal(s) in wizard.html: " + "; ".join(
        f"line {k}: {lines[k - 1].strip()[:90]}" for k in bad)
