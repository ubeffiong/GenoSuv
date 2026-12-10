"""Explanatory notes live in hover tooltips, not on the page: the engine, the markers in the page, and the safe fall-backs."""
import re
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "genosuv" / "data"
JS = (DATA / "help.js").read_text(encoding="utf-8")
CSS = (DATA / "help.css").read_text(encoding="utf-8")
PAGE = (DATA / "wizard.html").read_text(encoding="utf-8")


def test_the_tooltip_engine_exists_and_is_keyboard_friendly():
    for needle in ("'mouseover'", "'focusin'", "'focusout'", "role: 'tooltip'", "'aria-describedby'", "e.key === 'Escape'", "convertNotes"):
        assert needle in JS, needle
    assert "innerHTML" not in JS            # built from DOM calls, so a note cannot inject markup


def test_help_icons_have_no_native_title_that_would_double_the_tooltip():
    block = JS[JS.index("function helpButton"):JS.index("document.addEventListener('click'")]
    assert "title:" not in block and "'aria-label': 'Help: '" in block


def test_tooltip_lives_inside_an_open_dialog_so_it_is_not_hidden_behind_it():
    assert "dialog[open]" in JS


def test_one_note_system_not_two():
    """The page already folds long notes into (i) buttons drawn by its own tooltip; help notes reuse those buttons and the page's folding skips them."""
    assert "'class': 'ninfo'" in JS and "'data-tip': text" in JS
    assert "[data-nofold],.hnote'" in PAGE
    anchor = re.search(r"function tipAnchor.*", JS).group(0)
    assert "[data-tip]" not in anchor, "the ? tooltip must not also answer to the page's (i) buttons"


def test_every_field_help_line_is_a_note_that_moves_into_a_tooltip():
    assert 'class="h"' not in PAGE, "field help should be class=\"h hnote\" so it becomes an (i) tooltip"
    assert PAGE.count('class="h hnote"') >= 15


def test_the_step_card_folds_into_the_step_help_icon():
    assert 'class="card about hnote" data-tip-into="#stephead h2 > .gs-help-btn"' in PAGE


def test_warnings_and_the_security_footnote_stay_on_the_page():
    assert re.search(r'class="mut footnote"', PAGE)            # the local-use-only security notice
    assert 'class="mut footnote hnote"' not in PAGE
    assert not re.search(r'class="err[^"]*hnote', PAGE) and not re.search(r'class="warn[^"]*hnote', PAGE)


def test_a_note_stays_visible_when_there_is_no_icon_to_hold_it():
    # the note is hidden only after its icon exists; a missing target leaves it showing
    assert "its icon is not there (yet): the note stays visible" in JS
    assert "if (!dataEl) return;" in JS       # no help data at all: nothing is converted


def test_tooltip_css_uses_page_tokens_and_hides_in_print():
    assert "#gs-tip" in CSS and ".hnote[hidden]" in CSS
    assert "var(--card" in CSS and "var(--line" in CSS
    assert "@media print" in CSS and re.search(r"@media print\{[^}]*gs-tip", CSS)
