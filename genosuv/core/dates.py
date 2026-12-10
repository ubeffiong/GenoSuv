"""Reading an ISO date out of a cell. The other date readers in the code base differ on purpose (day-first workbook dates, partial dates,
decimal years, several formats); they are listed with the reason in tests/test_core_primitives.py."""
import datetime as dt


def iso_date(v, strip: bool = True):
    """The date in the first ten characters of `v` ('2024-03-05', '2024-03-05T10:00'), or None. `strip=False` keeps leading blanks, which then fail."""
    try:
        text = str(v if v is not None else "")
        return dt.date.fromisoformat((text.strip() if strip else text)[:10])
    except (TypeError, ValueError):
        return None
