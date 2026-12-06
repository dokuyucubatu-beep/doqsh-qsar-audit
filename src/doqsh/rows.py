"""Row-level conventions shared by every audit entry point."""
import math


def weight(row, line):
    """Return the row's `w` value. A missing column or blank cell counts as 1."""
    text = (row.get("w") or "").strip() or "1"
    try:
        value = float(text)
    except ValueError:
        value = math.nan
    if not math.isfinite(value):
        raise ValueError(f"Row {line}: w must be a finite number.")
    if value < 0:
        raise ValueError(f"Row {line}: negative weight.")
    return value


def is_masked(row, line):
    """True when w = 0: the row is excluded from fitting and audit computations."""
    return weight(row, line) == 0


def csv_safe(text):
    """Prefix a quote when a spreadsheet could read the cell as a formula."""
    if text.startswith(("\t", "\r")) or text.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + text
    return text
