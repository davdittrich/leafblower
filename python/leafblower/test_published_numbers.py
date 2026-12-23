"""Each number in docs/performance.md and the claim in README.md equals the
tracked result files, at the precision that the page prints (leafblower-zz5n).
"""

import csv
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

# Table columns that hold a number, and the CSV column of each.
COLUMNS = {c: c for c in ("wall_s", "max_error", "max_w", "min_w", "n_eff", "n", "m_cell")}
COLUMNS.update({"margins": "n_margins", "categories": "n_categories", "m_cell / n": "m_cell_over_n"})


def _csv_rows():
    rows = {}
    for name in ("oris_vs_competitors.csv", "greenkhorn_sinkhorn_vs_pot.csv"):
        with open(REPO_ROOT / "benchmarks" / "results" / name, newline="") as f:
            for row in csv.DictReader(f):
                rows[row["input_class"], row["arm"]] = row
    return rows


def _cells(line):
    return [c.strip() for c in re.split(r"(?<!\\)\|", line.strip())[1:-1]]


def _tables(text):
    """Yield (nearest heading, header cells, body rows) for each table."""
    heading, block = "", []
    for line in text.splitlines() + [""]:
        if line.startswith("|"):
            block.append(_cells(line))
            continue
        if block:
            yield heading, block[0], block[2:]
            block = []
        if line.startswith("#"):
            heading = line


def _same(printed, value):
    """True if `value` rounded to the digits of `printed` reads as `printed`."""
    printed = printed.strip("`*").replace(",", "")
    if printed == "—" or value == "NA":
        return printed == "—" and value == "NA"
    mantissa, e, _ = printed.partition("e")
    digits = len(mantissa.partition(".")[2])
    return format(float(value), f".{digits}{'e' if e else 'f'}") == printed


def test_performance_tables_match_the_result_files():
    rows = _csv_rows()
    seen, classes, wrong = [], [], []
    text = (REPO_ROOT / "docs" / "performance.md").read_text(encoding="utf-8")
    for heading, header, body in _tables(text):
        if header[0] == "arm":
            input_class = re.search(r"`(\w+)`", heading).group(1)
            for cells in body:
                arm = re.match(r"`([^`]+)`", cells[0]).group(1)
                key = (input_class, arm)
                seen.append(key)
                if key not in rows:
                    wrong.append(f"{key}: not in the result files")
                    continue
                assert len(cells) == len(header), f"{key}: short or long row"
                for column, printed in zip(header[1:], cells[1:]):
                    if column == "requested tolerance":
                        continue
                    if not _same(printed, rows[key][COLUMNS[column]]):
                        wrong.append(f"{key} {column}: page {printed}, file {rows[key][COLUMNS[column]]}")
        elif header[0] == "input class":
            for cells in body:
                input_class = cells[0].strip("`")
                classes.append(input_class)
                of_class = [r for (c, _), r in rows.items() if c == input_class]
                assert len(cells) == len(header), f"{input_class}: short or long row"
                for column, printed in zip(header[1:], cells[1:]):
                    name = COLUMNS.get(column.strip("`"))
                    if not of_class or not name or not all(_same(printed, r[name]) for r in of_class):
                        wrong.append(f"{input_class} {column}: page {printed}")
        else:
            # A new kind of table must be added here, so that no number escapes.
            assert header[0] in ("", "Method"), f"unchecked table: {header}"
    wrong += [f"{key}: missing from the page" for key in rows if key not in seen]
    wrong += [f"{key}: twice on the page" for key in set(seen) if seen.count(key) > 1]
    wrong += [f"{c}: missing from the input classes" for c in {c for c, _ in rows} - set(classes)]
    assert not wrong, "\n".join(wrong)


def test_readme_claim_matches_the_result_file():
    text = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    claim = re.compile(
        r"`medium_100k_5margins`\s+\(([\d,]+)\s+rows,\s+(\d+)\s+margins\),\s+`leafblower_oris`\s+takes\s+"
        r"([\d.]+)\s+s\s+with\s+a\s+max\s+margin\s+error\s+of\s+([\d.e+-]+)\s+and\s+`n_eff`\s+([\d,]+\.\d+)"
    )
    found = claim.findall(text)
    assert len(found) == 1, "README.md holds exactly one measured claim"
    row = _csv_rows()["medium_100k_5margins", "leafblower_oris"]
    for column, printed in zip(("n", "n_margins", "wall_s", "max_error", "n_eff"), found[0]):
        assert _same(printed, row[column]), f"{column}: README {printed}, file {row[column]}"
    rest = claim.sub("", text)
    assert not re.search(r"\d\s?s\b|\de[+-]\d|n_eff\D{0,3}\d", rest), "a second measured claim"
