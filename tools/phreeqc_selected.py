"""Generate PHREEQC input, run PHREEQC, and parse high-precision selected output.

Legacy .pqo output reports pH to three decimals and SI to two. That precision is insufficient for the
acceptance thresholds in plan §13.3 (pH/pe 1e-4 and SI 1e-5). Use tab-separated output from
`SELECTED_OUTPUT ... -high_precision true` for comparisons.

Design:
* Put `SELECTED_OUTPUT` first so it applies to every stage. PHREEQC retains it across `END`,
  so multistage cases (05/06/07) produce one output row per stage.
* `-reset false` preserves each row, including all 51 temperature states in case 02.
* Missing or duplicate columns and unparseable numbers raise errors. NaN is never interpreted as zero.
"""

from __future__ import annotations

import pathlib
import subprocess

#: PHREEQC SI sentinel for a phase excluded from the calculation (observed as -999.999).
SI_NOT_REPORTED = -999.0


class SelectedOutputError(RuntimeError):
    """Selected output is missing, malformed, or contains an unparseable value."""


def _phase_names(case: dict) -> list:
    names = [p["name"] for p in case.get("equilibrium_phases", [])]
    for g in case.get("gas_phases", []):
        if g["name"] not in names:
            names.append(g["name"])
    return names


def build_selected_block(case: dict, csv_path) -> str:
    """Build the SELECTED_OUTPUT block from the case manifest."""
    lines = [
        "SELECTED_OUTPUT 1",
        "    -file {}".format(str(csv_path).replace("\\", "/")),
        "    -reset false",
        "    -high_precision true",
        "    -pH true",
        "    -pe true",
        "    -water true",
        "    -ionic_strength true",
        "    -charge_balance true",
        "    -percent_error true",
    ]
    totals = list(case.get("compare_totals") or [])
    if totals:
        lines.append("    -totals " + " ".join(totals))
    phases = _phase_names(case)
    if phases:
        lines.append("    -equilibrium_phases " + " ".join(phases))
        lines.append("    -saturation_indices " + " ".join(phases))
    gases = [g["name"] for g in case.get("gas_phases", [])]
    if gases:
        lines.append("    -gases " + " ".join(gases))
    return "\n".join(lines) + "\n"


def augment_input(original_text: str, case: dict, csv_path) -> str:
    """Prepend SELECTED_OUTPUT while preserving the original chemical input."""
    return build_selected_block(case, csv_path) + original_text


def run_phreeqc(phreeqc_exe, database, input_path, pqo_path):
    """Run PHREEQC and return a CompletedProcess. The caller checks the output."""
    return subprocess.run(
        [str(phreeqc_exe), str(input_path), str(pqo_path), str(database)],
        capture_output=True,
        text=True,
    )


def _split(line: str) -> list:
    parts = line.rstrip("\r\n").split("\t")
    while parts and parts[-1].strip() == "":
        parts.pop()
    return [p.strip() for p in parts]


def parse_selected(path) -> tuple:
    """Parse a selected-output CSV file.

    Return `(header, rows)`, where `rows` is a `list[dict[str, float]]`.
    Raise SelectedOutputError for missing data or columns, duplicate column names, or unparseable values.
    """
    path = pathlib.Path(path)
    if not path.is_file():
        raise SelectedOutputError("selected output missing: {}".format(path))
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 1:
        raise SelectedOutputError("selected output is empty: {}".format(path))

    header = _split(lines[0])
    if not header:
        raise SelectedOutputError("selected output has an empty header: {}".format(path))
    seen = set()
    for name in header:
        if name in seen:
            raise SelectedOutputError(
                "duplicate column {!r} in {} — cannot select a unique column".format(name, path))
        seen.add(name)

    rows = []
    for lineno, line in enumerate(lines[1:], start=2):
        cells = _split(line)
        if len(cells) != len(header):
            raise SelectedOutputError(
                "{}:{} has {} cells, header has {} — missing columns cannot be treated as zero".format(
                    path, lineno, len(cells), len(header)))
        row = {}
        for name, cell in zip(header, cells):
            try:
                row[name] = float(cell)
            except ValueError:
                raise SelectedOutputError(
                    "{}:{} column {!r} is not a number: {!r}".format(
                        path, lineno, name, cell)) from None
        rows.append(row)

    if not rows:
        raise SelectedOutputError(
            "selected output {} has a header but no data rows".format(path))
    return header, rows


def last_row(rows: list) -> dict:
    """Return the final calculation stage. PHREEQC emits one row per calculation."""
    return rows[-1]


def si_is_reported(value: float) -> bool:
    """PHREEQC uses -999.999 for a phase excluded from the calculation."""
    return value > SI_NOT_REPORTED
