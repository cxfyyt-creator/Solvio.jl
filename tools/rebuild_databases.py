#!/usr/bin/env python3
"""rebuild_databases.py - Rebuild JSON databases from PHREEQC .dat files and audit each difference.

Use after changes to the converter (``dat2json.py``) require regenerating the published JSON databases.
Prove that the rebuild changes only the explicitly declared fields and entries.

## Audit procedure

Construct the expected output and compare it exactly with the new parse.

1. Start with the existing JSON. For each phase, add ``formula``
   after ``name`` and ``aqueous_stoich`` after ``products``,
   matching the converter's key order.
2. Optionally remove spurious phases caused by records leaking across blocks. Require all of:
   * ``reaction == products == {name: 1.0}`` (an identity with no actual reaction).
   * ``log_k_25C == 0``
   * The name is a block header or occurs more than once in the old data.
   Reject the removal and report it if any of the three criteria is unmet.
3. Compare the expected result exactly with the new parse:
   * Equal -> the full rebuild is the expected minimal change. Use the new parse.
   * Different -> the full rebuild introduces undeclared differences, for example when the repository JSON is older than the converter.
     Use the minimal-change result and report the differing fields.
4. Before writing, verify that ``formula`` is nonempty and equals the first reactant in ``reaction``.

These checks constrain the written result to
the existing JSON plus formula fields and the explicitly declared removals of spurious phases.

Usage::

    python tools/rebuild_databases.py --phreeqc-dir "<installation-directory>"           # Audit only
    python tools/rebuild_databases.py --phreeqc-dir "<installation-directory>" --write   # Write after a passing audit
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys
import tempfile
from collections import Counter

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dat2json  # noqa: E402

PACKAGE_ROOT = pathlib.Path(__file__).resolve().parent.parent
DB_DIR = PACKAGE_ROOT / "database"

# Map JSON filenames to source .dat filenames explicitly, even though their stems currently match.
DATABASES = {
    "phreeqc": "phreeqc.dat",
    "llnl": "llnl.dat",
    "pitzer": "pitzer.dat",
    "wateq4f": "wateq4f.dat",
}

BLOCK_HEADER_SET = frozenset(dat2json.BLOCK_HEADERS)


# ------------------------------------------------------------------ Spurious phase detection

def is_phantom(entry, name_counts):
    """Determine whether a phase entry was introduced by records leaking across blocks.

    Require all three conditions:
      * reaction == products == {name: 1.0}   (an identity with no actual reaction)
      * log_k_25C == 0                        (real identity phases can have a nonzero logK, e.g. CO2(g) = -1.468)
      * The name is a block header or occurs more than once in the old data (GAS_BINARY_PARAMETERS or repeated H2O(g)).
    """
    name = entry.get("name")
    if entry.get("log_k_25C") != 0:
        return False
    rct = entry.get("reaction") or {}
    prod = entry.get("products") or {}
    if list(rct.keys()) != [name] or rct.get(name) != 1.0:
        return False
    if prod != rct:
        return False
    return name in BLOCK_HEADER_SET or name_counts.get(name, 0) > 1


# ------------------------------------------------------------------ Expected output construction

def build_expected(old, fresh):
    """Construct the expected database from explicitly declared changes and report them.

    For each phase name in the existing JSON, choose its genuine entry and mark the remaining entries for removal.
    Verify each removal is spurious. Use the new parse only for ``formula`` and to identify genuine reactions.

    Return (expected, report_lines, ok).
    """
    lines = []
    ok = True

    fresh_phases = fresh.get("phases", [])
    fresh_by_name = {p["name"]: p for p in fresh_phases}
    old_phases = old.get("phases", [])
    old_counts = Counter(p["name"] for p in old_phases)

    # ---- 1. Select the genuine entry for each name and mark the remaining old entries for removal.
    chosen = {}
    dropped = []
    for entry in old_phases:
        name = entry["name"]
        ref = fresh_by_name.get(name)
        if ref is None:
            dropped.append(entry)                     # The name is absent from the new parse
            continue
        if name in chosen:
            dropped.append(entry)                     # Duplicate name: keep the first genuine entry
            continue
        if (entry.get("reaction") != ref.get("reaction") or
                entry.get("products") != ref.get("products")):
            dropped.append(entry)                     # Same name but a different reaction: spurious entry
            continue
        chosen[name] = entry

    # ---- 2. Verify that every entry marked for removal is spurious.
    phantom = [e for e in dropped if is_phantom(e, old_counts)]
    suspicious = [e for e in dropped if not is_phantom(e, old_counts)]
    if suspicious:
        ok = False
        lines.append("  ✗ {} entries marked for removal are genuine phases:".format(
            len(suspicious)))
        for entry in suspicious[:8]:
            lines.append("      {}".format(json.dumps(entry, ensure_ascii=False)[:150]))
        lines.append("    => Refusing to remove entries until possible converter data loss is investigated")
    if phantom:
        lines.append("  ✓ Removed {} spurious phases: {}".format(
            len(phantom), [p["name"] for p in phantom][:12]))
    if not dropped:
        lines.append("  No entries removed")

    # ---- 3. Require explicit confirmation for any phase in the new parse that was absent from the old JSON.
    added = [p["name"] for p in fresh_phases if p["name"] not in chosen]
    if added:
        ok = False
        lines.append("  ✗ {} phases in the new parse are absent from the original JSON: {}".format(
            len(added), added[:8]))

    # ---- 4. Add formula and aqueous_stoich to the existing entries.
    #        Match the converter's key order (formula after name, aqueous_stoich after products)
    #        so adding fields does not reorder the entire file and obscure the diff.
    expected = json.loads(json.dumps(old))
    expected_phases = []
    for entry in old_phases:
        if chosen.get(entry["name"]) is not entry:
            continue
        ref = fresh_by_name[entry["name"]]
        formula = ref["formula"]
        stoich = ref["aqueous_stoich"]
        reordered = {}
        for key, value in entry.items():
            reordered[key] = value
            if key == "name":
                reordered["formula"] = formula
            elif key == "products":
                reordered["aqueous_stoich"] = stoich
        expected_phases.append(reordered)
    expected["phases"] = expected_phases
    lines.append("  Expected phase count: {} -> {} ({} original entries)".format(
        len(old_phases), len(expected_phases), len(old_phases)))

    # ---- 5. Invariants for formula and aqueous_stoich
    bad_formula = []
    bad_stoich = []
    for phase in expected_phases:
        reactants = list((phase.get("reaction") or {}).items())
        first_reactant = reactants[0][0] if reactants else None
        if phase.get("formula") != first_reactant:
            bad_formula.append("{}: formula={!r}, first reactant={!r}".format(
                phase["name"], phase.get("formula"), first_reactant))
        # Net stoichiometry must match exactly: products − reactants after dropping the first reactant.
        nu = {}
        for nm, coef in (phase.get("products") or {}).items():
            nu[nm] = nu.get(nm, 0.0) + coef
        for nm, coef in reactants[1:]:
            nu[nm] = nu.get(nm, 0.0) - coef
        want = {nm: v for nm, v in nu.items() if abs(v) > 1e-15}
        got = phase.get("aqueous_stoich")
        if got != want:
            bad_stoich.append("{}: expected {!r}, got {!r}".format(phase["name"], want, got))
        # The net stoichiometry excludes the phase itself. An aqueous participant sharing the same name
        # can remain after positional removal, as with {CO2: 1} for CO2(g).
    if bad_formula:
        ok = False
        lines.append("  ✗ formula differs from the first reactant for {} entries, e.g. {}".format(
            len(bad_formula), bad_formula[:3]))
    else:
        lines.append("  ✓ All formulas match the first reactant in their reaction")
    if bad_stoich:
        ok = False
        lines.append("  ✗ aqueous_stoich differs from products−reactants for {} entries, e.g. {}".format(
            len(bad_stoich), bad_stoich[:3]))
    else:
        lines.append("  ✓ All aqueous_stoich values equal products − (reactants excluding the first)")

    return expected, lines, ok


def differing_top_level_keys(a, b):
    return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))


# ------------------------------------------------------------------ Processing one database

def _convert_to_dict(dat_path, db_name):
    with tempfile.TemporaryDirectory() as tmp:
        fresh_path = pathlib.Path(tmp) / (db_name + ".json")
        dat2json.convert(str(dat_path), str(fresh_path), db_name)
        with open(fresh_path, encoding="utf-8") as handle:
            return json.load(handle)


def _detect_format(path):
    """Detect the existing JSON format: indentation, line endings, and presence of a final newline.

    Preserve that format so adding a field does not reorder the file and expand
    the diff from 1694 to 90,000 lines, obscuring the substantive changes.
    """
    raw = path.read_bytes()
    newline = "\r\n" if b"\r\n" in raw else "\n"
    indent = 1
    for line in raw.split(b"\n"):
        stripped = line.lstrip(b" ")
        if stripped and stripped != line:
            indent = len(line) - len(stripped)
            break
    return newline, indent, raw.endswith(b"\n")


def _write_matching_format(path, data):
    newline, indent, trailing = _detect_format(path)
    text = json.dumps(data, indent=indent, ensure_ascii=False)
    if trailing:
        text += "\n"
    if newline != "\n":
        text = text.replace("\n", newline)
    # Write bytes to avoid translating \n to \r\n a second time in Windows text mode.
    with open(path, "wb") as handle:
        handle.write(text.encode("utf-8"))
    return newline, indent, trailing


def process_database(db_name, dat_name, source_dir, write):
    """Process one database. Return (ok, mode)."""
    json_path = DB_DIR / (db_name + ".json")
    dat_path = source_dir / dat_name
    print("=" * 68)
    print("{}  <-  {}".format(json_path.name, dat_path))
    if not json_path.is_file():
        print("  ✗ Existing JSON file not found: {}".format(json_path))
        return False, None
    if not dat_path.is_file():
        print("  ✗ Source .dat file not found: {}".format(dat_path))
        return False, None

    with open(json_path, encoding="utf-8") as handle:
        old = json.load(handle)
    fresh = _convert_to_dict(dat_path, db_name)

    expected, lines, ok = build_expected(old, fresh)
    for line in lines:
        print(line)

    if fresh == expected:
        mode = "full rebuild (exact match to expected output)"
    else:
        drift = differing_top_level_keys(fresh, expected)
        mode = "minimal changes (full rebuild has unexpected differences)"
        print("  ! Full rebuild differs from expected output in: {}".format(", ".join(drift)))
        print("  ! This JSON predates the current converter. Adopting the new parse would alter thermodynamic data.")
        print("  ! The written data retains the existing JSON plus formula and aqueous_stoich, with declared spurious phases removed.")

    if not ok:
        print("  => Audit failed. Output was left unchanged")
        return False, mode

    if write:
        newline, indent, trailing = _write_matching_format(json_path, expected)
        print("  => [{}] Wrote {} (indent={}, line ending={}, final newline={})".format(
            mode, json_path.name, indent, repr(newline), trailing))
    else:
        print("  => [{}] Audit passed. Use --write to save the changes".format(mode))
    return True, mode


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phreeqc-dir", required=True,
                        help="PHREEQC installation directory containing database/")
    parser.add_argument("--write", action="store_true",
                        help="write the audited result to database/*.json. Defaults to audit only")
    args = parser.parse_args(argv)

    source_dir = pathlib.Path(args.phreeqc_dir) / "database"
    if not source_dir.is_dir():
        print("Source directory not found: {}".format(source_dir))
        return 2

    all_ok = True
    for db_name, dat_name in DATABASES.items():
        ok, _ = process_database(db_name, dat_name, source_dir, args.write)
        all_ok = all_ok and ok

    print("=" * 68)
    print("Overall: {}".format("all checks passed" if all_ok else "some checks failed"))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
