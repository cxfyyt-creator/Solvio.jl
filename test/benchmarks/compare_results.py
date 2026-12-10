"""Compare GeoChem and PHREEQC results for the ten cases (R0 rebuild).

Usage::

    python test/260921_10test/compare_results.py --output <run-directory> [--baseline <directory>]

Inputs, all under ``--output``:
* ``geochem/case_status.json`` — final GeoChem state for each case, including absolute mole amounts.
* ``geochem/02_..._steps.csv`` — all 51 temperature states for case 02.
* ``phreeqc/<stem>.selected.csv`` — high-precision PHREEQC selected output (see tools/phreeqc_selected.py).

Outputs: ``comparison.json`` and ``known_failures.json``.

Changes from the earlier version (plan §6 R0.2 and §13.3):
* Parse tab-separated ``-high_precision`` output in place of three-decimal ``.pqo`` text.
* Compare both **concentrations** and **absolute mole amounts**. Earlier results had similar concentrations
  but differed by 3.5% in absolute amounts because water mass was untracked.
* Missing columns, NaN/Inf, and parse errors are failures.
* Classify failures against each case's ``known_issues`` to track new and resolved failures between runs.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import re
import sys

CASE_DIR = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(CASE_DIR.parent.parent / "tools"))

import phreeqc_selected as ps  # noqa: E402


# ---------------------------------------------------------------- Tolerances and comparisons

def load_json(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def compare_scalar(geochem, phreeqc, rel_tol, abs_tol, near_zero_abs):
    """Return ``(ok, delta, kind)``. If either input is None, return ``(False, None, 'missing')``."""
    if geochem is None or phreeqc is None:
        return False, None, "missing"
    if not (math.isfinite(geochem) and math.isfinite(phreeqc)):
        return False, None, "non_finite"
    delta = geochem - phreeqc
    scale = max(abs(geochem), abs(phreeqc))
    if scale <= near_zero_abs:
        return abs(delta) <= abs_tol, delta, "near_zero"
    return abs(delta) <= abs_tol + rel_tol * scale, delta, "relative"


# ---------------------------------------------------------------- Classification

# Temperature-path metric names look like ``step12.si_Gypsum``. Strip the step number before classifying.
# Otherwise the "step" prefix rule groups all such metrics under phase_inventory.
# In one run, this mislabeled 51 SI failures as phase inventory (si 58 became 7; phase_inventory 53 became 104)
# and sent the subsequent investigation toward the wrong subsystem.
_STEP_PREFIX = re.compile(r"^step\d+\.")


def categorize(metric_name):
    """Classify failures by type (plan §6 R0: water, pe, loader, SI, or pending diagnosis).

    Derive the failure type independently of the case's known_issues.
    Keeping the two separate makes new failures visible even when a case has known issues.
    """
    name = _STEP_PREFIX.sub("", metric_name)
    if name == "mass_H2O" or name.endswith(".mass_H2O"):
        return "water"
    if name.endswith(".moles"):
        return "water"          # Absolute inventories depend on water mass, so failing to track water mass causes this check to fail.
    if name == "pe":
        return "pe"
    if name == "pe_status":
        return "pe"
    if name.startswith("si_"):
        return "si"
    if name.startswith("phase_"):
        return "phase_inventory"
    if name in ("geochem_status", "geochem_failed"):
        return "initialization"
    if name in ("phreeqc_selected_output",):
        # An unreadable reference output is an infrastructure failure. Exclude it from known_issues
        # so a broken reference remains visible as a failure.
        return "infrastructure"
    return "to_be_diagnosed"


# Allowed terms in ``known_issues`` default to the categories returned by ``categorize()``.
# An explicit alias table maps plan-level names to these categories.
#
# Case 09 declares ``loader``, but loader failures appear under
# ``phase_inventory`` or ``si``. Without a mapping, the declaration would never match.
# Require an explicit mapping or raise an error so unmatched declarations remain visible.
KNOWN_ISSUE_ALIASES = {"loader": ("phase_inventory", "si")}
ALLOWED_KNOWN_ISSUES = frozenset(
    {"water", "pe", "si", "phase_inventory", "initialization"}
) | frozenset(KNOWN_ISSUE_ALIASES)


def expanded_issues(case):
    """Expand a case's ``known_issues`` into the set of categories returned by ``categorize()``.

    Raise an error for unregistered terms so declarations cannot go unused silently.
    """
    issues = set()
    for token in case.get("known_issues") or []:
        if token not in ALLOWED_KNOWN_ISSUES:
            raise ValueError(
                "case {}: unknown known_issues token {!r}; allowed: {}".format(
                    case.get("id"), token, sorted(ALLOWED_KNOWN_ISSUES)))
        issues.update(KNOWN_ISSUE_ALIASES.get(token, (token,)))
    return issues


def declared(case, category):
    """Return whether the case manifest declares this failure as a known issue.

    ``declared`` is an annotation only. It has no effect on ``passed`` or ``all_passed``.
    Count every failure. Track progress through R1–R6 with
    ``new_failures_vs_baseline`` and ``resolved_failures_vs_baseline``.
    """
    return category in expanded_issues(case)


def metric(case_id, name, geochem, phreeqc, ok, delta, kind, case=None):
    """Build one comparison record.

    ``ok`` has three states:
    * ``True`` — the numerical comparison passed.
    * ``False`` — the comparison failed.
    * ``None`` — no numerical comparison was made, for example when both engines report a phase absent.
      Count this separately as ``absent_both``, outside both passes and failures.
    """
    entry = {
        "case_id": case_id,
        "metric": name,
        "geochem": geochem,
        "phreeqc": phreeqc,
        "delta": delta,
        "comparison": kind,
        "passed": None if ok is None else bool(ok),
        "category": None,
        "declared": None,
    }
    if ok is False:
        entry["category"] = categorize(name)
        entry["declared"] = declared(case, entry["category"]) if case else None
    return entry


# ---------------------------------------------------------------- Main comparisons

def compare_case(case, tol, status, phreeqc_rows):
    """Compare one case's final stage. Return ``(metrics, failures)``."""
    rules = tol["rules"]
    metrics = []
    failures = []
    case_id = case["id"]
    g = status.get(case_id, {})
    g_ok = g.get("status") == "ok"
    p = ps.last_row(phreeqc_rows)

    def add(name, gv, pv, rel_tol, abs_tol, near_zero_abs):
        ok, delta, kind = compare_scalar(gv, pv, rel_tol, abs_tol, near_zero_abs)
        entry = metric(case_id, name, gv, pv, ok, delta, kind, case)
        metrics.append(entry)
        if not ok:
            failures.append(entry)
        return entry

    if not g_ok:
        # Record one failure and skip numerical comparisons when GeoChem produces no state.
        entry = metric(case_id, "geochem_status", g.get("status"), "ok", False, None,
                       "missing", case)
        metrics.append(entry)
        failures.append(entry)
        return metrics, failures

    add("pH", g.get("pH"), p.get("pH"), 0.0, rules["phreeqc_pH_abs_log_unit"], 0.0)
    pe_status = g.get("pe_status")
    if pe_status is None:
        if g.get("redox_mode") == "free" or g.get("pe_fixed") is False:
            pe_status = "unresolved"
        elif g.get("redox_mode") == "fixed" or g.get("pe_fixed") is True:
            pe_status = "prescribed"

    expectation = case.get("pe_expectation") or {}
    expected_pe_status = expectation.get("status")
    if expected_pe_status is not None:
        status_ok = pe_status == expected_pe_status
        status_entry = metric(case_id, "pe_status", pe_status, expected_pe_status,
                              status_ok, 0.0 if status_ok else None,
                              "categorical", case)
        status_entry["reason"] = expectation.get("reason")
        metrics.append(status_entry)
        if not status_ok:
            failures.append(status_entry)

    if pe_status == "unresolved":
        # An unresolved state's internal pe is only a Newton seed. Keep the
        # reference visible, but do not report a numeric mismatch against it.
        pe_entry = metric(case_id, "pe", None, p.get("pe"), None, None,
                          "unresolved", case)
        pe_entry["pe_status"] = pe_status
        pe_entry["pe_guess"] = g.get("pe_guess", g.get("pe"))
        pe_entry["expected_pe_status"] = expected_pe_status
        pe_entry["reason"] = expectation.get("reason")
        metrics.append(pe_entry)
    elif pe_status == "not_applicable":
        pe_entry = metric(case_id, "pe", None, p.get("pe"), None, None,
                          "not_applicable", case)
        pe_entry["pe_status"] = pe_status
        pe_entry["expected_pe_status"] = expected_pe_status
        pe_entry["reason"] = expectation.get("reason")
        metrics.append(pe_entry)
    else:
        # New runners publish the certified value in pe_final. For older fixed
        # runs without status metadata, retain the prescribed numeric field.
        geochem_pe = (g.get("pe_final") if pe_status in ("prescribed", "identified")
                      else g.get("pe"))
        if expected_pe_status is None or pe_status == expected_pe_status:
            add("pe", geochem_pe, p.get("pe"), 0.0,
                rules["phreeqc_pe_abs_log_unit"], 0.0)
    add("mu", g.get("ionic_strength_mol_kgw"), p.get("mu"), 0.0,
        rules["phreeqc_nontrace_species_rel"] * abs(p.get("mu") or 1.0),
        rules["trace_species_abs_activity"])
    add("mass_H2O", g.get("water_mass_kg"), p.get("mass_H2O"),
        rules["phreeqc_water_rel"], rules["water_H_O_balance_atol_mol"],
        rules["near_zero_phase_mol_abs"])

    for element in case.get("compare_totals", []):
        molality_key = "total_{}_mol_kgw".format(element)
        moles_key = "total_{}_mol".format(element)
        add("total_{}.molality".format(element), g.get(molality_key), p.get(element),
            rules["phreeqc_nontrace_species_rel"], rules["element_balance_atol_mol"],
            rules["trace_species_abs_activity"])
        p_moles = None if p.get(element) is None else p[element] * p.get("mass_H2O", 0.0)
        add("total_{}.moles".format(element), g.get(moles_key), p_moles,
            rules["phreeqc_nontrace_inventory_rel"], rules["element_balance_atol_mol"],
            rules["trace_species_abs_activity"])

    for phase in case.get("equilibrium_phases", []) + case.get("gas_phases", []):
        name = phase["name"]
        si_key = "si_" + name
        p_si = p.get(si_key)
        if p_si is not None and not ps.si_is_reported(p_si):
            p_si = None
        g_si = (g.get("si") or {}).get(name)
        add("si_" + name, g_si, p_si, 0.0, rules["phreeqc_si_abs"], 0.0)

        p_mol = p.get(name)
        g_phase = (g.get("phases") or {}).get(name)
        g_mol = None if g_phase is None else g_phase["remaining_mol"]
        near_zero = rules["near_zero_phase_mol_abs"]
        if g_mol is None and p_mol is not None and abs(p_mol) <= near_zero:
            # GeoChem omits the fully dissolved phase and PHREEQC reports approximately zero. Both indicate absence.
            # This agreement has no numerical comparison. The plan excludes missing values from passes,
            # so record ok=None and count it separately as absent_both.
            metrics.append(metric(case_id, "phase_{}.mol".format(name), None, p_mol,
                                  None, None, "absent_both", case))
        else:
            add("phase_{}.mol".format(name), g_mol, p_mol,
                rules["phreeqc_nontrace_inventory_rel"], near_zero, near_zero)

    return metrics, failures


def compare_temperature_path(case, tol, steps_csv, phreeqc_rows):
    """Compare every state along the temperature path.

    Read phase and element names exclusively from the case manifest.
    The plan forbids hard-coding minerals or cases. Column names correspond to
    ``write_temperature_path`` in ``geochem/run_cases.jl``.
    """
    rules = tol["rules"]
    metrics = []
    failures = []
    case_id = case["id"]
    phase_names = [p["name"] for p in case.get("equilibrium_phases") or []]
    elements = list(case.get("compare_totals") or [])
    with open(steps_csv, newline="", encoding="utf-8") as handle:
        steps = list(csv.DictReader(handle))
    # The first PHREEQC row is the initial solution. Each subsequent row is one temperature step.
    if len(phreeqc_rows) - 1 != len(steps):
        entry = metric(case_id, "temperature_path.stage_count", len(steps),
                       len(phreeqc_rows) - 1, False, None, "missing", case)
        return [entry], [entry]
    for index, (step, p) in enumerate(zip(steps, phreeqc_rows[1:]), start=1):
        if int(float(step["step"])) != index:
            entry = metric(case_id, "temperature_path.step_index", step["step"], index,
                           False, None, "missing", case)
            metrics.append(entry)
            failures.append(entry)
            continue
        pairs = [
            ("pH", float(step["pH"]), p.get("pH"), 0.0, rules["phreeqc_pH_abs_log_unit"], 0.0),
            ("mu", float(step["ionic_strength_mol_kgw"]), p.get("mu"), 0.0,
             rules["phreeqc_nontrace_species_rel"] * abs(p.get("mu") or 1.0),
             rules["trace_species_abs_activity"]),
            ("mass_H2O", float(step["water_mass_kg"]), p.get("mass_H2O"),
             rules["phreeqc_water_rel"], rules["water_H_O_balance_atol_mol"],
             rules["near_zero_phase_mol_abs"]),
        ]
        for el in elements:
            pairs.append((
                "total_{}.molality".format(el),
                float(step["{}_total_mol_kgw".format(el)]), p.get(el),
                rules["phreeqc_nontrace_species_rel"], rules["element_balance_atol_mol"],
                rules["trace_species_abs_activity"]))
        for nm in phase_names:
            pairs.append((
                "si_{}".format(nm), float(step["si_{}".format(nm)]), p.get("si_{}".format(nm)),
                0.0, rules["phreeqc_si_abs"], 0.0))
        for nm in phase_names:
            raw = step["{}_remaining_mol".format(nm)]
            pairs.append((
                "phase_{}.mol".format(nm), None if raw == "" else float(raw), p.get(nm),
                rules["phreeqc_nontrace_inventory_rel"], rules["near_zero_phase_mol_abs"],
                rules["near_zero_phase_mol_abs"]))
        for name, gv, pv, rel_tol, abs_tol, near_zero_abs in pairs:
            if gv is None and pv is not None and abs(pv) <= near_zero_abs:
                # Apply the same rule as at the final state. Mutual phase absence is an agreement without a numerical comparison.
                metrics.append(metric(case_id, "step{}.{}".format(index, name), None, pv,
                                      None, None, "absent_both", case))
                continue
            ok, delta, kind = compare_scalar(gv, pv, rel_tol, abs_tol, near_zero_abs)
            entry = metric(case_id, "step{}.{}".format(index, name), gv, pv, ok, delta,
                           kind, case)
            metrics.append(entry)
            if not ok:
                failures.append(entry)
    return metrics, failures


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True, help="benchmark run directory")
    parser.add_argument("--baseline", default=None, help="baseline directory for identifying new and resolved failures")
    args = parser.parse_args(argv)

    out = pathlib.Path(args.output).resolve()
    manifest = load_json(CASE_DIR / "cases.json")
    tol = load_json(CASE_DIR / "tolerances.json")

    status_path = out / "geochem" / "case_status.json"
    if not status_path.is_file():
        print("missing geochem case_status.json: {}".format(status_path))
        return 2
    status = load_json(status_path)

    all_metrics = []
    all_failures = []
    per_case = []
    for case in manifest["cases"]:
        stem = case["stem"]
        csv_path = out / "phreeqc" / (stem + ".selected.csv")
        try:
            _, rows = ps.parse_selected(csv_path)
        except ps.SelectedOutputError as exc:
            # Pass a case dictionary or None. A string causes `declared() -> expanded_issues()`
            # to call .get on a str and raise AttributeError,
            # which would crash the comparator before it can record the invalid reference output.
            entry = metric(case["id"], "phreeqc_selected_output", None, None, False,
                           None, "missing", case)
            entry["detail"] = str(exc)
            all_metrics.append(entry)
            all_failures.append(entry)
            per_case.append({"case_id": case["id"], "stem": stem,
                             "metrics": [entry], "failures": [entry],
                             "passed": False})
            continue

        metrics, failures = compare_case(case, tol, status, rows)
        # Read all_stages_required from the case manifest to select stepwise comparisons.
        semantics = case.get("stage_semantics") or {}
        if semantics.get("all_stages_required") is True:
            steps = out / "geochem" / (stem + "_steps.csv")
            if steps.is_file():
                m2, f2 = compare_temperature_path(case, tol, steps, rows)
                metrics += m2
                failures += f2
            else:
                entry = metric(case["id"], "temperature_path.steps_csv", None, None,
                               False, None, "missing", case)
                metrics.append(entry)
                failures.append(entry)

        all_metrics += metrics
        all_failures += failures
        per_case.append({
            "case_id": case["id"], "stem": stem,
            "geochem_status": status.get(case["id"], {}).get("status", "missing"),
            "phreeqc_rows": len(rows),
            "n_metrics": len(metrics), "n_failures": len(failures),
            "n_absent_both": sum(1 for m in metrics
                                  if m["comparison"] == "absent_both"),
            "n_unresolved_pe": sum(1 for m in metrics
                                   if m["comparison"] == "unresolved"),
            "metrics": metrics, "failures": failures,
            "expected_pe_status": (case.get("pe_expectation") or {}).get("status"),
            "actual_pe_status": (status.get(case["id"], {}).get("pe_status") or
                                 ("unresolved" if status.get(case["id"], {}).get(
                                     "redox_mode") == "free" else None)),
            "passed": not failures,
        })

    # New and resolved failures relative to the baseline
    new_failures, resolved_failures = [], []
    if args.baseline:
        base_path = pathlib.Path(args.baseline) / "known_failures.json"
        if base_path.is_file():
            base = {(f["case_id"], f["metric"]) for f in load_json(base_path)["failures"]}
            now = {(f["case_id"], f["metric"]) for f in all_failures}
            new_failures = sorted(now - base)
            resolved_failures = sorted(base - now)

    # Classify failures by physical type using the metric name, independently of case declarations.
    # Record separately whether the case's known_issues covers the failure.
    # This keeps newly observed failures visible even when a known issue applies.
    by_category = {}
    by_declared = {"declared": [], "undeclared": []}
    for f in all_failures:
        record = {"case_id": f["case_id"], "metric": f["metric"],
                  "category": f.get("category"), "declared": f.get("declared")}
        by_category.setdefault(f.get("category") or "unclassified", []).append(record)
        by_declared["declared" if f.get("declared") else "undeclared"].append(record)

    # Report mutual phase absence separately from passes and failures.
    absent_both = [{"case_id": m["case_id"], "metric": m["metric"]}
                   for m in all_metrics if m["comparison"] == "absent_both"]
    unresolved_pe = [{"case_id": m["case_id"], "metric": m["metric"],
                      "pe_status": m.get("pe_status"),
                      "pe_guess": m.get("pe_guess"),
                      "expected_pe_status": m.get("expected_pe_status"),
                      "reason": m.get("reason"),
                      "phreeqc": m.get("phreeqc")}
                     for m in all_metrics if m["comparison"] == "unresolved"]
    expected_unresolved_pe = [m for m in unresolved_pe
                              if m["expected_pe_status"] == "unresolved"]
    unexpected_unresolved_pe = [m for m in unresolved_pe
                                if m["expected_pe_status"] != "unresolved"]

    report = {
        "schema_version": 1,
        "output_dir": str(out),
        "n_cases": len(manifest["cases"]),
        "n_cases_passed": sum(1 for c in per_case if c["passed"]),
        "n_metrics": len(all_metrics),
        "n_failures": len(all_failures),
        "n_absent_both": len(absent_both),
        "absent_both": absent_both,
        "n_unresolved_pe": len(unresolved_pe),
        "unresolved_pe": unresolved_pe,
        "n_expected_unresolved_pe": len(expected_unresolved_pe),
        "n_unexpected_unresolved_pe": len(unexpected_unresolved_pe),
        "unexpected_unresolved_pe": unexpected_unresolved_pe,
        "tolerances_locked": tol.get("locked"),
        "cases": per_case,
    }
    with open(out / "comparison.json", "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, ensure_ascii=False)

    known = {
        "schema_version": 1,
        "output_dir": str(out),
        "baseline_dir": args.baseline,
        "n_failures": len(all_failures),
        "n_declared_known": len(by_declared["declared"]),
        "n_undeclared": len(by_declared["undeclared"]),
        "n_absent_both": len(absent_both),
        "absent_both": absent_both,
        "n_unresolved_pe": len(unresolved_pe),
        "unresolved_pe": unresolved_pe,
        "n_expected_unresolved_pe": len(expected_unresolved_pe),
        "n_unexpected_unresolved_pe": len(unexpected_unresolved_pe),
        "unexpected_unresolved_pe": unexpected_unresolved_pe,
        "by_category": by_category,
        "by_declared": by_declared,
        "failures": [{"case_id": f["case_id"], "metric": f["metric"],
                      "category": f.get("category"),
                      "declared": f.get("declared"),
                      "geochem": f["geochem"], "phreeqc": f["phreeqc"],
                      "delta": f["delta"]} for f in all_failures],
        "new_failures_vs_baseline": new_failures,
        "resolved_failures_vs_baseline": resolved_failures,
    }
    with open(out / "known_failures.json", "w", encoding="utf-8") as handle:
        json.dump(known, handle, indent=2, ensure_ascii=False)

    print("case  status    metrics  failures  absent_both  unresolved_pe  expected_pe")
    for c in per_case:
        print("{:5s} {:9s} {:7d} {:8d} {:11d} {:13d} {:12s}".format(
            c["case_id"], c.get("geochem_status", "-"), c["n_metrics"],
            c["n_failures"], c["n_absent_both"], c["n_unresolved_pe"],
            c.get("expected_pe_status") or "unspecified"))
    print("total: {} metrics, {} failures, {} cases passed, {} absent_both, "
          "{} unresolved pe ({} expected, {} unexpected)".format(
        len(all_metrics), len(all_failures), report["n_cases_passed"],
        len(absent_both), len(unresolved_pe), len(expected_unresolved_pe),
        len(unexpected_unresolved_pe)))
    print("failure categories: {}".format(
        {k: len(v) for k, v in sorted(by_category.items())}))
    print("declared-known: {}  undeclared: {}".format(
        len(by_declared["declared"]), len(by_declared["undeclared"])))
    if args.baseline:
        print("new failures vs baseline: {}".format(len(new_failures)))
        print("resolved vs baseline: {}".format(len(resolved_failures)))
    return 1 if all_failures or unexpected_unresolved_pe else 0


if __name__ == "__main__":
    raise SystemExit(main())
