"""Align high-precision PHREEQC rows with GeoChem points and retain every outcome."""
import csv
import json
import math
from pathlib import Path
import sys


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(rows)


def aligned_rows(case):
    rows = case["reference"]["rows"]
    if case["kind"] == "pressure":
        for i, (tc, patm) in enumerate(case["pressure_cases"]):
            origin, product = rows[2*i:2*i+2]
            if (origin["state"], product["state"], product["tc"], product["patm"]) != ("i_soln", "react", tc, patm):
                raise ValueError(f"PHREEQC pressure row misaligned for {tc} C, {patm} atm")
            if not math.isclose(product["gas_pressure"], patm, rel_tol=1e-10):
                raise ValueError(f"Wrong PHREEQC gas pressure for {tc} C, {patm} atm")
            if not product["n:CO2(g)"] > 0:
                raise ValueError(f"PHREEQC gas stock exhausted for {tc} C, {patm} atm")
        return list(enumerate(rows[1::2], 1))
    initial = rows[0]
    if initial["state"] != "i_soln" or not math.isclose(initial["W"], 1, abs_tol=1e-12):
        raise ValueError(f"Invalid PHREEQC initial row for {case['id']}")
    for key, value in case["initial"].items():
        if not math.isclose(value, initial["total:" + key], rel_tol=5e-10, abs_tol=2e-15):
            raise ValueError(f"Initial total mismatch {case['id']} {key}")
    doses = case.get("doses", [])
    for i, dose in enumerate(doses, 1):
        row = rows[i]
        if row["state"] != "react" or row["step"] != i or not math.isclose(row["dose"], dose, abs_tol=1e-12):
            raise ValueError(f"PHREEQC dose row misaligned for {case['id']} step {i}")
    return list(enumerate(rows))


def error_rows(case, step, ref, geo):
    values = geo.get("values", {})
    metrics = ["W", "pH", "pe", "I", "aw", "H_mol", "O_mol"]
    metrics += ["total:" + k for k in case["totals"]]
    metrics += ["m:" + k for k in case["species"]]
    phases = case["phase_order"] + case.get("si_only", [])
    metrics += ["si:" + k for k in phases] + ["n:" + k for k in case["phase_order"]]
    if case["kind"] == "pressure":
        metrics += ["phi"]
    for key in metrics:
        ref_value, gv = ref[key], values.get(key)
        if key == "H_mol" and "H" in geo.get("inventory", {}) and not case["phase_order"]:
            gv = geo["inventory"]["H"]
        if key == "O_mol" and "O" in geo.get("inventory", {}) and not case["phase_order"]:
            gv = geo["inventory"]["O"]
        if key.startswith("si:") and ref_value <= -99.98:
            status = "reference_si_unavailable"
        elif key.startswith("m:") and ref_value == 1e-99:
            status = "reference_m_unavailable"
        elif not geo.get("converged"):
            status = "geochem_not_converged"
        elif key == "pe" and gv is None:
            status = "pe_unresolved_or_not_applicable"
        elif gv is None:
            status = "geochem_metric_missing"
        else:
            status = "compared"
        delta = gv - ref_value if status == "compared" else None
        rel = delta / abs(ref_value) if delta is not None and ref_value != 0.0 else None
        log_delta = (math.log10(gv) - math.log10(ref_value)
                     if delta is not None and key.startswith("m:") and gv > 0 and ref_value > 0 else None)
        yield dict(case=case["id"], step=step, tc=ref["tc"], patm=ref["patm"], metric=key,
                   phreeqc=ref_value, geochem=gv, delta=delta, relative_delta=rel,
                   log10_m_delta=log_delta, status=status)


def summarize(steps, metrics):
    overall = []
    balance_keys = ("geochem_O_error_mol", "geochem_H_minus_2O_error_mol",
                    "geochem_max_element_error_mol", "geochem_charge_error_mol")
    for case in dict.fromkeys(row["case"] for row in steps):
        points = [row for row in steps if row["case"] == case]
        converged = [row for row in points if row["solver_converged"]]
        values = [row for row in metrics if row["case"] == case and row["status"] == "compared"]
        row = {"case": case, "converged": len(converged), "points": len(points)}
        for key in ("pH", "pe", "I", "si:", "n:"):
            sample = (abs(r["delta"]) for r in values if
                      (r["metric"].startswith(key) if key.endswith(":") else r["metric"] == key))
            row["max_abs_delta_" + key.rstrip(":")] = max(sample, default=None)
        # Express relative errors only for observables on a linear scale.
        # Keep every raw relative error, including trace values, in metrics.csv.
        linear = ("W", "I", "aw", "phi")
        top = max((r for r in values if abs(r["phreeqc"]) >= 1e-12
                   and (r["metric"] in linear or r["metric"].startswith(("m:", "n:", "total:")))),
                  key=lambda r: abs(r["relative_delta"]), default=None)
        row["max_abs_relative_error"] = abs(top["relative_delta"]) if top else None
        row["max_relative_metric"] = top["metric"] if top else None
        row["max_relative_step"] = top["step"] if top else None
        row["max_abs_balance_mol"] = max(
            (abs(point[key]) for point in converged for key in balance_keys if point[key] is not None),
            default=None)
        overall.append(row)
    return overall


def compare(run):
    cases = json.loads((run / "cases.json").read_bytes())
    results = json.loads((run / "geochem.json").read_bytes())["cases"]
    steps, metrics = [], []
    for case in cases:
        result = results[case["id"]]
        points = {pt["step"]: pt for pt in result["points"]}
        cumulative = 0.0
        for step, ref in aligned_rows(case):
            point = points.get(step, {})
            if point:
                expected_index = 2*step if case["kind"] == "pressure" else step+1
                if point["reference_index"] != expected_index:
                    raise ValueError(f"GeoChem alignment error for {case['id']} step {step}")
            gv = point.get("values", {})
            if case["kind"] == "reaction":
                cumulative = cumulative + ref["dose"] if case["incremental"] else ref["dose"]
            row = dict(case=case["id"], step=step, tc=ref["tc"], patm=ref["patm"],
                       cumulative_dose_mol=cumulative, solver_converged=point.get("converged", False),
                       iterations=point.get("iterations"), scaled_residual=point.get("residual"),
                       pe_status=point.get("pe_status"), seed=point.get("seed"),
                       reason=point.get("reason", result.get("case_error", "missing point" if not point else "")),
                       phreeqc_concentration_factor=1/ref["W"],
                       geochem_concentration_factor=1/gv["W"] if gv.get("W") else None)
            for k in ("W", "pH", "pe", "I", "aw"):
                row["phreeqc_" + k] = ref[k]
                row["geochem_" + k] = gv.get(k)
            if case["id"] == "ext02_ex4":
                origin = case["reference"]["rows"][0]
                row["phreeqc_N_mol"] = ref["aqmol:N"]
                row["geochem_N_mol"] = gv.get("aqmol:N")
                row["geochem_N_error_mol"] = point.get("inventory", {}).get("element_errors", {}).get("N")
                row["phreeqc_N_error_mol"] = ref["aqmol:N"] - origin["aqmol:N"]
                row["phreeqc_O_error_mol"] = ref["O_mol"] - (origin["O_mol"] - cumulative)
                row["phreeqc_H_minus_2O_error_mol"] = (
                    ref["H_mol"] - 2*ref["O_mol"] - (origin["H_mol"] - 2*origin["O_mol"]))
            balance = point.get("inventory", {})
            row["geochem_O_error_mol"] = balance.get("O_error")
            row["geochem_H_minus_2O_error_mol"] = balance.get("H_minus_2O_error")
            element_errors = [abs(x) for x in balance.get("element_errors", {}).values() if x is not None]
            row["geochem_max_element_error_mol"] = max(element_errors, default=None)
            row["geochem_charge_error_mol"] = balance.get("charge_error")
            row["geochem_H_minus_2O_equation"] = point.get("coupled_H2O_balance")
            for phase in case["phase_order"]:
                row["phreeqc_n:" + phase] = ref["n:" + phase]
                row["geochem_n:" + phase] = gv.get("n:" + phase)
            steps.append(row)
            metrics.extend(error_rows(case, step, ref, point))
    write_csv(run / "steps.csv", steps)
    write_csv(run / "metrics.csv", metrics)
    write_csv(run / "summary.csv", summarize(steps, metrics))
    print(f"{len(steps)} aligned states, {len(metrics)} metric rows")
    print(f"{sum(row['solver_converged'] for row in steps)}/{len(steps)} GeoChem converged")
    return steps


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
