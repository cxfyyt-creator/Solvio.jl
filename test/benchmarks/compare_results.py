"""对比 GeoChem 与 PHREEQC 的十案例结果（R0 重建版）。

用法::

    python test/260921_10test/compare_results.py --output <运行目录> [--baseline <目录>]

输入（都在 ``--output`` 下）：
* ``geochem/case_status.json``  —— GeoChem 端每个案例的最终状态读数（含绝对摩尔量）
* ``geochem/02_..._steps.csv``  —— 02 的全部 51 个温度状态
* ``phreeqc/<stem>.selected.csv`` —— PHREEQC 高精度 selected output（见 tools/phreeqc_selected.py）

输出：``comparison.json`` 与 ``known_failures.json``。

相对旧版的关键差别（计划 §6 R0.2 与 §13.3）：
* 不再解析只有 3 位小数的 ``.pqo`` 文本，改用 ``-high_precision`` 制表符输出。
* 同时比较**浓度**与**绝对摩尔量**。历史结果里浓度偶然接近 PHREEQC，
  但绝对量差 3.5%（水质量未跟踪），只比浓度会漏掉这个错误。
* 缺列、NaN/Inf、无法解析都算失败，绝不当作 0。
* 每个案例的失败按其 ``known_issues`` 分类，方便逐轮追踪"新增/消失的失败"。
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


# ---------------------------------------------------------------- 容差与比较

def load_json(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def compare_scalar(geochem, phreeqc, rel_tol, abs_tol, near_zero_abs):
    """返回 ``(ok, delta, kind)``；``geochem``/``phreeqc`` 为 None 时返回 ``(False, None, 'missing')``。"""
    if geochem is None or phreeqc is None:
        return False, None, "missing"
    if not (math.isfinite(geochem) and math.isfinite(phreeqc)):
        return False, None, "non_finite"
    delta = geochem - phreeqc
    scale = max(abs(geochem), abs(phreeqc))
    if scale <= near_zero_abs:
        return abs(delta) <= abs_tol, delta, "near_zero"
    return abs(delta) <= abs_tol + rel_tol * scale, delta, "relative"


# ---------------------------------------------------------------- 分类

# 温度路径的指标名形如 ``step12.si_Gypsum``。分类必须**先剥掉步号**再判语义。
# 否则 ``step...`` 会被 "step" 前缀规则整批吞成 phase_inventory：
# 实测会把 51 条 SI 失败贴成相库存失败（si 58 被报成 7，phase_inventory 53 被报成 104），
# 直接误导后续轮次的攻关方向。
_STEP_PREFIX = re.compile(r"^step\d+\.")


def categorize(metric_name):
    """按失败**性质**分类（计划 §6 R0 出门要求：水 / pe / loader / SI / 待诊断）。

    这是性质分类，与案例清单里声明的 known_issues 无关；两者分开记录，
    避免"把已知问题重新贴标签"来掩盖新失败。
    """
    name = _STEP_PREFIX.sub("", metric_name)
    if name == "mass_H2O" or name.endswith(".mass_H2O"):
        return "water"
    if name.endswith(".moles"):
        return "water"          # 绝对库存随水质量变化，水未跟踪必然失败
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
        # 基础设施失败：参考端输出无法解析。**故意不允许被 known_issues 声明**，
        # 否则"参考端坏了"可以被写成"已知问题"而静默通过。
        return "infrastructure"
    return "to_be_diagnosed"


# ``known_issues`` 里允许出现的词。默认就是 ``categorize()`` 的类别名；
# 另有一个显式别名表，用来登记"计划层面的名字"与"机器类别名"的对应关系。
#
# 为什么要显式登记：案例 09 声明的是 ``loader``，而加载器缺陷的症状落在
# ``phase_inventory`` / ``si`` 上。如果不做映射，``loader`` 会永远匹配不上，
# 变成"写了却静默不生效"的死声明。这里宁可硬报错 / 显式映射，也不允许静默失效。
KNOWN_ISSUE_ALIASES = {"loader": ("phase_inventory", "si")}
ALLOWED_KNOWN_ISSUES = frozenset(
    {"water", "pe", "si", "phase_inventory", "initialization"}
) | frozenset(KNOWN_ISSUE_ALIASES)


def expanded_issues(case):
    """把案例声明的 ``known_issues`` 展开成 ``categorize()`` 的类别集合。

    遇到未登记的词直接报错——避免出现"声明了但永远不会命中"的死声明。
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
    """该失败是否已被案例清单声明为已知问题。

    注意：``declared`` **只用于标注**，绝不参与 ``passed`` / ``all_passed`` 判定。
    所有失败都照常计入失败数；R1–R6 的进度以
    ``new_failures_vs_baseline`` / ``resolved_failures_vs_baseline`` 为准。
    """
    return category in expanded_issues(case)


def metric(case_id, name, geochem, phreeqc, ok, delta, kind, case=None):
    """构造一条比较记录。

    ``ok`` 是三态：
    * ``True``  —— 真实数值比对通过
    * ``False`` —— 失败
    * ``None``  —— **未做数值比对**（如两端都认为该相已消失）。既不算通过也不算失败，
      单独统计为 ``absent_both``，以遵守计划"缺失值不得当作通过"的要求。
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


# ---------------------------------------------------------------- 主比较

def compare_case(case, tol, status, phreeqc_rows):
    """比较单个案例的最终阶段。返回 (metrics, failures)。"""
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
        # GeoChem 未产出状态：记录为一个失败，不做数值比较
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
            # GeoChem 未记录该相（已完全溶解），PHREEQC 也 ≈0：两端一致认为该相消失。
            # 这是一致性观察，**不是数值比对**——按计划"缺失值不得当作通过"，
            # 记为 ok=None（不计通过也不计失败），单独统计为 absent_both。
            metrics.append(metric(case_id, "phase_{}.mol".format(name), None, p_mol,
                                  None, None, "absent_both", case))
        else:
            add("phase_{}.mol".format(name), g_mol, p_mol,
                rules["phreeqc_nontrace_inventory_rel"], near_zero, near_zero)

    return metrics, failures


def compare_temperature_path(case, tol, steps_csv, phreeqc_rows):
    """温度路径的全部步状态。

    相名与元素名一律从案例清单读取，**不硬编码任何矿物名或元素名**
    （计划明令禁止矿物/案例硬编码）。列名约定与 ``geochem/run_cases.jl`` 的
    ``write_temperature_path`` 一一对应。
    """
    rules = tol["rules"]
    metrics = []
    failures = []
    case_id = case["id"]
    phase_names = [p["name"] for p in case.get("equilibrium_phases") or []]
    elements = list(case.get("compare_totals") or [])
    with open(steps_csv, newline="", encoding="utf-8") as handle:
        steps = list(csv.DictReader(handle))
    # PHREEQC 第 1 行是初始溶液，之后每一行对应一个温度步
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
                # 与最终状态同口径：两端都认为该相消失 → 一致性观察，不是数值比对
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
    parser.add_argument("--output", required=True, help="门禁运行目录")
    parser.add_argument("--baseline", default=None, help="用于比较新增/消失失败的基线目录")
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
            # 注意：这里必须传真正的 case 字典（或 None），不能传字符串。
            # 传字符串会让 declared() -> expanded_issues() 对 str 调 .get 抛 AttributeError，
            # 导致"参考端输出坏了"这种最需要被记录的情况反而让比较器崩溃。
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
        # 需要逐步比对的案例由清单的 all_stages_required 标志决定，不硬编码案例号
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

    # 相对基线的失败增减
    new_failures, resolved_failures = [], []
    if args.baseline:
        base_path = pathlib.Path(args.baseline) / "known_failures.json"
        if base_path.is_file():
            base = {(f["case_id"], f["metric"]) for f in load_json(base_path)["failures"]}
            now = {(f["case_id"], f["metric"]) for f in all_failures}
            new_failures = sorted(now - base)
            resolved_failures = sorted(base - now)

    # 失败按"物理性质"归类（categorize 由指标名推导，与案例声明无关），
    # 同时单独记录该失败是否落在案例 known_issues 的声明范围内。
    # 两者必须分开：否则新出现的失败会被已有声明"吞掉"，无法被审计发现。
    by_category = {}
    by_declared = {"declared": [], "undeclared": []}
    for f in all_failures:
        record = {"case_id": f["case_id"], "metric": f["metric"],
                  "category": f.get("category"), "declared": f.get("declared")}
        by_category.setdefault(f.get("category") or "unclassified", []).append(record)
        by_declared["declared" if f.get("declared") else "undeclared"].append(record)

    # "两端都认为该相已消失"的一致性观察：既不算通过也不算失败，必须单独可见。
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
