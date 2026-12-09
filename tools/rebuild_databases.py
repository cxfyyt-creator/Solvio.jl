#!/usr/bin/env python3
"""rebuild_databases.py - 从 PHREEQC .dat 重建 JSON 数据库，并做**逐项差异审计**。

用途：转换器（``dat2json.py``）改动后，需要重建已发布的 JSON 数据库。
重建必须是**可证明的最小改动**——除了显式声明的改动，一个字节都不该变。

## 审计方式

不做"文本 diff"，而是**构造期望结果再精确比较**：

1. 以**现有 JSON** 为基准（不是以新解析结果为基准），逐相补上 ``formula``
   （插在 ``name`` 之后）与 ``aqueous_stoich``（插在 ``products`` 之后），
   与转换器输出顺序一致。
2. 可选地移除**幻影相**——即解析泄漏产生的假条目。判定必须同时满足：
   * ``reaction == products == {name: 1.0}``（自反、无真实反应）
   * ``log_k_25C == 0``
   * 名字是**块头**，或该名字在旧表里**重复出现**
   三者缺一不可；任何一个不满足就拒绝移除，并打印出来。
3. 期望结果与实际新解析结果做**精确相等**比较：
   * 相等 -> 完整重建是合法的最小改动，直接用新解析结果。
   * 不等 -> 完整重建引入了计划外改动（例如仓库里的 JSON 相对当前转换器已经过时），
     此时**不采用**新解析结果，退回"最小改动"结果，并把差异字段大声报出来。
4. 最终写入前再校验 ``formula`` 不变式：非空、且等于 ``reaction`` 的首个反应物。

这样"顺带改变物理"在结构上不可能发生：写入的内容永远是
"现有 JSON + formula + 已声明的幻影相移除"。

用法::

    python tools/rebuild_databases.py --phreeqc-dir "<安装目录>"           # 只审计
    python tools/rebuild_databases.py --phreeqc-dir "<安装目录>" --write   # 审计通过后写入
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

# JSON 文件名 -> 源 .dat 文件名（同一个 stem，但显式列出以防将来分叉）
DATABASES = {
    "phreeqc": "phreeqc.dat",
    "llnl": "llnl.dat",
    "pitzer": "pitzer.dat",
    "wateq4f": "wateq4f.dat",
}

BLOCK_HEADER_SET = frozenset(dat2json.BLOCK_HEADERS)


# ------------------------------------------------------------------ 幻影相判定

def is_phantom(entry, name_counts):
    """该相条目是否是解析泄漏产生的幻影相。

    必须同时满足三条，缺一不可：
      * reaction == products == {name: 1.0}   （自反，没有真实反应）
      * log_k_25C == 0                        （真实相即使自反也有 logK，如 CO2(g) = -1.468）
      * 名字是块头，或该名字在旧表里重复出现     （GAS_BINARY_PARAMETERS / 重复的 H2O(g)）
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


# ------------------------------------------------------------------ 期望结果构造

def build_expected(old, fresh):
    """按**显式声明**的改动构造期望数据库，并报告做了什么。

    做法：以**现有 JSON** 为基准，逐个相名挑出"真实条目"，其余旧条目视为待移除，
    且必须能证明是幻影相。新解析结果只用来提供 ``formula`` 与"哪些反应才是真的"。

    返回 (expected, report_lines, ok)
    """
    lines = []
    ok = True

    fresh_phases = fresh.get("phases", [])
    fresh_by_name = {p["name"]: p for p in fresh_phases}
    old_phases = old.get("phases", [])
    old_counts = Counter(p["name"] for p in old_phases)

    # ---- 1. 逐名挑出真实条目；其余旧条目进入待移除
    chosen = {}
    dropped = []
    for entry in old_phases:
        name = entry["name"]
        ref = fresh_by_name.get(name)
        if ref is None:
            dropped.append(entry)                     # 新解析结果里没有这个名字
            continue
        if name in chosen:
            dropped.append(entry)                     # 重复名：只保留第一个真实条目
            continue
        if (entry.get("reaction") != ref.get("reaction") or
                entry.get("products") != ref.get("products")):
            dropped.append(entry)                     # 同名但反应不同 -> 不是真实条目
            continue
        chosen[name] = entry

    # ---- 2. 待移除项必须全部可证明是幻影相
    phantom = [e for e in dropped if is_phantom(e, old_counts)]
    suspicious = [e for e in dropped if not is_phantom(e, old_counts)]
    if suspicious:
        ok = False
        lines.append("  ✗ 有 {} 个旧条目被判定为待移除，但**不是**幻影相：".format(
            len(suspicious)))
        for entry in suspicious[:8]:
            lines.append("      {}".format(json.dumps(entry, ensure_ascii=False)[:150]))
        lines.append("    => 拒绝移除（可能是转换器丢了真实数据，必须先查清）")
    if phantom:
        lines.append("  ✓ 移除幻影相 {} 个: {}".format(
            len(phantom), [p["name"] for p in phantom][:12]))
    if not dropped:
        lines.append("  无条目被移除")

    # ---- 3. 新解析结果里有、而旧 JSON 里没有的相：属于新增，必须显式确认
    added = [p["name"] for p in fresh_phases if p["name"] not in chosen]
    if added:
        ok = False
        lines.append("  ✗ 新解析结果里有 {} 个相在旧 JSON 中无对应条目（新增相）: {}".format(
            len(added), added[:8]))

    # ---- 4. 以旧条目为基准补 formula / aqueous_stoich
    #        插入位置与转换器输出顺序一致（formula 在 name 之后，aqueous_stoich 在 products 之后），
    #        否则"只加一个字段"会变成整文件重排，diff 无法评审。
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
    lines.append("  期望相数: {} -> {}（原 {} 条）".format(
        len(old_phases), len(expected_phases), len(old_phases)))

    # ---- 5. formula / aqueous_stoich 不变式
    bad_formula = []
    bad_stoich = []
    for phase in expected_phases:
        reactants = list((phase.get("reaction") or {}).items())
        first_reactant = reactants[0][0] if reactants else None
        if phase.get("formula") != first_reactant:
            bad_formula.append("{}: formula={!r} 首反应物={!r}".format(
                phase["name"], phase.get("formula"), first_reactant))
        # 净化学计量必须与"products − 去掉第一个反应物"精确一致
        nu = {}
        for nm, coef in (phase.get("products") or {}).items():
            nu[nm] = nu.get(nm, 0.0) + coef
        for nm, coef in reactants[1:]:
            nu[nm] = nu.get(nm, 0.0) - coef
        want = {nm: v for nm, v in nu.items() if abs(v) > 1e-15}
        got = phase.get("aqueous_stoich")
        if got != want:
            bad_stoich.append("{}: 期望 {!r} 实得 {!r}".format(phase["name"], want, got))
        # 相自身不得出现在净化学计量里（除非它与某个水溶物种同名且确实参与，
        # 此时按位置剔除后仍可能保留同名项，例如 CO2(g) 的 {CO2: 1}）
    if bad_formula:
        ok = False
        lines.append("  ✗ formula != 首个反应物: {} 个，例: {}".format(
            len(bad_formula), bad_formula[:3]))
    else:
        lines.append("  ✓ 所有 formula 均等于其反应的首个反应物")
    if bad_stoich:
        ok = False
        lines.append("  ✗ aqueous_stoich 与 products−反应物 不一致: {} 个，例: {}".format(
            len(bad_stoich), bad_stoich[:3]))
    else:
        lines.append("  ✓ 所有 aqueous_stoich 均等于 products − (反应物去掉第一个)")

    return expected, lines, ok


def differing_top_level_keys(a, b):
    return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))


# ------------------------------------------------------------------ 单库处理

def _convert_to_dict(dat_path, db_name):
    with tempfile.TemporaryDirectory() as tmp:
        fresh_path = pathlib.Path(tmp) / (db_name + ".json")
        dat2json.convert(str(dat_path), str(fresh_path), db_name)
        with open(fresh_path, encoding="utf-8") as handle:
            return json.load(handle)


def _detect_format(path):
    """探测现有 JSON 的书写格式（缩进宽度、行尾、是否末尾换行）。

    必须沿用原格式：否则"只加一个字段"会变成整文件重排，
    diff 从 1694 行变成 9 万行，评审时无法分辨真正的改动。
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
    # 二进制写入：避免 Windows 文本模式把 \n 二次翻译成 \r\n
    with open(path, "wb") as handle:
        handle.write(text.encode("utf-8"))
    return newline, indent, trailing


def process_database(db_name, dat_name, source_dir, write):
    """处理单个数据库。返回 (ok, mode)。"""
    json_path = DB_DIR / (db_name + ".json")
    dat_path = source_dir / dat_name
    print("=" * 68)
    print("{}  <-  {}".format(json_path.name, dat_path))
    if not json_path.is_file():
        print("  ✗ 现有 JSON 不存在: {}".format(json_path))
        return False, None
    if not dat_path.is_file():
        print("  ✗ 源 .dat 不存在: {}".format(dat_path))
        return False, None

    with open(json_path, encoding="utf-8") as handle:
        old = json.load(handle)
    fresh = _convert_to_dict(dat_path, db_name)

    expected, lines, ok = build_expected(old, fresh)
    for line in lines:
        print(line)

    if fresh == expected:
        mode = "完整重建（与期望精确相等）"
    else:
        drift = differing_top_level_keys(fresh, expected)
        mode = "最小改动（完整重建有计划外漂移）"
        print("  ! 完整重建与期望不相等，差异字段: {}".format(", ".join(drift)))
        print("  ! 该 JSON 相对当前转换器已经过时；采用新解析结果会顺带改变物理。")
        print("  ! 因此只写『现有 JSON + formula + aqueous_stoich + 已声明的幻影相移除』。")

    if not ok:
        print("  => 审计未通过，不写入")
        return False, mode

    if write:
        newline, indent, trailing = _write_matching_format(json_path, expected)
        print("  => [{}] 已写入 {}（indent={} 行尾={} 末尾换行={}）".format(
            mode, json_path.name, indent, repr(newline), trailing))
    else:
        print("  => [{}] 审计通过（未写入；加 --write 生效）".format(mode))
    return True, mode


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phreeqc-dir", required=True,
                        help="PHREEQC 安装目录（含 database/ 子目录）")
    parser.add_argument("--write", action="store_true",
                        help="审计通过后写回 database/*.json（默认只审计）")
    args = parser.parse_args(argv)

    source_dir = pathlib.Path(args.phreeqc_dir) / "database"
    if not source_dir.is_dir():
        print("找不到源目录: {}".format(source_dir))
        return 2

    all_ok = True
    for db_name, dat_name in DATABASES.items():
        ok, _ = process_database(db_name, dat_name, source_dir, args.write)
        all_ok = all_ok and ok

    print("=" * 68)
    print("总体: {}".format("全部通过" if all_ok else "存在未通过项"))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
