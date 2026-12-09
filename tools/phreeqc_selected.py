"""PHREEQC 高精度 selected output：生成输入、运行、解析。

为什么需要它：历史 `.pqo` 文本里的 pH 只有 3 位小数、SI 只有 2 位小数，
无法支撑计划 §13.3 的验收阈值（pH/pe 1e-4、SI 1e-5）。因此对标必须改用
`SELECTED_OUTPUT ... -high_precision true` 的制表符分隔输出。

设计要点：
* `SELECTED_OUTPUT` 块放在输入最前面，使其作用于全部阶段；PHREEQC 的
  SELECTED_OUTPUT 跨 `END` 保持，多阶段案例（05/06/07）因此每阶段一行。
* `-reset false` 让每一行都保留，02 的 51 个温度状态才不会被覆盖成一行。
* 解析严格：缺列、重复列、无法解析的数值都抛异常，绝不把 NaN 当 0。
"""

from __future__ import annotations

import pathlib
import subprocess

#: PHREEQC 对"该相未参与本次计算"的 SI 约定值（实测为 -999.999）。
SI_NOT_REPORTED = -999.0


class SelectedOutputError(RuntimeError):
    """selected output 缺失、格式异常或数值不可解析。"""


def _phase_names(case: dict) -> list:
    names = [p["name"] for p in case.get("equilibrium_phases", [])]
    for g in case.get("gas_phases", []):
        if g["name"] not in names:
            names.append(g["name"])
    return names


def build_selected_block(case: dict, csv_path) -> str:
    """按案例清单构造 SELECTED_OUTPUT 块。"""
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
    """在原始输入前插入 SELECTED_OUTPUT；不改动原始化学内容。"""
    return build_selected_block(case, csv_path) + original_text


def run_phreeqc(phreeqc_exe, database, input_path, pqo_path):
    """运行 PHREEQC。返回 CompletedProcess；调用方负责检查输出。"""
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
    """解析 selected-output CSV。

    返回 `(header, rows)`，`rows` 是 `list[dict[str, float]]`。
    缺列（只有表头没有数据）、重复列名、不可解析的数值都抛 SelectedOutputError。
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
                "duplicate column {!r} in {} — 不能猜测取哪一列".format(name, path))
        seen.add(name)

    rows = []
    for lineno, line in enumerate(lines[1:], start=2):
        cells = _split(line)
        if len(cells) != len(header):
            raise SelectedOutputError(
                "{}:{} has {} cells, header has {} — 缺列不得当作 0".format(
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
    """最后一个计算阶段（PHREEQC 每个计算一行）。"""
    return rows[-1]


def si_is_reported(value: float) -> bool:
    """PHREEQC 用 -999.999 表示该相未参与本次计算。"""
    return value > SI_NOT_REPORTED
