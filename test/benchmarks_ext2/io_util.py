"""Generate and execute the local USGS reference suite from one shared case manifest."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DEFAULT_INSTALL = Path(r"C:\Program Files\USGS\phreeqc-3.8.6-17100-x64")
sys.path.insert(0, str(ROOT / "tools"))
import dat2json

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def pretty(number):
    return format(number, ".17g")


def selected(keys, species, phases, extras=None):
    metrics = {
        "pH": '-LA("H+")',
        "pe": '-LA("e-")',
        "I": "MU",
        "aw": 'ACT("H2O")',
        "tc": "TC",
        "patm": "PRESSURE",
        "dose": "RXN",
        "charge_mol": "CHARGE_BALANCE",
        "H_mol": 'TOTMOLE("H")',
        "O_mol": 'TOTMOLE("O")',
    }
    # Use built-in selected water mass, which follows the executable's water convention.
    for key in keys:
        metrics["total:" + key] = f'TOT("{key}")'
        metrics["aqmol:" + key] = f'TOTMOLE("{key}")'
    for key in species:
        metrics["m:" + key] = f'MOL("{key}")'
    for key in phases:
        metrics["si:" + key] = f'SI("{key}")'
        metrics["n:" + key] = f'EQUI("{key}")'
    metrics.update(extras or {})
    code = "\n".join(f"{10 * i} PUNCH {value}" for i, value in enumerate(metrics.values(), 1))
    return (
        "SELECTED_OUTPUT 1\n -file reference.selected.csv\n -reset false\n"
        " -high_precision true\n -water true\n -state true\n -simulation true\n -step true\n"
        "USER_PUNCH 1\n -headings " + " ".join(metrics) + "\n -start\n" + code + "\n -end\n"
    )


def selected_rows(path):
    lines = [line.strip().split("\t") for line in path.read_text(encoding="ascii").splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"Empty selected output {path}")
    header = [key.strip() for key in lines[0]]
    if len(set(header)) != len(header):
        raise ValueError(f"Duplicate selected output headings {path}")
    rows = []
    for line in lines[1:]:
        row = {}
        for key, value in zip(header, line, strict=True):
            row[key] = value.strip() if key == "state" else float(value)
        row["W"] = row.pop("mass_H2O")
        rows.append(row)
    return rows


def reference(root, exe, dat, text):
    root.mkdir()
    (root / "input.pqi").write_text(text, encoding="utf-8")
    proc = subprocess.run([str(exe), "input.pqi", "reference.pqo", str(dat)], cwd=root,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    (root / "reference.console.txt").write_bytes(proc.stdout)
    pqo = root / "reference.pqo"
    table = root / "reference.selected.csv"
    issues = []
    if pqo.is_file():
        issues = [line.strip() for line in pqo.read_text(encoding="latin-1").splitlines()
                  if line.lstrip().startswith(("ERROR:", "WARNING:"))]
    return {"exit_code": proc.returncode, "issues": issues,
            "rows": selected_rows(table) if table.is_file() else [],
            "id": root.name, "directory": str(root.relative_to(root.parent.parent))}


def solution(number, inputs, ph, pe, tc=25, pressure=1):
    ions = "".join(f" {key} {pretty(value)}\n" for key, value in inputs.items())
    return (f"SOLUTION {number}\n units mol/kgw\n -water 1\n pH {ph}\n pe {pe}\n"
            f" temp {tc}\n pressure {pressure}\n" + ions)


def assemblage(number, phases):
    data = "".join(f" {key} {pretty(target)} {pretty(moles)}\n" for key, (target, moles) in phases.items())
    return f"EQUILIBRIUM_PHASES {number}\n" + data


def compare_database(inst):
    checks = {}
    with tempfile.TemporaryDirectory(prefix="geochem_ext_db_") as temp:
        for name in ("phreeqc", "pitzer", "wateq4f", "llnl"):
            dat = inst / "database" / (name + ".dat")
            json_path = ROOT / "database" / (name + ".json")
            fresh = Path(temp) / json_path.name
            dat2json.convert(str(dat), str(fresh), name)
            saved = json.loads(json_path.read_bytes())
            rebuilt = json.loads(fresh.read_bytes())
            changes = {}
            for key in sorted(saved.keys() | rebuilt.keys()):
                if saved.get(key) == rebuilt.get(key):
                    continue
                if key in ("species", "phases", "master_species"):
                    id_key = "element" if key == "master_species" else "name"
                    left = {record[id_key]: record for record in saved[key]}
                    right = {record[id_key]: record for record in rebuilt[key]}
                    fields = {}
                    for item in sorted(left.keys() & right.keys()):
                        delta = sorted(k for k in left[item].keys() | right[item].keys()
                                       if left[item].get(k) != right[item].get(k))
                        if delta:
                            fields[item] = delta
                    changes[key] = {"json_only": sorted(left.keys() - right.keys()),
                                    "dat_converted_only": sorted(right.keys() - left.keys()),
                                    "changed_records": fields}
                else:
                    changes[key] = {"equal": False}
            checks[name] = {"source_file": saved["source_file"], "schema": saved["schema_version"],
                            "dat": str(dat), "dat_sha256": sha(dat), "json_sha256": sha(json_path),
                            "equal_after_conversion": not changes, "differences": changes}
    return checks
