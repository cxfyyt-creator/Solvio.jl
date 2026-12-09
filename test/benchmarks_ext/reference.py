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

MAJOR = "Ca Mg Na K Cl".split()
SEA = MAJOR + ["Si", "S(6)", "C(4)", "N(5)", "N(-3)", "Fe", "Mn", "U"]
RAIN = MAJOR + ["C(4)", "S(6)", "N(-3)", "N(5)"]
BLACK = MAJOR + ["S(6)", "C", "Br"]
SALT = "Calcite Gypsum Anhydrite Glauberite Polyhalite Epsomite Kieserite Hexahydrite Halite Bischofite Carnallite".split()
SEASPEC = "Ca+2 Mg+2 Na+ K+ Cl- HCO3- CO3-2 SO4-2 H4SiO4 SiO2 Fe+2 Fe+3 Mn+2 NH4+ NO3- UO2+2 UO2CO3 UO2(CO3)2-2 UO2(CO3)3-4 CaUO2(CO3)3-2 Ca2UO2(CO3)3".split()
RAIN_SPEC = ["N2", "NH4+", "NO3-", "NO2-", "CO2", "HCO3-"]
REDOX_SPEC = "Fe+2 Fe+3 HS- H2S SO4-2 CO2 O2".split()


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


def clean_solution(text):
    return text.split("SOLUTION_MASTER_SPECIES", 1)[0].split("REACTION", 1)[0].split("EQUILIBRIUM_PHASES", 1)[0]


def solution(number, inputs, ph, pe, tc=25, pressure=1):
    ions = "".join(f" {key} {pretty(value)}\n" for key, value in inputs.items())
    return (f"SOLUTION {number}\n units mol/kgw\n -water 1\n pH {ph}\n pe {pe}\n"
            f" temp {tc}\n pressure {pressure}\n" + ions)


def assemblage(number, phases):
    data = "".join(f" {key} {pretty(target)} {pretty(moles)}\n" for key, (target, moles) in phases.items())
    return f"EQUILIBRIUM_PHASES {number}\n" + data


def reaction(formulas, doses, incremental):
    substances = "".join(f" {formula} {amount}\n" for formula, amount in formulas.items())
    return ("REACTION 1\n" + substances + " " + " ".join(map(pretty, doses)) + " moles\n"
            + f"INCREMENTAL_REACTIONS {'true' if incremental else 'false'}\n")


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


def build_cases(inst, exe, run):
    raw_dir = run / "origins"
    raw_dir.mkdir()
    refs = run / "reference"
    refs.mkdir()
    cases = []

    def original(name):
        return (inst / "examples" / name).read_text(encoding="latin-1")

    def init(name, db, source, keys):
        dat = inst / "database" / (db + ".dat")
        result = reference(raw_dir / name, exe, dat, selected(keys, [], []) + source + "\nEND\n")
        if result["exit_code"] or len(result["rows"]) != 1:
            raise RuntimeError(f"Cannot normalize {name}: {result['issues']}; see origins/{name}")
        row = result["rows"][0]
        return {key: row["total:" + key] for key in keys}, row

    def submit(case, body):
        id = case["id"]
        phases = list(case["phases"]) + case.get("si_only", [])
        extras = {"phi": 'PR_PHI("CO2(g)")', "gas_pressure": 'PR_P("CO2(g)")'} if case["kind"] == "pressure" else {}
        punch = selected(case["totals"], case["species"], phases, extras)
        ref = reference(refs / id, exe, inst / "database" / (case["database"] + ".dat"), punch + body)
        case.update(reference=ref, phase_order=list(case["phases"]))
        cases.append(case)
        expected = 2 * len(case["pressure_cases"]) if case["kind"] == "pressure" else 1 + len(case.get("doses", []))
        print(id, f"PHREEQC exit={ref['exit_code']} rows={len(ref['rows'])}/{expected}", ref["issues"][:3], flush=True)

    for letter, db in (("a", "wateq4f"), ("b", "llnl")):
        stem = f"ext01{letter}_ex1_{db}"
        data = json.loads((ROOT / "database" / (db + ".json")).read_bytes())
        masters = {r["element"].replace("(+", "(") for r in data["master_species"]}
        keys = [key for key in SEA if key in masters]
        initial, seed = init(stem, db, original("ex1").split("\nEND", 1)[0], keys + ["O(0)"])
        oxygen_source = initial.pop("O(0)")
        phases = ["Calcite", "Dolomite", "Gypsum", "Quartz", "Coffinite",
                  "Uraninite(c)" if db == "wateq4f" else "Uraninite"]
        submit(dict(id=stem, database=db, kind="speciate", redox="fixed", initial=initial,
                    pH=8.22, pe=8.451, phases={}, si_only=phases, totals=keys,
                    species=SEASPEC, origin_O0_molkg=oxygen_source,
                    unsupported_inputs=sorted(set(SEA) - set(keys))),
               solution(1, initial, 8.22, 8.451) + "END\n")

    initial, seed = init("ext02_ex4", "phreeqc", clean_solution(original("ex4")), RAIN)
    doses = [52.73 * step / 5 for step in range(1, 6)]
    submit(dict(id="ext02_ex4", database="phreeqc", kind="reaction", redox="free", initial=initial,
                pH=4.5, pe=seed["pe"], phases={}, totals=RAIN + ["N", "N(0)", "N(3)"],
                species=RAIN_SPEC, reagents={"H2O": -1}, doses=doses, incremental=False),
           solution(1, initial, 4.5, seed["pe"]) + reaction({"H2O": -1}, doses, False) + "END\n")

    phases = {"Pyrite": [0, 10], "Goethite": [0, 10], "Calcite": [0, 10],
              "CO2(g)": [-3.5, 10], "Gypsum": [0, 0]}
    reagents, doses = {"O2": 1, "NaCl": 0.5}, [0, 0.001, 0.005, 0.01, 0.03, 0.05]
    submit(dict(id="ext03_ex5", database="phreeqc", kind="reaction", redox="free", initial={},
                pH=7, pe=4, phases=phases, totals="Fe Fe(2) Fe(3) S S(-2) S(6) C Ca Na Cl".split(),
                species=REDOX_SPEC, reagents=reagents, doses=doses, incremental=False),
           solution(1, {}, 7, 4) + assemblage(1, phases) + reaction(reagents, doses, False) + "END\n")

    initial, seed = init("ext04_ex17b", "pitzer", clean_solution(original("ex17b")), BLACK)
    increments = [0, 36] + [4] * 3 + [1] * 6 + [0.25] * 2 + [0.176] + [0.05] * 4 + [0.03] * 5
    for extra in (False, True):
        phases = {"CO2(g)": [-3.5, 10], **{key: [0, 0] for key in SALT}}
        if extra:
            phases["Dolomite"] = [0, 0]
        submit(dict(id="ext04_ex17b" + ("_dolomite" if extra else ""), database="pitzer",
                    kind="reaction", redox="nonredox", initial=initial, pH=8, pe=seed["pe"],
                    phases=phases, totals=BLACK, species="Na+ K+ Mg+2 Ca+2 Cl- SO4-2 HCO3- CO3-2 CO2 Br-".split(),
                    reagents={"H2O": -1}, doses=increments, incremental=True),
               solution(1, initial, 8, seed["pe"]) + assemblage(1, phases)
               + reaction({"H2O": -1}, increments, True) + "END\n")

    grid = [[tc, p] for tc in (25, 50, 75, 100) for p in (1, 10, 30, 50, 62, 65, 80, 100, 200, 300, 500)]
    body = "".join(solution(i, {}, 7, 4, tc, p) + assemblage(i, {"CO2(g)": [math.log10(p), 10]}) + "END\n"
                   for i, (tc, p) in enumerate(grid, 1))
    submit(dict(id="ext05_ex22", database="phreeqc", kind="pressure", redox="nonredox",
                initial={}, pH=7, pe=4, phases={"CO2(g)": [0, 10]},
                totals=["C", "C(4)"], species=["CO2", "HCO3-", "CO3-2"],
                pressure_cases=grid), body)
    return cases


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--install", type=Path, default=DEFAULT_INSTALL)
    cli.add_argument("run_id")
    args = cli.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_-]+", args.run_id):
        cli.error("run_id must be a single alphanumeric directory name")
    inst = args.install.resolve()
    exe = inst / "bin" / "ClrRelease" / "phreeqc.exe"
    if not exe.is_file():
        cli.error(f"PHREEQC executable missing: {exe}")
    run = HERE / "runs" / args.run_id
    sources = {name: {"path": str(inst / "examples" / name), "sha256": sha(inst / "examples" / name)}
               for name in ("ex1", "ex4", "ex5", "ex17b", "ex22")}
    git = ["git", "-c", f"safe.directory={ROOT.as_posix()}", "-c", "core.excludesFile="]
    provenance = {"git_head": subprocess.check_output([*git, "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                  "protected_git_status": subprocess.check_output(
                      [*git, "status", "--porcelain", "--", "src", "database",
                       "test/benchmarks", "test/runtests.jl"], cwd=ROOT, text=True).splitlines(),
                  "src_sha256": {path.name: sha(path) for path in sorted((ROOT / "src").glob("*.jl"))},
                  "exe": str(exe), "exe_sha256": sha(exe), "python": sys.version,
                  "manifest_sha256": sha(ROOT / "Manifest-v1.12.toml"), "sources": sources,
                  "database": compare_database(inst)}
    run.mkdir(parents=True, exist_ok=False)
    source_dir = run / "official_examples"
    source_dir.mkdir()
    for name, record in sources.items():
        shutil.copyfile(record["path"], source_dir / name)
    dump(run / "provenance.json", provenance)
    cases = build_cases(inst, exe, run)
    dump(run / "cases.json", cases)
    errors = [case["id"] for case in cases if case["reference"]["exit_code"]
              or any(line.startswith("ERROR:") for line in case["reference"]["issues"])
              or len(case["reference"]["rows"]) !=
              (2 * len(case["pressure_cases"]) if case["kind"] == "pressure" else 1 + len(case.get("doses", [])))]
    if errors:
        print("Incomplete references:", ", ".join(errors), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
