"""Rerun archived PHREEQC inputs in temporary directories and compare selected output bytes."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(run):
    provenance = json.loads((run / "provenance.json").read_bytes())
    cases = json.loads((run / "cases.json").read_bytes())
    executable = Path(provenance["exe"])
    if digest(executable) != provenance["exe_sha256"]:
        raise ValueError("PHREEQC executable hash changed")
    comparisons = {}
    with tempfile.TemporaryDirectory(prefix="geochem_ext_recheck_") as tmp:
        for case in cases:
            archive = run / "reference" / case["id"]
            dat = provenance["database"][case["database"]]
            if digest(Path(dat["dat"])) != dat["dat_sha256"]:
                raise ValueError(f"PHREEQC database hash changed: {dat['dat']}")
            fresh = Path(tmp) / case["id"]
            fresh.mkdir()
            input_file = archive / "input.pqi"
            (fresh / "input.pqi").write_bytes(input_file.read_bytes())
            proc = subprocess.run([str(executable), "input.pqi", "reference.pqo", dat["dat"]],
                                  cwd=fresh, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
            actual, expected = fresh / "reference.selected.csv", archive / "reference.selected.csv"
            version = next((line.strip() for line in proc.stdout.decode("utf-8", errors="replace").splitlines()
                            if "PHREEQC-3.8.6" in line), None)
            same = proc.returncode == 0 and actual.is_file() and digest(actual) == digest(expected)
            comparisons[case["id"]] = {"exit_code": proc.returncode, "selected_byte_equal": same,
                                       "version_banner": version, "pqi_sha256": digest(input_file),
                                       "selected_sha256": digest(expected)}
            print(case["id"], "ok" if same and version is not None else "recheck failed", flush=True)
    (run / "reference_recheck.json").write_text(json.dumps(comparisons, indent=2) + "\n", encoding="utf-8")
    return 0 if all(row["selected_byte_equal"] and row["version_banner"] for row in comparisons.values()) else 1


if __name__ == "__main__":
    raise SystemExit(verify(Path(sys.argv[1])))
