# Database and reference tools

Run commands from the repository root with Python 3. The conversion tools read
USGS PHREEQC `.dat` files and emit GeoChem schema 0.2 JSON.

```sh
python -B tools/dat2json.py /path/to/phreeqc.dat /tmp/phreeqc.json phreeqc
python -B tools/rebuild_databases.py --phreeqc-dir /path/to/phreeqc-install
python -B -m unittest discover -s tools -p test_dat2json_v02.py
```

`rebuild_databases.py` audits all four databases by default. Its optional
`--write` flag updates the repository snapshots. Use an external destination
with `dat2json.py` to experiment with a single database. See the script help for
the installation layout it expects.

`audit_conversion.py` provides conversion audits. `phreeqc_selected.py`
normalizes high-precision PHREEQC selected output for the benchmark comparison
scripts. The kinetics parameter library has separate provenance in its [JSON
metadata](../database/kinetics_pk2004.json). See [NOTICE](../NOTICE) for PHREEQC
attribution and redistribution terms.
