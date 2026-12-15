# Contributing to Solvio.jl

## Report a problem

Use the [issue forms](https://github.com/cxfyyt-creator/Solvio.jl/issues/new/choose).
For a numerical discrepancy, include a small runnable Julia example and the
reference calculation. Remove private sample identifiers, file paths and
credentials. Synthetic data are welcome when they reproduce the behavior.

For cross-code comparisons, identify the database version, units, temperature,
pressure, solvent mass, redox constraints and enabled phases. Distinguish
aqueous molalities from total inventories. Report both convergence and the
observable that differs. See the [validation guide](docs/validation.md).

## Set up a checkout

Use Julia 1.10 or later and Python 3.12 to match the comparison tools in CI.
Run these commands from the repository root.

```sh
julia --project=. -e "using Pkg; Pkg.instantiate()"
python -m unittest tools.test_dat2json_v02
julia --project=. -t 1 test/runtests.jl
julia --project=. -t 4 test/runtests.jl
```

The tests use archived PHREEQC outputs. Regenerating references requires
a separate PHREEQC installation. See the [benchmark guide](benchmarks/README.md)
and [database tools](tools/README.md) before changing inputs or reference data.

## Submit a change

1. Create a short-lived branch from the latest `main`.
2. Add a regression test for a bug or a runnable example for a new interface.
3. Explain any changes to units, conservation constraints, derivative validity
   or convergence criteria. Include before-and-after measurements for changes
   to numerical accuracy or performance.
4. Keep reference data and tolerances unchanged unless the change specifically
   corrects them. Document provenance and the reason for any new baseline.
5. Open a pull request with the commands you ran and any limitations. Keep
   generated output and local environment files out of the patch.

Write source comments, diagnostics and test names in English. Update both
README files when changing public installation or usage instructions.
