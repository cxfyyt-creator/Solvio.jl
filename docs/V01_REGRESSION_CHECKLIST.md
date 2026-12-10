# v0.1 historical regression checklist

| Status | Regression test and acceptance criterion |
|---|---|
| Pending | When a small mineral inventory is exhausted by TST, use the same truncated amount to update the aqueous increment y and the mineral inventory. The aqueous increase must stay within the transferable inventory. |
| Covered | In the converter copy, 1 cal/mol = 0.004184 kJ/mol. Tool tests also check the independent kcal, J, and kJ branches. |
| Pending | Deliberately trigger a solver failure after mode promotion changes the unknowns. Use pure inputs or a rollback that checks identities, and verify every identity, inventory, and mode. |
| Pending text interface | Preserve quoted paths containing spaces or #. Keep # literal inside quotes and recognize comments outside quotes according to the grammar. |
| Pending | For solids, detect an analytical temperature correction by a valid expression. Evaluate expressions with a zero leading term and nonzero later terms. |
