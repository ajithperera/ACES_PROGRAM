# pyaces TODO

Work still to be done. When an item is finished, remove it from this file and record it in [DONE.md](DONE.md).
For background and rationale, see the [improvement plan](pyaces_improvements_en.pdf) and the [developer manual](pyaces_developer_manual.pdf).

## Conventions

- **Number:** `T-<n>`. A number is never reused (a finished item keeps its number in DONE.md).
- **Priority:** high / medium / low. **Size:** small (a few hours) / medium (about a day) / large (several days, needs a trial implementation).
- **Done when:** a change counts as finished only after both the local workstation and ccsd show aces2 191/191, pyaces 126/126 and a matching link audit. Add any item-specific criteria to the item.
- To add an item, copy the template below into the right stage.

```markdown
### T-00. Title
- **Priority / size:** medium / small
- **Problem:** what is wrong and why
- **To do:** the concrete work
- **Done when:** what has to be checked
- **Files:** `path`
```

## Summary

| No. | Item | Area | Priority | Size | Stage |
|---|---|---|---|---|---|
| T-30 | The six `h2o_gtdens_*` cases in the pyaces suite (N-th record element) | suite | medium | small | 8 |

## Stage 1 — low risk, immediate payoff

The stage 1 items (T-03, T-04, T-07, T-16) were finished on 2026-10-23. See [DONE.md](DONE.md).

## Stage 2 — structural cleanup (no change in behaviour)

The stage 2 items (T-11, T-12, T-15) were finished on 2026-10-23. See [DONE.md](DONE.md).

## Stage 3 — usability and maintainability

The stage 3 items (T-06, T-13, T-14) were finished on 2026-10-23. The existing `aces2py` function names were kept, and the lower-case API is provided separately as the `python/pyaces` package. See [DONE.md](DONE.md).

## Stage 4 — large structural changes (decide after a trial implementation)

T-02 was finished together with T-14's `pyaces.run()`, T-01 on 2026-11-27, T-28 and T-29 on 2026-11-28; T-08 was closed on 2026-11-28 without a change. See [DONE.md](DONE.md).

## Stage 5 — second review (2026-11-13): small, immediate payoff

The stage 5 items (T-18, T-19, T-20) were finished on 2026-11-13. See [DONE.md](DONE.md).

## Stage 6 — second review: defects and usability

The stage 6 items were finished: T-21 on 2026-11-13, T-22 on 2026-11-14, T-23 and T-24 on 2026-11-16. See [DONE.md](DONE.md).

## Stage 7 — second review: cleanup

The stage 7 items were finished: T-25 on 2026-11-17, T-26 on 2026-11-18, T-27 on 2026-11-27. See [DONE.md](DONE.md).

## Stage 8 — after the 2026-11-29 upstream merge

### T-30. The six `h2o_gtdens_*` cases in the pyaces suite
- **Priority / size:** medium / small
- **Problem:** the upstream merge (D-2026-11-29a) added six EOM-CCSD cases, `h2o_gtdens_a1`, `_x`, `_bd_q`, `_bd_o`, `_bd_m`, `_bd_mq`. Their `test_results` entries check the N-th element of a record (`GEN_OSCS 2`, `GEN_OSCS 7`, `QUADMOMC 7`, `ANGLMOMC 8`, ...), and the four `_bd_*` ones use `TOLERANCE_OVERRIDES` 1e-11 in `aces2/tests/fast/run_tests.py`. `classify_suite.py` keeps only the record name, so `classify_suite.py --check` now reports six missing rows, and simply regenerating the TSV would compare element 1 with the N-th element's reference value.
- **To do:** carry N (and the per-case tolerance) through `classify_suite.py`, the TSV and the suite runner's record read, as aces2's `run_tests.py` does (`RECORD#N`); regenerate the TSV; check that `Runee` gives these records.
- **Done when:** `--check` is clean; the six cases pass in the pyaces suite (132/132) with every earlier `got=` unchanged; local and ccsd.
- **Files:** `pyaces/classify_suite.py`, `pyaces/suite_classification.tsv`, `pyaces/pyaces_suite_runner.py`, `aces2/tests/fast/run_tests.py` (reference)

## Any time — fold into other work

The "any time" items (T-05, T-09, T-10, T-17) were finished on 2026-10-30. See [DONE.md](DONE.md).
