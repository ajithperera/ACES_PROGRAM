# pyaces TODO

Work still to be done. When an item is finished, remove it from this file and record it in [DONE.md](DONE.md).
For background and rationale, see the [improvement plan](pyaces_improvements_en.pdf) and the [developer manual](pyaces_developer_manual.pdf).

## Conventions

- **Number:** `T-<n>`. A number is never reused (a finished item keeps its number in DONE.md).
- **Priority:** high / medium / low. **Size:** small (a few hours) / medium (about a day) / large (several days, needs a trial implementation).
- **Done when:** a change counts as finished only after both the local workstation and ccsd show aces2 158/158, pyaces 60/60 and a matching link audit. Add any item-specific criteria to the item.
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
| T-08 | Incremental build | build | low | large | 4 |
| T-28 | Gradient path (`rungrads`) | feature | medium | large | 4 |
| T-29 | Chained multi-job SCRIPT cases | feature | low | large | 4 |

## Stage 1 — low risk, immediate payoff

The stage 1 items (T-03, T-04, T-07, T-16) were finished on 2026-10-23. See [DONE.md](DONE.md).

## Stage 2 — structural cleanup (no change in behaviour)

The stage 2 items (T-11, T-12, T-15) were finished on 2026-10-23. See [DONE.md](DONE.md).

## Stage 3 — usability and maintainability

The stage 3 items (T-06, T-13, T-14) were finished on 2026-10-23. The existing `aces2py` function names were kept, and the lower-case API is provided separately as the `python/pyaces` package. See [DONE.md](DONE.md).

## Stage 4 — large structural changes (decide after a trial implementation)

T-02 was finished together with T-14's `pyaces.run()`, and T-01 on 2026-11-27. See [DONE.md](DONE.md).

### T-08. Incremental build
- **Priority / size:** low / large
- **Problem:** every build wipes `gen/` and `build/` and unpacks about 37 archives again.
- **To do:** split the steps and their dependencies with make or meson.
- **Done when:** rebuilding after a change to one glue file is much faster, and a clean build gives the same result.
- **Files:** `pyaces/build.sh`

### T-28. Gradient path (`rungrads`)
- **Priority / size:** medium / large
- **Problem:** 59 of the suite's 67 EXCLUDED cases need gradients (starred variables 44, `GEOM=RIC` 7, `VIB=FINDIF` 6, `VIB=EXACT` 2). `rungrads.F` and `run1props.F` are left out of the build.
- **To do:** bring `Rungrads` back for single-point analytic gradients (SCF, CCSD) first, then try geometry optimisation as a Python loop (one step per fresh process).
- **Done when:** the gradient record (`GRADIENT`) agrees with xaces2 within 10⁻⁸; the classifier has a new category and the suite grows.
- **Files:** `pyaces/a2_pyf/rungrads.F`, `pyaces/build.sh`, `pyaces/classify_suite.py`

### T-29. Chained multi-job SCRIPT cases
- **Priority / size:** low / large
- **Problem:** the 31 SCRIPT cases ("chained multi-job case") are outside the first pass.
- **To do:** sort them by kind and pick those a Python driver chaining the stages could run.
- **Done when:** the cases moved over pass in the suite.
- **Files:** `pyaces/classify_suite.py`, `pyaces/pyaces_suite_runner.py`

## Stage 5 — second review (2026-11-13): small, immediate payoff

The stage 5 items (T-18, T-19, T-20) were finished on 2026-11-13. See [DONE.md](DONE.md).

## Stage 6 — second review: defects and usability

The stage 6 items were finished: T-21 on 2026-11-13, T-22 on 2026-11-14, T-23 and T-24 on 2026-11-16. See [DONE.md](DONE.md).

## Stage 7 — second review: cleanup

The stage 7 items were finished: T-25 on 2026-11-17, T-26 on 2026-11-18, T-27 on 2026-11-27. See [DONE.md](DONE.md).

## Any time — fold into other work

The "any time" items (T-05, T-09, T-10, T-17) were finished on 2026-10-30. See [DONE.md](DONE.md).
