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
| T-01 | Per-module partial links that resolve names as the classic build does | correctness | high | large | 4 |
| T-08 | Incremental build | build | low | large | 4 |
| T-18 | Size checks in `get_all_irreps`/`put_all_irreps` | correctness | high | small | 5 |
| T-19 | Length and existence checks in `get_string_record` | correctness | high | small | 5 |
| T-20 | Remove glue sources nothing uses | cleanup | medium | small | 5 |
| T-21 | Fix `Get2ehpy`, add `get_2e_ints` | correctness | medium | medium | 6 |
| T-22 | ECPDATA in the `run()` and suite work directories | usability | medium | small | 6 |
| T-23 | Check the order of in-process stage calls | safety | medium | small | 6 |
| T-24 | Default `iuhf` from IFLAGS | usability | low | small | 6 |
| T-25 | `run()` results through a file, array records | usability | low | medium | 7 |
| T-26 | Python unit tests that need no build | tests | low | small | 7 |
| T-27 | Clean up the `a2_*.F` copies | cleanup | low | medium | 7 |
| T-28 | Gradient path (`rungrads`) | feature | medium | large | 4 |
| T-29 | Chained multi-job SCRIPT cases | feature | low | large | 4 |

## Stage 1 — low risk, immediate payoff

The stage 1 items (T-03, T-04, T-07, T-16) were finished on 2026-10-23. See [DONE.md](DONE.md).

## Stage 2 — structural cleanup (no change in behaviour)

The stage 2 items (T-11, T-12, T-15) were finished on 2026-10-23. See [DONE.md](DONE.md).

## Stage 3 — usability and maintainability

The stage 3 items (T-06, T-13, T-14) were finished on 2026-10-23. The existing `aces2py` function names were kept, and the lower-case API is provided separately as the `python/pyaces` package. See [DONE.md](DONE.md).

## Stage 4 — large structural changes (decide after a trial implementation)

T-02 was finished together with T-14's `pyaces.run()`. See [DONE.md](DONE.md).

### T-01. Per-module partial links that resolve names as the classic build does
- **Priority / size:** high / large
- **Problem:** a single `.so` holding about 107 archives is held together by about 60 hand-written rename pairs. A new module or a toolchain change can introduce new collisions, and the audit baseline carries 296 known differences.
- **To do:** partially link each entry module with its own `ACES_LINK_LISTS` (`ld -r`) and hide every symbol other than the entry point with `objcopy`. Shared COMMON blocks stay global. Try it on one module (e.g. vcc) first.
- **Done when:** 60/60 with no rename list; the audit differences drop substantially; `.so` size and build time are compared and recorded.
- **Files:** `pyaces/build.sh`, `aces2/Makefiles/GNUmakefile` (`ACES_LINK_LISTS`)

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

### T-18. Size checks in `get_all_irreps`/`put_all_irreps`
- **Priority / size:** high / small
- **Problem:** `size` comes from the caller and nothing checks it. `A2_getall`'s check sits inside `#ifdef _DASSERT`, which the pyaces build leaves off, so a `size` that is too small writes past the array. `put_all_irreps` does not check the length either.
- **To do:** compute the total length from `list_shape()` over the irreps, make `size` optional, and raise `ValueError`/`KeyError` for a wrong size or a missing list.
- **Done when:** the API tests cover the computed size and the error paths.
- **Files:** `pyaces/python/pyaces/lists.py`, `pyaces/tests/api_cases.py`

### T-19. Length and existence checks in `get_string_record`
- **Priority / size:** high / small
- **Problem:** with `nbytes` over 1024 `Cgetrecpy` calls `aces_exit(1)` and ends the interpreter. A missing record, or one shorter than requested, is not checked.
- **To do:** check the 1024 limit and `record_length()` in Python first.
- **Done when:** an API test sees all three error paths as exceptions.
- **Files:** `pyaces/python/pyaces/records.py`, `pyaces/tests/api_cases.py`

### T-20. Remove glue sources nothing uses
- **Priority / size:** medium / small
- **Problem:** `get1epy.F` (an old copy that still has the defects fixed in T-05), `getlstpy_dbg.F` (debug code that prints list 91) and `returnpy.F` are linked but neither exposed nor called.
- **To do:** confirm nothing calls them and delete them; fix the file lists in the docs.
- **Done when:** the common criteria, with no new audit entries.
- **Files:** `pyaces/a2_pyf/`, developer manual

## Stage 6 — second review: defects and usability

### T-21. Fix `Get2ehpy`, add `get_2e_ints`
- **Priority / size:** medium / medium
- **Problem:** for any `Name` other than `"2elints"` `Label` is used uninitialised. There is no Python wrapper and no test, and the result has never been checked with symmetry. It opens and closes Fortran units 1–4 itself and has a fixed buffer length of 600.
- **To do:** reject unknown names, add `get_2e_ints()`, check the unit numbers and the buffer length.
- **Done when:** an API test gets E(SCF) from `get_1e_ints` and `get_2e_ints` in C1 and C2v and matches xaces2.
- **Files:** `pyaces/a2_pyf/get2ehpy.F`, `pyaces/aux_pyaces/get2eints.F`, `pyaces/python/pyaces/integrals.py`

### T-22. ECPDATA in the `run()` and suite work directories
- **Priority / size:** medium / small
- **Problem:** `run()` and `pyaces_suite_runner.py` link only GENBAS. `vmol/readin.F` and `ecplib/ecpget.F` read ECPDATA, so an ECP calculation should fail.
- **To do:** add an `ecpdata=` argument (default: the ECPDATA next to GENBAS) and link it in the suite too.
- **Done when:** one ECP case run through `run()` matches xaces2.
- **Files:** `pyaces/python/pyaces/runner.py`, `pyaces/pyaces_suite_runner.py`

### T-23. Check the order of in-process stage calls
- **Priority / size:** medium / small
- **Problem:** calling a stage twice, or `run_hbar` after `run_cc`, quietly gives wrong values. The rules are only in a docstring.
- **To do:** record in `drivers.py` whether `init` ran and which stages finished, and raise `RuntimeError` when a rule is broken.
- **Done when:** an API test sees a wrong order as an exception.
- **Files:** `pyaces/python/pyaces/drivers.py`

### T-24. Default `iuhf` from IFLAGS
- **Priority / size:** low / small
- **Problem:** every driver needs `iuhf` passed in, and `Runee`/`Runpccd` ignore it.
- **To do:** with `iuhf=None`, take it from the REF value in IFLAGS after `init()`.
- **Done when:** the RHF and UHF tests pass without `iuhf`.
- **Files:** `pyaces/python/pyaces/drivers.py`

## Stage 7 — second review: cleanup

### T-25. `run()` results through a file, array records
- **Priority / size:** low / medium
- **Problem:** `Result` holds only the first element of the record, and the value is read from the log with a regular expression (with a special case for `np.float64(`).
- **To do:** have the worker write a result file (JSON/`.npy`) and let `run()` return several records and arrays. Keep the suite output format.
- **Done when:** the common criteria, plus an API test that gets an array record.
- **Files:** `pyaces/pyaces_run_case.py`, `pyaces/python/pyaces/runner.py`

### T-26. Python unit tests that need no build
- **Priority / size:** low / small
- **Problem:** `iuhf_from_zmat`, `moio` and `run()`'s result parsing can be tested without the `.so`, but are not.
- **To do:** add tests that never load the `.so` and run them before `run_api_tests.py`.
- **Files:** `pyaces/tests/`

### T-27. Clean up the `a2_*.F` copies
- **Priority / size:** low / medium
- **Problem:** the eight `a2_*.F` files are aces2 sources with the names changed. In `a2_getlst.F`/`a2_putlst.F` the renaming dropped the leading underscore of `_MAX_IO_GRPS`/`_MAX_IO_FAMS`, so they do not compile with `_ASSERT` on.
- **To do:** find out why the copies exist, then call the originals directly or generate the copies from them at build time.
- **Done when:** the common criteria, with every `got=` value unchanged.
- **Files:** `pyaces/a2_pyf/a2_*.F`, `pyaces/build.sh`

## Any time — fold into other work

The "any time" items (T-05, T-09, T-10, T-17) were finished on 2026-10-30. See [DONE.md](DONE.md).
