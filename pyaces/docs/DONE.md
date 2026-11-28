# pyaces DONE

Record of finished work. New entries go at the top (newest first).
Items that came from [TODO.md](TODO.md) keep their number (`T-<n>`); work that was not in TODO is recorded as `D-<date>`.

## Conventions

```markdown
### T-00. Title (YYYY-MM-DD)
- **Commits:** `hash` (all of them, if several)
- **What changed:** what was changed and how
- **Verification:** local / ccsd results (aces2, pyaces, link audit), plus any extra checks
- **Open / notes:** follow-up work or caveats (omit if none)
```

---

### T-30. The six `h2o_gtdens_*` cases in the pyaces suite (2026-11-29)
- **Commits:** `6817848d` (code, tests, TSV), `629a38a1` (manual, `docs/programmer/testing.md`), this one (DONE/TODO)
- **What changed:**
  - `classify_suite.py`: a `test_results` line `RECORD N` with N > 1 becomes `RECORD#N` in the `record` column, as aces2's `run_tests.py` carries it. A new `tolerance` column holds the case's entry in aces2's `TOLERANCE_OVERRIDES`, read from `run_tests.py` with `ast` without running it (empty for every other case). TSV regenerated: 191 rows, the six new ones EOM (`Runee`, iuhf 0); every earlier row unchanged but for the empty new column.
  - `pyaces_run_case.py`: `<record>` may be `<label>#N`. The worker then reads the whole record and checks element N (`RECORD_TOO_SHORT` if it has fewer), and prints SUCCESS with the full value (`repr`) instead of 10 decimals. `pyaces_result.npz` is still keyed by the label. The first-element path is unchanged.
  - `pyaces_suite_runner.py`: the tolerance is the row's `tolerance` or `TOLERANCE` (1e-6); a case with its own tolerance prints `got=`/`ref=` in exponent form with `(tol …)`.
  - Unit tests `SuiteReference` (36 in all). Manual 8.6, 9.2, 9.3, 9.6, 10.3, history; `docs/programmer/testing.md`.
- **Verification:**
  - Local (ifort 2024.0): pyaces 132/132, every `got=` of the 126 earlier cases unchanged; py-unit 36/36, py-api 19/19. The six new ones: `GEN_OSCS#2` diff 1.9e-12, `GEN_OSCS#7` 1.9e-11 (tol 1e-6), the four `_bd_*` 4e-14 to 2.6e-13 (tol 1e-11).
  - ccsd (ifx 2023.2, PBS 9150): pyaces 132/132, py-unit 36/36, py-api 19/19; the six agree with the local values to 3e-17 or better, except `GEN_OSCS#7`, about 1e-11 apart (diff 8.2e-12 there).
  - `classify_suite.py --check`: clean, 191 rows.

### D-2026-11-29a. Upstream merge of the vee/vprops oscillator-strength fixes (2026-11-29)
- **Commits:** `ca1b6a44` (merge of upstream `14deaeeb` and `ef2aaa0c`, 46f80794..ef2aaa0c), this one (docs)
- **What changed:**
  - Upstream: vee's GENRLIZD_TDENS state-to-state densities and moments, and the beyond-dipole oscillator strengths in vee and vprops. `tablee_bd.F` and `osc_bd_init/fin.F`, `osc_init/fin.F` deleted; `lenvec.F`, `setvec.F`, `setres.F`, `vee_bd_moments.F`, `vee_bd_expnd2a.F`, `r2rmom.F`, `thr_moment.F` added. Six new aces2 cases `h2o_gtdens_*`, and `run_tests.py` checks the N-th element of a record (`GEN_OSCS 7`).
  - Conflicts: `pyaces/tools/localize.txt` (deleted by T-01, upstream added `rename vee newlst_`) and `collision_baseline.txt` (T-01's three lines, upstream removed the `newlst_` line). Both resolved as ours: with T-01 each partially linked module keeps its own `newlst_` local, so vee's and vcceh's copies no longer meet. The audit shows the same single `izero_` dup as before.
  - Build trap: the gmake build adds objects to `aces2/vee/libvee.a` (`ar r`) and never removes members, and the preprocessed `.f` of a deleted `.F` stays behind. So after the merge `libvee.a` still held `tablee_bd.o` (a second `SUBROUTINE TABLEE`) and the four `osc_*.o`. Fixed locally by deleting the stale `.f`/`.o` and both `libvee.a` copies; ccsd's job starts with `git clean -fdXq aces2` and had no such problem. After a merge that deletes aces2 sources, clean aces2 first.
- **Verification:**
  - Local (ifort 2024.0), clean `libvee.a`: aces2 191/191 (185 plus the six `h2o_gtdens_*`), ring 49/49, pyaces 126/126, py-unit 34/34, py-api 19/19. Audit: 0 calls into data, 0 shadows, 1 dup (in the baseline).
  - ccsd (ifx 2023.2, PBS 9145, clean aces2 rebuild): the same counts and the same audit. This also verifies D-2026-11-28a on ccsd.
  - Pushed to origin, ccsd and upstream (`ca1b6a44`).
- **Open / notes:** the six `h2o_gtdens_*` cases were added to the pyaces suite by T-30.

### D-2026-11-28a. run(): an ACES II error is ACES_ERROR, no longer CRASH (2026-11-28)
- **Commits:** `4f88fa6a` (code and test), this one (docs)
- **What changed:** `aces_exit` ends the worker inside Fortran, before it can print a `PYACES_CASE_RESULT:` tag, and `run()` called every untagged failure `CRASH`, so an input error (exit code 1) and a SIGSEGV had the same status. Found while writing the Korean detail document (a wrong basis name gave `CRASH 1`). Now an untagged failure with a positive exit code is `ACES_ERROR` and one killed by a signal stays `CRASH`; tags, `TIMEOUT` and `NO_RESULT_FILE` are unchanged. The suite runner already told the two apart (`FAIL_CLEAN` / `CRASH`) and is not touched. `CalculationError` docstring and manual 7.7 updated.
- **Verification:** local: py-unit 34/34 (new `test_aces_error`, a stand-in worker that prints `@ACES_EXIT` and exits 1), py-api 19/19; `run("cc")` with `BASIS=NO-SUCH-BASIS` gives `ACES_ERROR 1`. Python only, so the build, aces2 and the pyaces suite are unaffected. ccsd: py-unit 34/34, py-api 19/19 (PBS 9145, with D-2026-11-29a).

### T-08. Incremental build: closed without a change (2026-11-28)
- **Commits:** none (this entry only)
- **What changed:** nothing. When the item was written, each build unpacked about 37 archives and patched some of them. T-01 replaced that with per-module partial links (`ld -r`), and a full `pyaces/build.sh` now takes 6.9 s on the local workstation (two runs, 5.1 s user):

  | Step | Time |
  |---|---|
  | f2py | 0.4 s |
  | C | 0.3 s |
  | Fortran (36 files) | 0.7 s |
  | 18 partial links and the final link | 1.7 s |
  | Import test | 0.3 s |
  | `--calls` check and link audit | 2 s |

  An incremental build could save at most about 4 s, and it would bring back the stale-object risks a clean build avoids: a removed source whose `.o` the `build/*.o` glob still links, or an aces2 header change that no dependency list knows about. Closed by decision (user, 2026-11-28).
- **Open / notes:** reopen this if the build gets slow again, for example if many more modules are partially linked.

### T-29. Chained multi-job SCRIPT cases (2026-11-28)
- **Commits:** `7fd09fa4` (code), `8795bc1d` (manual)
- **What changed:**
  - The 31 SCRIPT cases, sorted by kind:
    - 8 run only `xaces2` jobs that pyaces can do. Each now runs as category CHAIN: `basis_fallback_h2o`, `s_039`, `s_108`, `s_040`, `s_119c/d/e` and `s_122a.bw`.
    - 11 run other programs themselves: xjoda with xrunpccd or xoorot (the 9 OO-pCCD cases), xa2proc (IRC), or the parallel finite-difference loop (`s_001h`).
    - 5 source `erdgrad_check.sh` (ERD against xvdint).
    - 7 have a job pyaces does not run: VIB (`s_034`, `s_038`, `s_075a`, `s_119b`), `HFSTABILITY=FOLLOW` (`s_119a`), and `PROPS=EOM_NLO` (`s_075b/c`, the new higher-order properties rule).
  - No new driver: `pyaces/script_bin/xaces2` stands in for xaces2. The suite runner runs the case's SCRIPT as the aces2 suite does (`sh`, `GENBAS`, `ECPDATA`, `USERDIR` outside the work directory), with `script_bin` first on PATH. The script's own steps are unchanged: the files it writes, what it saves to `USERDIR` and moves back, its cleanups. Each `xaces2` job is classified with `classify()` and run by `pyaces_run_case.py` in a process of its own. A job pyaces does not run stops with `@PYACES_XACES2` instead of falling back to the real xaces2. Then the new `Readrec` entry reads the record from the JOBARC the script leaves, where the aces2 suite reads it with xa2proc.
  - `pyaces_run_case.py` closes JOBARC (`Acesjafin`) when it finishes, as every ACES II program ends with `aces_fin`. Before, the next job and `Readrec` found an unfinalized archive without `TOTENERG`.
  - `classify_suite.py`:
    - `classify_script()`: a SCRIPT is CHAIN when, with its heredocs and comments removed, it names no ACES II program but `xaces2` and sources nothing, and every ZMAT it writes classifies as runnable. Otherwise it stays SCRIPT, with the reason.
    - `RUNNABLE`, shared with the runner and the shim.
    - An exclusion for higher-order properties (`PROPS` other than first order). No ZMAT case uses them.
  - Unit tests `ClassifyScript` and `ScriptXaces2` (33 in all). Manual: file table, 8.6, 9.1, 9.3, 9.4, 9.6, 10.3, history. `docs/programmer/testing.md`.
- **Verification:**
  - Local (ifort 2024.0): pyaces 126/126 (the 118 before with every `got=` unchanged, and 8 CHAIN), py-unit 33/33, py-api 19/19.
  - All 8 CHAIN energies agree with the classic run to the 10 decimals the aces2 suite log prints. `s_039`'s second job reads `OLDMOS` and the GUESS file (`@READGS-I`).
  - ccsd (ifx 2023.2, PBS 9109, checked together with T-28): pyaces 126/126, py-unit 33/33, py-api 19/19. The 8 CHAIN energies are the same as locally to every printed digit.
- **Open / notes:** the 23 SCRIPT cases left need programs pyaces has no entry for (xrunpccd's OO-pCCD loop, xa2proc's IRC and parallel finite differences, xerdgrad), or frequencies.

### T-28. Gradient path: Rungrads and geometry optimization (2026-11-28)
- **Commits:** `56c3834b` (aces2), `c7dc16f7` (pyaces), `9fe50fcf` (manual)
- **What changed:**
  - aces2: `dens` (VDENS), `anti`, `bcktrn` and `vdint` are SUBROUTINEs with thin PROGRAM wrappers (`XDENS`, `XANTI`, `XBCKTRN`, `XVDINT`), the pattern vcc and vtran already use. The bodies are unchanged: each still starts with `CRAPSI` and ends with `aces_fin`, and `aces_init` is reentrant, so in pyaces each one starts from disk as a new process would. vdint reuses the process's heap when `aces_init`'s `xFlag` says there is one. anti's `SETMET` no longer ends the process for MBPT(2) (`aces_fin`, `STOP`); it sets `MBPT2` and ANTI returns. The classic gradients of the 10 single-point references are unchanged to every printed digit.
  - `a2_pyf/rungrads.F` rewritten and built (it was left out): the programs of `job_control.F`'s single-point gradient. That is the classic `rmfiles`, Ints, V2ja and Vscf; for a correlated CALC, vprops' Props (single point only), Vtran, Intproc, Vcc, Vlambda (unless IFLAGS(87)), Vdens, Anti and Bcktrn; then Vdint. It stops with `@RUNGRADS` (`rungrads_stop.F`) on the routes it does not run: `NDROPGEO`, ACCSD(T), DFT, EOM, ERD, `DIRECT`, numerical gradients, and `EVAL_HESS` in an optimization. It closes unit 99 (FOCKCD), which intprc leaves open and dens writes to. The four modules are in `tools/partial.txt`.
  - `Acesjainit` calls `aces_init_rte` first, so it works in a process without `Init()`.
  - Optimization: `pyaces_run_case.py` entry `Optimize` loops child processes (`Optcycle`: `Init()`, `Rungrads`, `DIRTYFLG`=0, `Acesjafin`) as `opt_anyltcl.F` loops xjoda. A child that exits 0 without its STEP line is Joda's `STOP` at convergence, and the parent then checks `JODADONE`.
  - `classify_suite.py`: category OPT (`Optimize`), `opt_unsupported()` for the routes Rungrads does not run, and an OEP exclusion (xintpack). The suite runner runs OPT. `pyaces.run_grads()`, `run("grad")`, `run("opt")`.
  - The TSV had not been regenerated since the 2026-11-06 upstream merge, which added 27 cases. Regenerated: 185 rows, CC 39, EXCLUDED 36, OPT 34, SCRIPT 31, KS 26, SCF 9, EOM 9, PCCD 1. Of the new cases 24 run and pass; the three OEP cases are excluded.
  - API tests `grads_scf`, `grads_ccsd`, `run_opt` (19 in all). Manual: 5.1 table, 7.3 Rungrads, 8.4, new 8.7, 9.2–9.5, 10.3, history. `docs/programmer/testing.md`.
- **Verification:**
  - Local (ifort 2024.0): aces2 185/185, pyaces 118/118 (60 earlier cases with every `got=` unchanged, 34 OPT, 24 from the upstream merge), py-unit 24/24, py-api 19/19, col-72 check 0. Audit: 0 calls into data, 0 shadows, 1 dup (in the baseline). Suite time 188 s, mostly the KS cases added by the merge.
  - Single-point gradients against xaces2 (SCF RHF/UHF, CCSD RHF/UHF/ROHF, CCSD(T), MP2 RHF/UHF, MP3): `GRADIENT` and `TOTENERG` agree to every printed digit (max |dG| = 0). The frozen-core CCSD reference takes the runchg path, and Rungrads stops on it.
  - Optimizations: 33 of the 34 take as many gradients as xaces2, and their final energies agree to the aces2 log's printed digits (22 to 10 decimals, the rest within 5×10⁻¹⁰).
  - ccsd (ifx 2023.2, PBS 9109, together with T-29): `git clean -fdXq aces2`, then aces2 and pyaces rebuilt. Results:
    - aces2 185/185, every `got` value the same as the ccsd run before T-28, so the four converted modules leave the classic programs unchanged there too.
    - pyaces 126/126, py-unit 33/33, py-api 19/19. The 60 earlier `got=` values are unchanged.
    - Link audit as locally: 1 finding, in the baseline.
    - Against the local run, 124 of 126 values agree to every printed digit. `ric_qst2_h2co_hcoh` differs by 1×10⁻¹⁰ (the last printed digit). `cart_constrained_131` differs by 5.6×10⁻⁹. Classic xaces2 itself differs between the two machines on that case, by 4.5×10⁻⁸.
    - On ccsd, pyaces against classic: 105 identical, 20 within 5×10⁻¹⁰, `cart_constrained_131` 4.8×10⁻⁸.
- **Open / notes:**
  - `cart_constrained_131` takes 19 gradients against xaces2's 22, and the final energies differ by 3×10⁻⁹. Cycles 1 and 2 agree, and the third geometry differs in the last bits (`@ALIGN_FRAME` residual 2.2×10⁻¹⁵ against 3.1×10⁻¹⁵, Hessian rows at 10⁻¹¹). The constrained optimizer amplifies this, and both runs reach the same minimum.
  - Still excluded: VIB (frequencies), numerical gradients, Hessians, ACCSD(T), EOM, ERD, direct integrals, frozen core, DFT gradients and OEP.

### T-01. Per-module partial links that resolve names as the classic build does (2026-11-27)
- **Commits:** `e17298c0` (code), `95ac2c82` (manual)
- **What changed:**
  - Each of the 14 modules pyaces enters (`tools/partial.txt`: joda, vmol, vmol2ja, vscf, vtran, intprc, vcc, lambda, hbar, vee, props, vprops, dirmp2, intgrt) is linked on its own by `tools/partial_link.py`: `ld -r -u <entry>` over that module's `ACES_LINK_LISTS` entry, in the classic order. Then every code symbol except the entry points is made local (`objcopy --keep-global-symbols`). Every reference inside `build/part_<module>.o` is bound as in xMODULE. COMMON blocks stay global; data an object defines outright (BLOCK DATA) is made weak, so it merges with the archives' copy.
  - acescore is left out of the partial links and linked once. A copy per module duplicated `aces_init`'s SAVEd state, and in the trial every case then failed with `@V2JA: Insufficient memory available`.
  - The final link is the classic one for any program: the pyaces objects and the partial objects, then `LIST_DEF_LIBS` (libr, libr_extn, acesutil, acescore, tools), the MPI stubs, MKL, lb and linpack. BLAS now comes from MKL; lb's reference BLAS used to come first. `-Wl,-Map` records which archive members were pulled.
  - Removed: the one-group link of about 107 archives, the patched archives (`build/patched_libs`), the MAIN__ localization, the about 60 renames in `tools/localize.txt`, the automatic a2mix/aux/rpa/scrnc renames, runee's `props_` rename, and `tools/common_shadow_baseline.txt`.
  - `tools/collision_audit.py` was rewritten. `--calls` (calls from pyaces or partial objects bound to data) still fails the build. The report checks COMMON blocks inside the partial objects named like a routine the module calls, and routines that more than one of the shared libraries define. The baseline went from 296 entries to 1: `izero_`, tools' C copy against libr's Fortran one, which do the same thing.
  - Manual chapters 5 and 6 rewritten; the renames are kept as history in section 5.4.
- **Verification:**
  - Local (ifort 2024.0): pyaces 60/60, py-unit 24/24, py-api 16/16. All 60 `got=` values the same as before T-01 to every printed digit. Audit: 0 calls into data, 0 shadows, 1 dup (in the baseline). Suite time 39.1 s → 33.9 s (105.ks 11.2 s → 8.4 s). `.so` 9.9 MB → 11.5 MB. Build about 38 s.
  - ccsd (ifx 2023.2, PBS 9104, rebuilt pyaces): build OK, import OK, audit the same as locally (0 calls, 0 shadows, 1 dup; it was 269 against 245 locally before), pyaces 60/60, py-unit 24/24, py-api 16/16. All 60 `got=` values the same as the previous ccsd run and the local run. Suite time 42.4 s → 38.8 s. `.so` 10.9 MB.

### T-27. Clean up the `a2_*.F` copies (2026-11-27)
- **Commits:** `659c6214` (code), `020efec1` (manual)
- **What changed:**
  - Why the copies existed: none of the eight `a2_*.F` files (`a2_getrec`, `a2_putrec`, `a2_getlst`, `a2_putlst`, `a2_getall`, `a2_putall`, `a2_getcrec`, `a2_putcrec`) differed from its aces2 original except in the subroutine name, plus the dropped underscore of `_MAX_IO_GRPS`/`_MAX_IO_FAMS` in `a2_getlst`/`a2_putlst`. The originals each already resolve to a single definition in the `.so`, the acescore one (`getrec`, `putrec`, `getlst`, `putlst`) or the acesutil one (`getall`, `putall`, `getcrec`, `putcrec`). libc4 also defines a `getlst_`, but the link already takes acescore's. So the copies ran the same code under another name.
  - The eight copies were removed. The 13 wrappers that called them (`*recpy.F`, `getlstpy.F`, `putlstpy.F`, `getallpy.F`, `putallpy.F`, `get1ehpy.F`, `get2ehpy.F`) call the originals. With the copies gone, the `_ASSERT` build no longer breaks.
  - `-DF_64BIT` stays in `build.sh` so that aces2's headers (`maxbasfn.par`, `mxcbf.par`, ...) mean the same as in aces2's own build. Its comment no longer refers to the copies. The manual's file table, `SOURCES`, `-DF_64BIT` and `Getlstpy` entries were updated to match.
- **Verification:**
  - Local (ifort 2024.0, rebuilt): link audit output the same as the previous build, word for word (245 locally), no `a2_*` symbols left in the `.so` and no undefined record/list routines, pyaces 60/60 with every `got=` value unchanged, py-unit 24/24, py-api 16/16.
  - ccsd (ifx 2023.2, PBS 9103, rebuilt pyaces): audit 269, pyaces 60/60, py-unit 24/24, py-api 16/16, no `a2_*` symbols. All 60 `got=` values are the same as the previous ccsd run and the local run.

### T-26. Python unit tests that need no build (2026-11-18)
- **Commits:** `e10626a9` (code), `69279071` (manual, user and testing chapters)
- **What changed:**
  - New `pyaces/tests/unit_tests.py`, 24 tests that never import `aces2py` (each test fails if it does) and use only the standard library and numpy (unittest, since ccsd has no pytest):
    - `iuhf_from_zmat`: the RHF default, the `REF`/`REFERENCE` keywords, `QRHF_GENERAL` with and without `MAKERHF`, and `#` comment lines (the commented-out `#REF=UHF` of 035.ccsd).
    - `moio`: lookups, the documented repeated labels and numbers kept as lists, and the table shape. `recname` padding and the over-long name.
    - The driver checks of T-23 that run before the Fortran is called: a stage before `init`, anything after `run_ee`, a closed or already open JOBARC, `run_ee(2)`, and `_parts` for the branches that do not read JOBARC.
    - `run()` against a stand-in worker that takes the same arguments as `pyaces_run_case.py`: the refused arguments (no work directory is made), success with `records`/`iuhf`/dtypes, the arguments passed to the worker (`auto` for `iuhf=None`), the work directory (ZMAT text or path, the GENBAS link and the ECPDATA link only when one is beside GENBAS), temporary directories (removed, kept with `keep=True` or on failure), and the failures `RUNCC_FAILED` (tagged), `NO_RESULT_FILE`, `CRASH` (SIGABRT) and `TIMEOUT`.
  - The last lines are the same `=== Summary ===` block as `run_api_tests.py`. `run_tests.sh pyaces` runs it before the API tests (log `build_logs/unified_test_pyaces_unit.log`) and prints it as the `py-unit` row before `py-api`.
- **Verification:**
  - Local (ifort 2024.0; Python only, no rebuild): pyaces 60/60 with every `got=` value unchanged, py-unit 24/24, py-api 16/16.
  - ccsd (ifx 2023.2, PBS 8850, pyaces only): audit 269, pyaces 60/60, py-unit 24/24 (the first run under ccsd's Python 3.12), py-api 16/16. All 60 `got=` values are the same as the local run.

### T-25. `run()` results through a file, array records (2026-11-17)
- **Commits:** `533b4300` (code), `d3a2f0b9` (manual)
- **What changed:**
  - `pyaces_run_case.py` takes an optional fifth argument, a JSON list of `[name, "f" | "i"]`, and on success writes `pyaces_result.npz` in the work directory: the main record and each extra record whole (float64 or int64), plus `_iuhf` (for `Runee`, read from IFLAGS(11) after the run). It prints `PYACES_CASE_RESULT: SUCCESS` only after the file is written. A missing extra record is `RECORD_MISSING '<name>'`, a write error `RESULT_FILE_FAILED`. An older result file is removed at the start. The log lines the suite runner reads did not change.
  - `run(..., records=())`: each item is a name (float64) or `(name, np.float64 | np.int64)`. `Result` gained `records` (a dict of 1-D arrays, the main record included) and `iuhf` (the value the worker used); `value` is `records[record][0]`. The value is no longer parsed from the log (the `np.float64(` special case is gone). A bad dtype, a name over 8 characters or a duplicate raises before anything runs; SUCCESS without the file is status `NO_RESULT_FILE`.
  - API test `run_records` (H2O RHF SCF): `SCFEVLA0`, `IFLAGS` (int64) and `NBASTOT` from `run()` equal the in-process ones, `value == records["TOTENERG"][0]`, `iuhf == 0`, the temporary directory is removed, `RECORD_MISSING` for a record the run does not write, and the refused arguments. 16 API tests.
- **Verification:**
  - Local (ifort 2024.0; Python only, no rebuild): pyaces 60/60 with every `got=` value unchanged, py-api 16/16.
  - ccsd (ifx 2023.2, PBS 8798, pyaces only): audit 269, pyaces 60/60, py-api 16/16. All 60 `got=` values are the same as the local run.
- **Open / notes:**
  - The suite case directories now also get a `pyaces_result.npz` (untracked, under `suite_run/`).

### T-24. Default `iuhf` from IFLAGS (2026-11-16)
- **Commits:** `92be8249` (code), `2ca7a0f8` (manual and user chapter)
- **What changed:**
  - `iuhf` is now optional in every driver (`run_ints` ... `run_intgrt`). Left out, it is 0 if IFLAGS(11) (REFERENCE) is RHF and 1 otherwise, the rule `aces_init` uses (Joda already turns QRHF into UHF). A value other than 0/1, or one that disagrees with IFLAGS, raises `ValueError` before the Fortran is called. New `pyaces.reference_iuhf()` returns that value after `init()`.
  - `run_ee(iuhf=None)` only checks the value: `Runee` sets iuhf itself in `aces_init`.
  - `run()` no longer guesses iuhf from the ZMAT text: with `iuhf=None` it passes `auto` to the worker, which reads IFLAGS after `Init()` and logs `iuhf=<n> from IFLAGS(11)=<v>`. `run(..., iuhf=2)` raises `ValueError`.
  - `iuhf_from_zmat` (kept, no longer used by `run()`) skips `#` comment lines; the old guess got 035.ccsd wrong because of a commented `#REF=UHF`.
  - The IFLAGS rule agrees with the suite's iuhf for all 60 cases.
  - API tests `scf_rhf` and `scf_uhf` run without `iuhf`, check `reference_iuhf()`, and that a disagreeing or invalid iuhf raises; `scf_uhf` also checks `run('scf')` with `iuhf` left out (E(UHF) and the log line).
- **Verification:**
  - Local (ifort 2024.0; Python only, no rebuild): pyaces 60/60 with every `got=` value unchanged, py-api 15/15.
  - ccsd (ifx 2023.2, PBS 8787, pyaces only): audit 269, pyaces 60/60, py-api 15/15. All 60 `got=` values are the same as the local run.
- **Open / notes:**
  - The suite runner still passes the iuhf from its case classification; with `auto` it would get the same values.

### T-23. Check the order of in-process stage calls (2026-11-16)
- **Commits:** `fc506b2b` (code), `ab3e2993` (manual and user chapter)
- **What changed:**
  - `drivers.py` keeps per-process state (`init` done, `run_ee`, JOBARC open, the parts that have run). Before calling the Fortran, each stage works out which parts (ints, scf, cc, hbar, dirmp2, intgrt, props) its entry point is about to run, picking the branch as the Fortran does (IIII on disk for `Runscf`; `SCFEVCA0`, then `CC_DONE` for `Runcc`/`Runhbar`/`Rundirmp2`/`Runintgrt`; `Runpccd` always runs the whole chain), and raises `RuntimeError` if one of them already ran in this process.
  - Also refused: a stage before `init`, `init` twice, `run_ee` with `init` or any other stage (it reads ZMAT itself), a stage or `close_jobarc` while JOBARC is closed, `open_jobarc` while it is open (that was a hard `aces_exit`).
  - Still allowed: `init/run_ints/run_scf/run_cc`, `init/run_scf/run_hbar`, `init/run_scf/run_dirmp2`, `close_jobarc/open_jobarc`. The raw `aces2py.Run*` functions and the suite worker are not checked and did not change.
  - API test `stage_order` (H2O CCSD): every refused call raises without running anything (`SCFEVCA0` and `HBAR` stay absent), and `init/run_ints/run_scf/run_cc` still gives xaces2's SCF and CCSD energies. 15 API tests.
- **Verification:**
  - Local (ifort 2024.0; Python only, no rebuild): pyaces 60/60 with every `got=` value unchanged, py-api 15/15.
  - ccsd (ifx 2023.2, PBS 8785, pyaces only): audit 269, pyaces 60/60, py-api 15/15. All 60 `got=` values are the same as the local run.
- **Open / notes:**
  - The state is per process. A new process in a directory that already has JOBARC starts afresh, and the Fortran then skips what JOBARC says is done.

### T-22. ECPDATA in the `run()` and suite work directories; ecplib's SYMEQV (2026-11-14)
- **Commits:** `cec31444` (code), `64d34b5f` (manual and user chapter)
- **What changed:**
  - `run(..., ecpdata=None)` links ECPDATA into the work directory under that name (vmol and ecplib open `ECPDATA` for `ECP=ON`); by default the ECPDATA next to GENBAS if there is one, and a path that does not exist is a `FileNotFoundError`. `pyaces_suite_runner.py` and `tests/run_api_tests.py` link it too. Before, an ECP run stopped in `ECPGET` (no ECPDATA).
  - With ECPDATA in place vscf still stopped: `ECP1INTS` was 36 words, it expected 136 (Cl2 SBKJC, 16 functions). In the one .so ecplib's `ECP_MAIN` called joda's `SYMEQV`, which gives 0 for a generating atom and that atom's number for the others, where ecplib's gives each atom's orbit index; so `ECP_int_driver` covered only the second of the two Cl atoms. `rename joda symeqv_` in `tools/localize.txt` (joda's `mkvmol` keeps its own, ecplib gets its own; `ecp_grdint_main` calls it too). ecplib is a library module with no `ACES_LINK_LISTS` entry, so the collision audit did not see the call; the audit count did not change.
  - API tests `ecp_scf` (in process: SCF against xaces2, `ECP1INTS` is 136 words) and `ecp_run` (`run('cc')` against xaces2, a missing `ecpdata` path raises, a GENBAS with no ECPDATA beside it links nothing and the run fails). References from xaces2: E(SCF) −29.2791196399, E(CCSD) −29.357525419132. 14 API tests.
- **Verification:**
  - Local (ifort 2024.0): audit 245, pyaces 60/60 with every `got=` value unchanged; the ECP tests agree with xaces2 to 2e-11 (SCF) and 3e-13 (CCSD).
  - ccsd (ifx 2023.2, PBS 8764, pyaces only): audit 269, pyaces 60/60, py-api 14/14. All 60 `got=` values are the same as the local run.
- **Open / notes:**
  - Without ECPDATA vmol's `open` leaves an empty `ECPDATA` file in the work directory; the first version of `ecp_run` checked that the file did not exist and failed.
  - Library modules (ecplib, libr, tools, ...) remain invisible to the audit; other calls of this kind can only be found by a test on that path.

### T-21. `Get2ehpy` fixed, `get_2e_ints` (2026-11-13)
- **Commits:** `3d7783a0` (code), `a67afb49` (manual and user chapter)
- **What changed:**
  - `Get2ehpy` used `Label` uninitialised for any name but `"2elints"`; it now rejects an unknown name and a wrong `Ndim` and leaves `Dest` alone.
  - `Get2EInts(Label,G2,Nao,Ierr)` reads IIII, IJIJ, IIJJ and IJKL (those that exist) on a unit nothing has open (from 91 up) instead of units 1–4, zeroes `G2` first and checks every index against 1..Nao (`Ierr=1`: integrals of another basis, `G2` zero; `Ierr=2`: no IIII, `G2` untouched). The record length 600 is the one vmol and the ERD driver write and vscf reads.
  - With symmetry the file indices are already SO indices in irrep order, so the result is in the basis of `get_1e_ints` and `SCFEVCA0`.
  - Python: `get_2e_ints(max_gib=4.0)` returns `(n,n,n,n)` (chemists' notation); `RuntimeError` before `init()`/`run_ints()`, `MemoryError` above the limit.
  - API tests `two_electron_c2v`/`_c1` (STO-3G) and `two_electron_631gs_c2v`/`_c1` (H2O 6-31G*, where every integral file spans several records): permutational symmetry, E(SCF) from the integrals and the SCF density against xaces2 within 1e-8, C^T F C diagonal, bad name and `Ndim` leave the buffer alone, `MemoryError`. The 6-31G* reference −76.0090093395 is from xaces2 (the same with and without symmetry). 12 API tests.
- **Verification:**
  - Local (ifort 2024.0): audit 245, pyaces 60/60 with every `got=` value unchanged, py-api 12/12.
  - ccsd (ifx 2023.2, PBS 8748, pyaces only): audit 269, pyaces 60/60, py-api 12/12. All 60 `got=` values are the same as the local run.

### T-18, T-19, T-20. Size checks for whole lists and character records; unused glue removed (2026-11-13)
- **Commits:** `3c582a62` (code), `8915be45` (TODO and manual)
- **What changed:**
  - T-18: `Getallpy`/`Putallpy` passed the caller's `Ndim` straight to `getall`/`putall`, whose length check is compiled only with `_DASSERT`, so a short array was written past its end. New f2py function `Getalldimpy(irrep, list)` works out the length the way `getall` walks the list (`IRPDPD` by `ISYTYP`) and returns -1 if a block it would read is missing or has another shape. `Getallpy`/`Putallpy` check it and do nothing for a short array. Python: `all_irreps_length()`; `get_all_irreps(lst, irrep, size=None)` sizes itself; both whole-list functions raise `KeyError`/`ValueError` (28 exposed functions).
  - T-19: `get_string_record` checks the record exists and is long enough (a longer request is fatal in `getrec`), and `nbytes` defaults to the whole record. The character-record limit is now 8192 bytes, the 1024-word buffer `getcrec`/`putcrec` use (`Cgetrecpy` returned at most 1024, so `EVCSYMAF` could not be read past 128 basis functions). `Cputrecpy` rejects a length outside 1..8192 or longer than the string; `put_string_record` raises first. `STRING_RECORD_MAX` is exported.
  - T-20: removed `get1epy.F`, `getlstpy_dbg.F`, `returnpy.F`; nothing referenced them.
  - API tests: `records` and `lists` cover the new paths (default sizes, a padded size, short sizes, missing lists and records, `Getallpy` leaving a short array alone, `put_all_irreps` round trip, a 2850-byte string record).
- **Verification:**
  - Local (ifort 2024.0): audit 245 (the same as the build before the change), pyaces 60/60 with every `got=` value unchanged, py-api 8/8.
  - ccsd (ifx 2023.2, PBS 8747): audit 269, aces2 185/185, pyaces 60/60, py-api 8/8. All 60 `got=` values are the same as the local run.
- **Open / notes:**
  - f2py drops the trailing padding of a character output, so `get_string_record` can return fewer than `nbytes` bytes. The first version of the test expected 32 bytes and failed; the docstring now says so.
  - The audit's one NEW entry, `newlst_` (the .so takes vee's, pdens expects vcceh's), was already in the 2026-11-06 build after the upstream merge (local 244→245, ccsd 268→269). Not looked into yet.
  - aces2 now has 185 fast cases (upstream added some); the TODO's "aces2 158/158" criterion means the whole suite.
  - `pyaces.moio` lists numbers 901, 1901, 4901 and the like, but MO-list numbers stop at 500 (`_MAX_IO_FAMS`); they look like list and column run together. Not changed.

### T-17. API unit tests (2026-10-30)
- **Commits:** `22ef0230`
- **What changed:**
  - New `pyaces/tests`. `api_cases.py` holds 8 tests and their ZMATs; `run_api_tests.py` runs each test in a fresh process and directory and prints a Summary block. `run_tests.sh pyaces` runs them after the suite (log `build_logs/unified_test_pyaces_api.log`) as a separate `py-api` roll-up row.
  - Tests:
    - `records`: `Getreclenpy`, missing records, float64/int64/character round trips, reopen.
    - `scf_rhf`, `scf_uhf`: energies against xaces2, and reading vscf's character record `EVCSYMAF`.
    - `hbar_from_scratch`, `hbar_after_scf`: CCSD energy and the `HBAR` record.
    - `lists`: list 46 by irrep and column vs `get_all_irreps`, error paths, `put_list`.
    - `one_electron_c2v`, `one_electron_c1`: `CᵀSC = 1`, block structure with an empty irrep, and E(SCF) rebuilt from `oneh` against xaces2.
  - The reference energies are from xaces2, not pyaces.
  - Runhbar's "CC done" branch is not tested: it needs a `CC_DONE` record without `SCFEVCA0`, and no ACES II program writes `CC_DONE`, so the API cannot reach it.
  - The tests found two character-record defects, now fixed:
    - `Cputrecpy` declared `Source` as `Character*8`, so only 8 characters were stored and the rest of the record was whatever followed in memory. It is now assumed-length, and `put_string_record` passes the bytes directly.
    - pyaces was compiled without aces2's `-DF_64BIT`, so `a2_getcrec`/`a2_putcrec` counted 4-byte words. `Cgetrecpy` on a record written by aces2 (e.g. `EVCSYMAF`) asked for twice its length and ended the process ("record length mismatch"). `FFLAGS` now has `-DF_64BIT`; in pyaces it only affects those two files.
- **Verification:**
  - Local: py-api 8/8; audit 244; pyaces 60/60 with every `got=` value unchanged.
  - With `f97a9759` reverted in a scratch copy, `hbar_after_scf` crashes (SIGSEGV), and the six tests that call `record_length` fail on `Getreclenpy`. The build's `--calls` check also reports the two `hbar_` calls.
  - `scf_uhf` still passes on that copy: the 4-byte `Iuhf` happened to arrive as 1, so the test cannot show that fix.
  - The new character-record checks fail on the code before this change.
  - ccsd (ifx/icx 2023.2, PBS 8129): audit 268 with no NEW entries, aces2 158/158, pyaces 60/60 with every `got=` value identical to the T-09 run, py-api 8/8 (the xaces2 references from the local ifort build hold to 10⁻⁸ there).

### T-10. Fewer assumptions about the build environment (2026-10-30)
- **Commits:** `442efa80`
- **What changed:**
  - The top-level half was already done by Ajith's `f444e634`. `build.sh` checks for configure's `ACES_PROGRAM_FC`, and the ifort→ifx shim is gone; in setvars/path mode it passes `PYACES_MODULES=""` after loading the toolchain itself.
  - Left: `pyaces/build.sh` run on its own ignored `build_config.sh` and loaded the HiPerGator module set. On this workstation (setvars mode, but `module` exists) that failed with "Unable to locate a modulefile for 'intel/2025.1.0'".
  - It now takes, in order: `PYACES_MODULES` when set (CMake superbuild, `../build.sh`); a non-empty `ACES_PROGRAM_MODULES`; `build_config.sh`'s `aces_program_load_env` with its `ACES_PROGRAM_FC`/`ACES_PROGRAM_CC`; the HiPerGator set only without a `build_config.sh`. A config from an older `./configure` (no loader) still gets its module set.
  - The build log has a `compilers:` line.
- **Verification:**
  - Local, setvars mode: `bash pyaces/build.sh` on its own, `./build.sh pyaces`, and `PYACES_MODULES=""` with setvars loaded all build. The standalone run used ifort and icx 2024.0. Audit 244 each time.
  - pyaces 60/60 for the standalone and top-level builds, every `got=` value identical to the run before T-09.
  - ccsd, modules mode (ifx/icx 2023.2, PBS 8128): `bash pyaces/build.sh` on its own after `module purge` loads configure's modules itself, uses ifx and icx, audit 268, pyaces 60/60. Then `./build.sh pyaces`: audit 268, aces2 158/158, pyaces 60/60. Both runs give every `got=` value identical to the T-09 ccsd run.

### T-09. Compiler and flag cleanup (2026-10-30)
- **Commits:** `0213f6a7`
- **What changed:**
  - `pyaces/build.sh` compiles the f2py C module and `fortranobject.c` with `$PYACES_CC` instead of `mpicc`; neither uses MPI. The top-level `build.sh` passes configure's `ACES_PROGRAM_CC` (icx locally and on ccsd) and checks for it instead of `mpicc`. Standalone, the default is icx, else gcc. Locally `mpicc` was Intel MPI's wrapper around gcc.
  - `-qopenmp` is dropped from the Fortran flags. The pyaces sources have no OpenMP directives, aces2 is compiled without it (`-Zp8 -zero -assume dummy_aliases -i8 -O2`), and MKL is linked sequential. Its only effect on the glue code was to make every local variable automatic.
- **Verification:**
  - Local (ifort 2024.0, icx 2024.0): audit 244 with no NEW entries; pyaces 60/60.
  - All 60 `got=` values are identical to the run before the change.
  - The .so's `NEEDED` libraries are the same before and after, and it has no OpenMP symbols either way.
  - ccsd (ifx 2023.2, icx, PBS 8124): audit 268 with no NEW entries, aces2 158/158, pyaces 60/60, all 60 `got=` values identical to the previous ccsd run; the T-05 checks give the same numbers as before.
  - icx reports 7 `-Wformat` warnings (long vs long long) in the f2py-generated C; the two types have the same size on x86-64 Linux.

### T-05. Remaining known defects: Getlstpy and Get1ehpy (2026-10-30)
- **Commits:** `dc9b4cd7`
- **What changed:**
  - `Get1ehpy` returned zeros for every molecule. `Aces_malloc` can return a negative `J0` (the heap lies below the anchor `Jcore`), which the routine took for a failed allocation, so it printed "Unable to allocate" and returned before reading IIII. It now tests `Jcore(1) = 0`, as `aces2/acescore/aces_malloc.c` says to. With symmetry the irrep blocks also went to wrong offsets (`Index = Index + Nelms*(K-1)`, and the triangle offsets were one too far); it now returns the full block-diagonal matrix in the SO basis, functions in `NUMBASIR` order. Unknown names are rejected instead of reading an unset label.
  - `Getlstpy`'s arguments now have documented meanings: `Left_index` is the irrep of the columns and `Right_index` the list number (`MOIO(irrep, list)`, as in ACES II's `getlst`); `Irrep` is unused and kept for existing callers. `Getlstpy` and `Putlstpy` check that the list exists, the column range and `Ndim`, and print a message and do nothing instead of overrunning the array. The new f2py function `Getlstdimpy(left, right)` returns a list's rows and columns (27 exposed functions).
  - Python: `list_shape(lst, irrep)`; `get_list` sizes its array by default and, with `put_list`, raises `KeyError`/`ValueError` on a bad request; `get_1e_ints(name)` wraps `Get1ehpy` as an `(nbas, nbas)` array.
- **Verification:**
  - Local (ifort 2024.0): H2O 6-31G* CCSD in C2v (NUMBASIR 9/3/5/1) and with `SYMMETRY=OFF`. In both, `CᵀSC = 1` with `SCFEVCA0` to 5×10⁻¹⁵. The (H, S) generalized eigenvalues agree between the two runs, and so does the one-electron energy 2 tr(DH) = −123.0176492438 (to 10⁻¹¹; 10.000 electrons). List 46 read irrep by irrep equals `Getallpy`, and the T2 sum of squares agrees between the runs. The error paths and a `put_list` round trip were also checked.
  - Audit 244 with no NEW entries; pyaces 60/60.
  - ccsd (ifx 2023.2, PBS 8123): pyaces rebuilt, audit 268 with no NEW entries, aces2 158/158, pyaces 60/60; the same checks give `CᵀSC = 1` to 1×10⁻¹⁴ and the same one-electron energy in C2v and C1 (to 10⁻¹¹).
- **Open:** `get1epy.F` (linked, not exposed, never called) is an old copy of Get1ehpy with the same defects. The checks above are a scratch script; T-17 should turn them into tests.

### D-2026-10-30b. Runpccd fixed and a pCCD test case added (2026-10-30; the Runpccd part of T-05)
- **Commits:** `11762bef`
- **What changed:**
  - `Runpccd` read ZMAT again with its own `Joda_`/`aces_init` although the worker calls `Init()` first ("job archive subsystem is already initialized"), and called `Ints_()` with no arguments. It now runs after `Init()` like `Runcc` and stops at `Vcc`, as xrunpccd's HF/KS branch and xaces2 do for single-point pCCD. `Vlambda` and `Pccd` were dropped: `Vlambda` stopped on "List (3,144) does not exist".
  - New aces2 fast case `pccd_h2o_sto3g` (H2O STO-3G, `CALC=PCCD`, HF reference; reference −74.988498185196 from xaces2). It is the first case the TSV routes to `Runpccd`.
  - Dropping the two calls changed the link: hcmult's `check_t2_` started winning for vcc, then libc4's (whose `check_t2.o` also defines `checksum_`, clashing with lcct's). Both are renamed in `tools/localize.txt` (21st instance), leaving trp's as in the classic links. The new `symoff_` common-block shadow is latent (its only callers, dens's `intov5`/`xint7`, are not in the .so) and is recorded in `common_shadow_baseline.txt`.
- **Verification:**
  - Local (ifort 2024.0): `pccd_h2o_sto3g` passes in aces2 and pyaces (difference 4×10⁻¹²), pyaces 60/60, audit 244 with no NEW entries.
  - ccsd (ifx 2023.2, PBS 8116): pyaces rebuilt, audit 268 with no NEW entries, aces2 158/158, pyaces 60/60.
- **Open:** orbital-optimized pCCD (`PROGRAM=PCCD`) remains out of reach for pyaces; it is xrunpccd's own loop.

### D-2026-10-30a. Suite classifier repaired and TSV regenerated (2026-10-30)
- **Commits:** `847b1aeb`
- **What changed:** `classify_suite.py --check` stopped with a ValueError on the bare-name `test_results` entries upstream added on 2026-10-19 (`pccd_oo_rfo_*`); the parser now reads the first field only, as aces2's runner does. `PROGRAM=PCCD` cases are excluded (xaces2 hands them to xrunpccd). The regenerated TSV covers all 157 aces2 cases (32 were missing) and adds eight H2/H2O CCSD cases to the pyaces suite. The manual (chapter 2, 9.3, 10.2) and TODO no longer say to edit the TSV by hand.
- **Verification:** local pyaces 59/59; ccsd (PBS 8114) pyaces 59/59.

### T-02. An ACES error terminates the Python interpreter (2026-10-23)
- **Commits:** `ba6c8646` (together with T-14)
- **What changed:** `pyaces.run()` runs the calculation in a subprocess (`pyaces_run_case.py`) and returns a `Result` on success, or a `CalculationError` (status, returncode, workdir, log_tail) on failure (`aces_exit`, crash, timeout). `pyaces_run_case.py` now honours `PYACES_EXT_DIR`.
- **Verification:** a ZMAT changed to `CALC=NOSUCHMETHOD`: both local and ccsd get a `CalculationError` (CRASH, exit 1) and the calling process keeps running. The normal case 026 gives −76.27254545743 (within 7×10⁻¹¹ of the reference).
- **Open:** functions used in-process (`pyaces.init()` and so on) still end the process on an ACES II error. That follows from how `aces_exit` works and will not change; the documentation says so.

### T-14. Python package and API layer (2026-10-23)
- **Commits:** `ba6c8646`
- **What changed:**
  - Added `pyproject.toml` and the `pyaces` package under `pyaces/python/`. The existing `aces2py` names are unchanged (still available through `pyaces.ext()`), with lower-case functions layered on top.
  - `drivers.py`: `init()`, `run_scf()`, `run_cc()` and so on. `records.py`: `record_length()`, `get_record()` (length found automatically, `KeyError` for a missing record), `put_record()`, character records. `lists.py`: list access with argument names that match what they actually mean. `runner.py`: `run()` (T-02). `moio.py`: the old `Python/moio_len.py`, moved.
  - `aces2py.so` is found in `pyaces/Main/build` or `$PYACES_EXT_DIR`.
- **Verification:**
  - In a venv, `pip install --no-build-isolation -e pyaces/python`, then import succeeds.
  - Case 026 in-process: `init → run_scf → run_hbar`, SCF −76.0462837086, CCSD −76.27254545743, `record_length("NOSUCHRC")` → None, `get_record` on a missing record → KeyError, real and character records read back what was written.
  - ccsd (PBS 7717): `run("cc", 026)` −76.27254545743; the failing ZMAT gives `CalculationError`.
- **Open:** the list functions (`get_list` and so on) were not tested (to be covered by T-17).

### T-13. Rename list moved into a data file (2026-10-23)
- **Commits:** `ba6c8646`
- **What changed:** `EXTRA_LOCALIZE_SYMBOLS` (60 pairs) and `EXTRA_LOCALIZE_MODULES` (21 modules) became `rename <module> <symbol>  # reason` and `extract <module>` lines in `tools/localize.txt`, and the roughly 290 lines of discovery-history comments in build.sh moved to that file too. build.sh (about 510 → 247 lines) and the audit tool read the same file. The pairless `extract libr2` was kept (re-packing the archive would change member order and could change the link result).
- **Verification:** the two lists read from the file equal the old strings. `nm` output of all 37 newly built patched archives is identical to before. Audit 296 (matches).

### T-06. f2py module no longer generated twice (2026-10-23)
- **Commits:** `ba6c8646`
- **What changed:** f2py is no longer given `Main/aces2.pyf` and builds the module from the sources alone; `aces2.pyf` was deleted. Signatures come only from the `Cf2py` directives in the sources.
- **Verification:** `aces2pymodule.c` built without the `.pyf` is byte-identical to before, and the f2py log shows the module generated once. The 26 exposed functions are unchanged. Local and ccsd: aces2 125/125, pyaces 51/51, audit 296, `--calls` 0.
- **Notes:** the unused COMMON initialisation wrappers (`f2pyinit*` in `aces2py-f2pywrappers.f`) are gone. Because the Python names were kept, the `sed` lower-casing (first argument of `F_FUNC`) stays. f2py `--lower` would remove it but would change the Python names.

### T-15. `Python/moio_len.py` fixed (2026-10-23)
- **Commits:** `fabd383a`
- **What changed:** the broken `"key" = value` dictionaries became lists of `(label, number)` pairs, `MO_DISTRIBUTIONS` (21) and `MO_LISTS` (93), with lookup functions `distribution_numbers()`, `list_numbers()` and `list_labels()`. The values were left as in the original.
- **Verification:** imports locally and on ccsd. Example: `list_numbers("T2(Ij,Ab):Ab,Ij")` → `[46]`.
- **Later change:** moved to `python/pyaces/moio.py` (`pyaces.moio`) in T-14.
- **Open:** duplicates in the original were not fixed but are listed in the module docstring: distribution "ia" appears as both 14 and 16, "HB(MI):MI" as 911 and 912 (912 is probably "HB(mi):mi"), and "HB(Mb,Ej):MbEj" overlaps 56–59. The values were not checked one by one against the ACES II sources. Lists 7–10 and 27–30 being shared by W and HB is expected, since HBAR is built on top of the integral lists.

### T-12. Duplicate header copies removed (2026-10-23)
- **Commits:** `fabd383a`
- **What changed:** deleted the nine `Main/*.com` files, so `init.F` and `aces2_main.F` read aces2's `include` and `acescore/include` headers like every other pyaces source.
- **Verification:**
  - The COMMON block sizes in the compiled `init.o` match a build against the aces2 headers (`nm -S`). `aces2_main.o` is identical before and after.
  - Local and ccsd: aces2 125/125, pyaces 51/51, audit 296, `--calls` 0.
- **Notes:** the old copies differed in layout, not just size. The `lists.com` copy declared `/lists/` as 0x61a80 bytes with `maxref=1`, against 0x64b540 bytes in the aces2 header, and `io_ptrs` was 0xa0 against 0xa50. `init.F` only includes the headers and uses none of the variables, so there was no actual damage. The manual's statement that "the sizes are the same, so it is harmless" was wrong and has been corrected.

### T-11. Legacy files cleaned up (2026-10-23)
- **Commits:** `fabd383a` (state before the deletion: tag `pyaces-legacy-20261023` = `4e53d532`)
- **What changed:** deleted 6,415 files: `Fxx/`, `include/`, `a2_pyf/include_no/`, `Main/Archive/`, `a2_pyf/Archive/`, `Main/Pilot_tests/`, `Exp/`, `rename.py`, the old `.f` copies (35 `a2_pyf/*.f`, `Main/init.f`, `Main/aces2_main.f`) and `suite_classification.tsv.before_*`. Also deleted, though not in TODO, the parts of the same old build: `Main/compile_acespy`, `Main/GNUmakefile*` (symbolic links into `Fxx`) and `a2_pyf/GNUmakefile*`. The pyaces directory went from about 47 MB to 2.2 MB (excluding build output).
- **Verification:** no script refers to the deleted paths (`git grep`). Build and test results are as for T-12.
- **Notes:** `README`, `frequently_asked_questions` and `LICENSE` were kept. Chapter 2 and appendix A of the manual were updated. The tag was pushed to both ccsd and GitHub.

### T-16. Missing test summary and classifier problems (2026-10-23)
- **Commits:** `95cc01a2`
- **What changed:**
  - The pyaces summary in `run_tests.sh` reads every `STATUS: n` line of the runner's Summary block: PASS → PASS, MISMATCH and FAIL_CLEAN → FAIL, everything else (CRASH, NO_RESULT, TIMEOUT …) → OTHER.
  - The rules that had been hand-edited into the TSV moved into `classify()`: `SCF_TYPE=KS` → KS/Runintgrt, `FOCK=AO` MBPT(2) → Rundirmp2, and CCSD(TQ), `BRUECKNER` and `HFSTABILITY=FOLLOW` excluded. Added `classify_suite.py --check` (exit 1 if the TSV differs from the rules).
  - Regenerated the TSV. The 51 runnable rows are unchanged; only three description strings of excluded rows and case 020's iuhf (0 → 1, because of REF=UHF) changed.
  - The runner's default work directory became `build_logs/pyaces_suite_run` in the repository, and on HiPerGator `run_tests.sh` points it at `/blue`.
- **Verification:**
  - Compared on fabricated logs: MISMATCH 2, TIMEOUT 1, CRASH 1 → new summary `TOTAL=4 FAIL=2 OTHER=2` (the old code gave `?` throughout). CRASH 3 with no PASS → `TOTAL=3 OTHER=3` (previously `?`).
  - `classify_suite.py --check`: matches locally and on ccsd (125 rows).
  - For the local and ccsd suite results, see T-03.
- **Notes:** a mistyped command during testing overwrote the local `build_logs/unified_test_pyaces.log`; the pyaces tests were rerun to restore it (51/51).

### T-07. Python version no longer pinned (2026-10-23)
- **Commits:** `95cc01a2`
- **What changed:** `build.sh` names the extension module from `sysconfig.get_config_var('EXT_SUFFIX')` (the hard-coded `cpython-312` is gone). The audit tool already searched for `aces2py*.so`, so it needed no change.
- **Verification:** on 3.12 the name (`aces2py.cpython-312-x86_64-linux-gnu.so`) and the results are unchanged (local and ccsd).
- **Open:** not tested with any other Python version. Only 3.12 is available locally, and ccsd's python/3.10, 3.11 and 3.6 have no numpy.

### T-04. Build stops when a rename fails (2026-10-23)
- **Commits:** `95cc01a2`
- **What changed:** before patching, every pair in `EXTRA_LOCALIZE_SYMBOLS` (including the automatically added ones) is checked. If the module is not in `MAIN_COLLISION_MODULES`/`EXTRA_LOCALIZE_MODULES`, or the archive has no `T <symbol>`, the build prints the list and stops. The `2>/dev/null || true` after `objcopy --redefine-sym` is gone too.
- **Verification:**
  - All 60 current pairs are valid (pre-check).
  - A build with deliberately added `vcc:nosuch_` and `notamod:finish_`: both pairs reported, stopped with rc=1.

### T-03. Check for calls bound to COMMON blocks (2026-10-23)
- **Commits:** `95cc01a2`
- **What changed:** added `collision_audit.py --calls`. If a `U` symbol of a pyaces Fortran object (`Main/build/*.o`, excluding the two C objects) is data (B/b/D/d) in the `.so`, it is reported and the tool exits 1. It runs in build step 5 (right after the import test), so a hit fails the build.
- **Verification:**
  - Objects built from `runhbar.F`/`buildhbar.F` as they were before f97a9759: two `hbar_` hits reported, rc=1. Current objects: 0, rc=0.
  - Local: pyaces build OK, aces2 125/125, pyaces 51/51, audit 296 (matches the baseline), `--calls` 0.
  - ccsd (PBS 7713/7714): the same.

### D-2026-10-23b. pyaces documentation written (2026-10-23)
- **Commits:** `86a51cda`, `3a123417`, `daecf899`, `259a4fda`
- **What changed:**
  - Wrote the developer manual (`docs/developer_manual.html`, `docs/pyaces_developer_manual.pdf`, 25 pages, English).
  - Wrote the improvement plan in Korean and English (`docs/pyaces_improvements_ko.pdf`, `docs/pyaces_improvements_en.pdf`).
  - Turned the improvement plan into [TODO.md](TODO.md) and started this record.
- **Verification:** PDFs generated and rendering checked; confirmed no Korean text was left in the English version.

### D-2026-10-23a. Three defects found while writing the manual, fixed (2026-10-23)
- **Commits:** `f97a9759`
- **What changed:**
  - `Call Hbar` → `Call Hbar_` in `Runhbar`/`Buildhbar`. `hbar_` is not a subroutine but lambda's `COMMON /HBAR/` (`B hbar_` in the .so), so the branch taken after SCF and CC had finished could jump into BSS.
  - `Integer Iuhf` → `Integer*8 Iuhf` in `run*.F`, removing the mismatch where f2py passed 4 bytes and the `-i8` Fortran read 8.
  - Added `Cf2py intent(out)` to `Getreclenpy` and `Cgetrecpy` so that the length and the string are returned to Python. Removed the debug output from `Cgetrecpy`.
- **Verification:**
  - Local: pyaces 51/51, audit 296 (matches the baseline). Case 026 run as `Init → Runscf → Runhbar`; CCSD energy within 7×10⁻¹¹ of the reference.
  - ccsd (PBS 7700/7701): pyaces 51/51, audit 296.
- **API change:** `Length = Getreclenpy(Name)`, `Dest = Cgetrecpy(Name, Length)`.
- **Notes:** calling `Runhbar` after `Runcc` takes the SCF branch and calls Vtran twice. The manual says so.

### D-2026-10-14b. Link result changing from build to build, fixed (2026-10-14)
- **Commits:** `eab3c4e6`
- **What changed:**
  - Sorted the source lists in the aces2 makefile with `$(sort …)` (GNU Make 4.2 does not sort wildcard results; 4.3 sorts them in locale order).
  - Added `export LC_ALL=C` to `pyaces/build.sh`.
  - Added `getdt1` (vcc), `fndmaxs` (vee) and `t2l2rng`/`r1l2y2c` (lcct), whose winner depended on link order, to the rename list. The baseline entry where lcct used vee's `r1l2y2c` went away, taking the baseline from 297 to 296.
- **Verification:** local and ccsd agree: aces2 125/125, pyaces 51/51, audit 296.

### D-2026-10-14a. ccsd server installation and oneAPI 2023.2 support (2026-10-14)
- **Commits:** `73944a6d`, `dbed9377`
- **What changed:**
  - Installed on ccsd (`/home/ycpark/program/ACES`). Updates go through `git push ccsd master`; builds and tests run only through PBS.
  - Moved the `#include` lines in `pyaces/Main/init.F` to column 1 (ifort 2023.2 rejects indented includes).
  - Added `-assume dummy_aliases` to the aces2 Intel build (ifx 2023.2 miscompiled vmol's `VGAMMA2` at `-O2`, making the SCF energy 0.2 Eh wrong).
- **Verification:** on ccsd, aces2 125/125, aces3 37/37, pyaces 51/51.
