#!/usr/bin/env python3
"""API tests for the in-process pyaces functions, one calculation per test.

run_api_tests.py runs each test in its own process (an ACES II error ends the
process, and one calculation per process is the rule anyway) inside a fresh
directory holding the test's ZMAT and GENBAS and ECPDATA links:

    python3 api_cases.py <test name>

prints API_TEST_RESULT: PASS, or a traceback and API_TEST_RESULT: FAIL.

The reference energies come from the classic xaces2 on the same inputs (oneAPI
2024.0, 2026-10-30), not from pyaces.
"""

import os
import sys
import traceback

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'python'))
import pyaces  # noqa: E402

_H2O = """O
H 1 R
H 1 R 2 A

R=0.96
A=104.5

"""

ZMATS = {
    'rhf_scf': 'H2O RHF SCF, STO-3G\n' + _H2O +
               '*ACES2(BASIS=STO-3G,CALC=SCF\nREF=RHF,MEM_SIZE=1gb,scf_conv=10)\n\n',
    'uhf_scf': 'H2O+ UHF SCF, STO-3G\n' + _H2O +
               '*ACES2(BASIS=STO-3G,CALC=SCF\nCHARGE=1,MULTIPLICITY=2\n'
               'REF=UHF,MEM_SIZE=1gb,scf_conv=10)\n\n',
    'ccsd': 'H2O CCSD, STO-3G\n' + _H2O +
            '*ACES2(BASIS=STO-3G,CALC=CCSD\nREF=RHF,MEM_SIZE=1gb,cc_conv=10,scf_conv=10)\n\n',
    # 6-31G*: 19 functions, so each integral file spans several 600-integral records.
    'scf_631gs': 'H2O RHF SCF, 6-31G*\n' + _H2O +
                 '*ACES2(BASIS=6-31G*,CALC=SCF\nREF=RHF,MEM_SIZE=1gb,scf_conv=10)\n\n',
    'scf_631gs_c1': 'H2O RHF SCF, 6-31G*, no symmetry\n' + _H2O +
                    '*ACES2(BASIS=6-31G*,CALC=SCF,SYMMETRY=OFF\n'
                    'REF=RHF,MEM_SIZE=1gb,scf_conv=10)\n\n',
    'ccsd_c1': 'H2O CCSD, STO-3G, no symmetry\n' + _H2O +
               '*ACES2(BASIS=STO-3G,CALC=CCSD,SYMMETRY=OFF\n'
               'REF=RHF,MEM_SIZE=1gb,cc_conv=10,scf_conv=10)\n\n',
    # SBKJC ECP (10 core electrons per Cl), D2h: needs ECPDATA in the work dir.
    'cl2_ecp': 'Cl2 SBKJC ECP CCSD\nCL\nCL 1 R\n\nR=2.0\n\n'
               '*ACES2\nCALC=CCSD,ECP=ON,SPHERICAL=OFF,BASIS=SPECIAL\n'
               'SCF_CONV=10,CC_CONV=10\n\n'
               'CL:SBKJC\nCL:SBKJC\n\nCL:SBKJC\nCL:SBKJC\n\n',
    # Gradients (T-28): a single point needs DERIV_LEV=1 and GRAD_CALC.
    'scf_grad': 'H2O RHF SCF gradient, STO-3G\n' + _H2O +
                '*ACES2(BASIS=STO-3G,CALC=SCF,DERIV_LEV=1\n'
                'GRAD_CALC=ANALYTICAL,REF=RHF,MEM_SIZE=1gb,scf_conv=10)\n\n',
    'ccsd_grad': 'H2O CCSD gradient, STO-3G\n' + _H2O +
                 '*ACES2(BASIS=STO-3G,CALC=CCSD,DERIV_LEV=1\n'
                 'GRAD_CALC=ANALYTICAL,REF=RHF,MEM_SIZE=1gb\n'
                 'cc_conv=10,scf_conv=10)\n\n',
    'scf_opt': 'H2O RHF SCF optimization, STO-3G\n' +
               _H2O.replace(' R\n', ' R*\n').replace(' R 2 A', ' R* 2 A*') +
               '*ACES2(BASIS=STO-3G,CALC=SCF\nREF=RHF,MEM_SIZE=1gb,scf_conv=10)\n\n',
}

# xaces2 on the ZMATS above.
E_SCF_RHF = -74.963319004820
E_SCF_UHF = -74.6567025644
E_CCSD = -75.013036960911
E_SCF_631GS = -76.0090093395   # the same with and without symmetry
E_ECP_SCF = -29.2791196399     # xaces2 2026-11-14
E_ECP_CCSD = -29.357525419132
TOL = 1e-8
# GRADIENT (computational order), xaces2 2026-11-28.
G_SCF = [0.0, 0.021069461385, -0.028992437748, 0.0, -0.021069461385,
         -0.028992437748, 0.0, 0.0, 0.057984875495]
G_CCSD = [0.0, 0.044560451783, -0.053722032804, 0.0, -0.044560451783,
          -0.053722032804, 0.0, 0.0, 0.107444065608]
E_SCF_OPT = -74.9659011425
G_SCF_OPT = [0.0, 1.3597724e-05, 3.313026e-06, 0.0, -1.3597724e-05,
             3.313026e-06, 0.0, 0.0, -6.626052e-06]


def check(cond, what):
    if not cond:
        raise AssertionError(what)


def expect_raise(exc, f, *args, **kwargs):
    try:
        f(*args, **kwargs)
    except exc:
        return
    raise AssertionError(f'{f.__name__}{args} did not raise {exc.__name__}')


def close(got, ref, what, tol=TOL):
    check(abs(got - ref) <= tol, f'{what}: got {got!r}, expected {ref!r} (tol {tol})')


def scalar(name, dtype=np.float64):
    return pyaces.get_record(name, dtype, 1)[0]


# --- records ---------------------------------------------------------------

def test_records():
    """Record length, double/integer/string round trips, missing records."""
    pyaces.init()
    ext = pyaces.ext()

    # Getreclenpy returns the length (before f97a9759 it returned nothing).
    # Joda's records: three atoms, nine coordinates.
    n = ext.Getreclenpy('COORD   ')
    check(isinstance(n, (int, np.integer)), f'Getreclenpy returned {n!r}, not an int')
    check(n == 9, f'COORD length {n}')
    check(pyaces.record_length('COORD') == 9, 'record_length(COORD)')
    check(int(scalar('NATOMS', np.int64)) == 3, 'NATOMS for H2O is 3')

    check(pyaces.record_length('NOSUCHRC') is None, 'missing record has a length')
    try:
        pyaces.get_record('NOSUCHRC')
        raise AssertionError('get_record of a missing record did not raise')
    except KeyError:
        pass

    d = np.array([1.5, -2.25, 3.0e-12, np.pi])
    pyaces.put_record('PYTESTD1', d)
    check(pyaces.record_length('PYTESTD1') == d.size, 'double record length')
    check(np.array_equal(pyaces.get_record('PYTESTD1'), d), 'double record round trip')

    i = np.array([7, -3, 2**40], dtype=np.int64)
    pyaces.put_record('PYTESTI1', i)
    check(np.array_equal(pyaces.get_record('PYTESTI1', np.int64), i), 'integer record round trip')

    # Cgetrecpy returns the string (before f97a9759 Dest was never handed back).
    s = b'pyaces API test 0123456789'
    pyaces.put_string_record('PYTESTC1', s)
    raw = ext.Cgetrecpy('PYTESTC1', len(s))
    check(raw is not None, 'Cgetrecpy returned None')
    check(bytes(raw)[:len(s)] == s, f'Cgetrecpy returned {bytes(raw)[:len(s)]!r}')
    check(pyaces.get_string_record('PYTESTC1', len(s)) == s, 'string record round trip')
    # Counted in 8-byte words, as aces2's putcrec does (it was 7 words, then
    # 4-byte ones, and only the first 8 characters were stored).
    check(pyaces.record_length('PYTESTC1') == 4, f"PYTESTC1 is {pyaces.record_length('PYTESTC1')} words")
    # nbytes defaults to the whole record (padded to 4 words); a missing
    # record, a request past the end and a record over the limit raise
    # instead of ending the process (T-19).
    # (f2py drops the padding after the string, so this is s itself.)
    check(pyaces.get_string_record('PYTESTC1') == s, 'string record, default nbytes')
    check(pyaces.get_string_record('PYTESTC1', 32) == s, 'string record, nbytes = whole record')
    expect_raise(KeyError, pyaces.get_string_record, 'NOSUCHRC', 8)
    expect_raise(ValueError, pyaces.get_string_record, 'PYTESTC1', 33)
    expect_raise(ValueError, pyaces.put_string_record, 'PYTESTC2',
                 b'x' * (pyaces.STRING_RECORD_MAX + 1))
    expect_raise(ValueError, pyaces.put_string_record, 'PYTESTC2', b'')
    # Longer than the 1024 characters Cgetrecpy used to be limited to.
    big = bytes(range(32, 127)) * 30
    pyaces.put_string_record('PYTESTC2', big)
    check(pyaces.get_string_record('PYTESTC2', len(big)) == big, 'long string record round trip')

    # Records survive closing and reopening JOBARC.
    pyaces.close_jobarc()
    pyaces.open_jobarc()
    check(np.array_equal(pyaces.get_record('PYTESTD1'), d), 'double record after reopen')


# --- drivers and the iuhf argument -------------------------------------------

def test_scf_rhf():
    pyaces.init()
    check(pyaces.reference_iuhf() == 0, 'RHF ZMAT: reference_iuhf() is not 0')
    expect_raise(ValueError, pyaces.run_scf, 1)            # disagrees with IFLAGS
    pyaces.run_scf()                                      # iuhf from IFLAGS
    close(scalar('TOTENERG'), E_SCF_RHF, 'RHF SCF energy')
    check(pyaces.record_length('HBAR') is None, 'HBAR record before Runhbar')
    # A character record written by aces2 (vscf's orbital irreps, 8 characters
    # per orbital). pyaces used to ask for twice its length and end the process.
    n = pyaces.record_length('EVCSYMAF')
    check(n == 7, f'EVCSYMAF is {n} words')
    labels = pyaces.get_string_record('EVCSYMAF', 8 * n).split()
    check(labels == [b'A1', b'A1', b'B2', b'A1', b'B1', b'A1', b'B2'], f'EVCSYMAF = {labels}')


def test_scf_uhf():
    """iuhf=1 must reach the Fortran side as 1 (it was a 4-byte int before f97a9759);
    run() without iuhf takes it from IFLAGS in the worker."""
    pyaces.init()
    check(pyaces.reference_iuhf() == 1, 'UHF ZMAT: reference_iuhf() is not 1')
    expect_raise(ValueError, pyaces.run_scf, 0)            # disagrees with IFLAGS
    expect_raise(ValueError, pyaces.run_scf, 2)
    pyaces.run_scf(1)
    close(scalar('TOTENERG'), E_SCF_UHF, 'UHF SCF energy')
    check(pyaces.record_length('SCFEVCB0') is not None, 'no beta orbitals: UHF was not run')
    r = pyaces.run('scf', ZMATS['uhf_scf'], os.path.realpath('GENBAS'),
                   workdir=os.path.abspath('run_auto'))
    close(r.value, E_SCF_UHF, 'UHF SCF energy through run() without iuhf')
    check('iuhf=1 from IFLAGS' in r.log, 'the worker did not take iuhf from IFLAGS')
    expect_raise(ValueError, pyaces.run, 'scf', ZMATS['uhf_scf'], 'GENBAS', iuhf=2)
    # The ZMAT-text guess skips comment lines (035.ccsd has "#REF=UHF").
    check(pyaces.iuhf_from_zmat('x\n#REF=UHF\n*ACES2(CALC=SCF)\n') == 0, 'comment read as REF')
    check(pyaces.iuhf_from_zmat('x\n*ACES2(REF=UHF)\n') == 1, 'REF=UHF missed')


# --- run() results ----------------------------------------------------------

def test_run_records():
    """run() returns whole records, read from the worker's result file."""
    pyaces.init()
    pyaces.run_scf()
    evl = pyaces.get_record('SCFEVLA0')
    iflags = pyaces.get_record('IFLAGS', np.int64)
    genbas = os.path.realpath('GENBAS')
    r = pyaces.run('scf', ZMATS['rhf_scf'], genbas,
                   records=['SCFEVLA0', ('IFLAGS', np.int64), ('NBASTOT', np.int64)])
    check(r.workdir is None, 'the temporary work directory was kept')
    close(r.value, E_SCF_RHF, 'RHF SCF energy through run()')
    check(r.value == r.records['TOTENERG'][0], 'value is not TOTENERG[0]')
    check(r.iuhf == 0, f'iuhf {r.iuhf}')
    check(sorted(r.records) == ['IFLAGS', 'NBASTOT', 'SCFEVLA0', 'TOTENERG'], f'{sorted(r.records)}')
    a = r.records['SCFEVLA0']
    check(a.dtype == np.float64 and a.shape == evl.shape, f'SCFEVLA0 {a.dtype} {a.shape}')
    check(np.allclose(a, evl, rtol=0, atol=1e-10), 'SCFEVLA0 differs from the in-process one')
    check(r.records['IFLAGS'].dtype == np.int64 and
          np.array_equal(r.records['IFLAGS'], iflags), 'IFLAGS differs')
    check(r.records['NBASTOT'][0] == 7, f'NBASTOT {r.records["NBASTOT"]}')
    # A record the run does not write: the worker says which, the run fails.
    try:
        pyaces.run('scf', ZMATS['rhf_scf'], genbas, records=['NOSUCHRC'],
                   workdir=os.path.abspath('run_missing'))
    except pyaces.CalculationError as e:
        check(e.status == 'RECORD_MISSING', f'status {e.status}')
        check("'NOSUCHRC'" in e.log_tail, 'the missing record is not named')
    else:
        raise AssertionError('a missing record did not raise')
    # Refused before anything runs.
    expect_raise(TypeError, pyaces.run, 'scf', 'x', genbas, records=[('IFLAGS', np.int32)])
    expect_raise(ValueError, pyaces.run, 'scf', 'x', genbas, records=['TOOLONGNAME'])
    expect_raise(ValueError, pyaces.run, 'scf', 'x', genbas, records=['TOTENERG'])


# --- Runhbar ---------------------------------------------------------------
# Runhbar takes one of three branches. "SCF done" (SCFEVCA0 exists) and "from
# scratch" are tested below. The "CC done" branch needs a CC_DONE record and
# no SCFEVCA0, and no ACES II program writes CC_DONE, so it cannot be reached
# through the API. Before f97a9759 both branches called the COMMON /HBAR/
# instead of the subroutine and crashed.

def _hbar_checks():
    close(scalar('TOTENERG'), E_CCSD, 'CCSD energy')
    # hbar writes the HBAR record when it has built the elements.
    check(pyaces.record_length('HBAR') is not None, 'no HBAR record: hbar did not finish')


def test_hbar_from_scratch():
    pyaces.init()
    pyaces.run_hbar(0)
    _hbar_checks()


def test_hbar_after_scf():
    pyaces.init()
    pyaces.run_scf(0)
    close(scalar('TOTENERG'), E_SCF_RHF, 'SCF energy before Runhbar')
    pyaces.run_hbar(0)
    _hbar_checks()


def test_stage_order():
    """drivers.py refuses a stage that would rerun part of the chain, before
    calling anything; the calculation carries on afterwards."""
    expect_raise(RuntimeError, pyaces.run_scf, 0)          # before init()
    expect_raise(RuntimeError, pyaces.open_jobarc)
    pyaces.init()
    expect_raise(RuntimeError, pyaces.init)
    expect_raise(RuntimeError, pyaces.run_ee, 0)
    pyaces.run_ints(0)
    check(os.path.exists('IIII'), 'no IIII after run_ints()')
    expect_raise(RuntimeError, pyaces.run_ints, 0)
    expect_raise(RuntimeError, pyaces.run_cc, 0)           # no SCF yet: Ints_ again
    expect_raise(RuntimeError, pyaces.run_pccd, 0)
    expect_raise(RuntimeError, pyaces.run_dirmp2, 0)
    check(pyaces.record_length('SCFEVCA0') is None, 'a refused stage ran')
    pyaces.run_scf(0)                                     # IIII exists: Vscf only
    close(scalar('TOTENERG'), E_SCF_RHF, 'SCF energy after run_ints()')
    expect_raise(RuntimeError, pyaces.run_scf, 0)
    pyaces.close_jobarc()
    expect_raise(RuntimeError, pyaces.close_jobarc)
    expect_raise(RuntimeError, pyaces.run_cc, 0)           # JOBARC closed
    pyaces.open_jobarc()
    expect_raise(RuntimeError, pyaces.open_jobarc)
    pyaces.run_cc(0)
    close(scalar('TOTENERG'), E_CCSD, 'CCSD energy after run_scf()')
    expect_raise(RuntimeError, pyaces.run_cc, 0)
    expect_raise(RuntimeError, pyaces.run_hbar, 0)         # would redo Vtran/Vcc
    check(pyaces.record_length('HBAR') is None, 'run_hbar() ran after run_cc()')
    close(scalar('TOTENERG'), E_CCSD, 'CCSD energy after the refused stages')


# --- MO lists --------------------------------------------------------------

def test_lists():
    """list_shape, get_list column by column vs get_all_irreps, errors, put_list."""
    pyaces.init()
    pyaces.run_cc(0)
    close(scalar('TOTENERG'), E_CCSD, 'CCSD energy')
    nirrep = int(scalar('NIRREP', np.int64))
    check(nirrep == 4, f'C2v expected, NIRREP={nirrep}')

    lst = 46   # T2(Ij,Ab)
    parts = []
    for irr in range(1, nirrep + 1):
        shape = pyaces.list_shape(lst, irr)
        if shape is None:
            continue
        nr, nc = shape
        a = pyaces.get_list(lst, irr, 1, nc)
        check(a.size == nr * nc, 'get_list size')
        if nc > 1:
            check(np.array_equal(pyaces.get_list(lst, irr, 2, 1), a[nr:2 * nr]),
                  f'column 2 of irrep {irr}')
        parts.append(a)
    whole = np.concatenate(parts)
    check(np.array_equal(whole, pyaces.get_all_irreps(lst, 1, whole.size)),
          'irrep-by-irrep get_list differs from get_all_irreps')
    check(np.abs(whole).max() > 1e-3, 'T2 amplitudes are all zero')

    # get_all_irreps sizes itself (T-18); a short size, a missing list or a
    # symmetry out of range raise, and Getallpy leaves a short array alone
    # (getall used to run past its end).
    check(pyaces.all_irreps_length(lst, 1) == whole.size, 'all_irreps_length')
    check(np.array_equal(pyaces.get_all_irreps(lst, 1), whole), 'get_all_irreps, default size')
    padded = pyaces.get_all_irreps(lst, 1, whole.size + 3)
    check(np.array_equal(padded[:whole.size], whole) and not padded[whole.size:].any(),
          'get_all_irreps with a larger size')
    expect_raise(ValueError, pyaces.get_all_irreps, lst, 1, whole.size - 1)
    expect_raise(KeyError, pyaces.get_all_irreps, 499, 1)
    expect_raise(KeyError, pyaces.get_all_irreps, lst, nirrep + 1)
    check(pyaces.all_irreps_length(lst, 0) is None, 'symmetry 0 has a length')
    buf = np.full(whole.size - 1, 7.0)
    pyaces.ext().Getallpy(buf, 1, lst)
    check((buf == 7.0).all(), 'Getallpy wrote into a too-short array')
    expect_raise(ValueError, pyaces.put_all_irreps, whole[:-1], lst, 1)
    pyaces.put_all_irreps(2 * whole, lst, 1)
    check(np.array_equal(pyaces.get_all_irreps(lst, 1), 2 * whole), 'put_all_irreps did not write')
    pyaces.put_all_irreps(whole, lst, 1)
    check(np.array_equal(pyaces.get_all_irreps(lst, 1), whole), 'put_all_irreps did not restore')

    check(pyaces.list_shape(lst, 9) is None, 'irrep 9 exists')
    nr, nc = pyaces.list_shape(lst, 1)
    for args in ((lst, 1, nc, 2), (lst, 1, 0, 1)):
        try:
            pyaces.get_list(*args)
            raise AssertionError(f'get_list{args} did not raise')
        except ValueError:
            pass
    try:
        pyaces.get_list(lst, 1, 1, 1, size=nr - 1)
        raise AssertionError('get_list with a short size did not raise')
    except ValueError:
        pass
    try:
        pyaces.get_list(lst, 9, 1, 1)
        raise AssertionError('get_list of a missing list did not raise')
    except KeyError:
        pass
    buf = np.full(nr - 1, 7.0)
    pyaces.ext().Getlstpy(1, 1, 0, 1, lst, buf, buf.size)
    check((buf == 7.0).all(), 'Getlstpy wrote into a too-short array')

    a = pyaces.get_list(lst, 1, 1, 1)
    pyaces.put_list(2 * a, lst, 1, 1, 1)
    check(np.array_equal(pyaces.get_list(lst, 1, 1, 1), 2 * a), 'put_list did not write')
    pyaces.put_list(a, lst, 1, 1, 1)
    check(np.array_equal(pyaces.get_list(lst, 1, 1, 1), a), 'put_list did not restore')


# --- one-electron integrals ------------------------------------------------

def _one_electron(expect_nirrep):
    pyaces.init()
    pyaces.run_scf(0)
    nirrep = int(scalar('NIRREP', np.int64))
    check(nirrep == expect_nirrep, f'NIRREP={nirrep}')
    n = int(scalar('NBASTOT', np.int64))
    S = pyaces.get_1e_ints('overlap')
    T = pyaces.get_1e_ints('kinetic')
    H = pyaces.get_1e_ints('oneh')
    for M, name in ((S, 'S'), (T, 'T'), (H, 'H')):
        check(M.shape == (n, n), f'{name} shape')
        check(np.array_equal(M, M.T), f'{name} not symmetric')
    nbfirr = pyaces.get_record('NUMBASIR', np.int64, nirrep)
    off = np.concatenate(([0], np.cumsum(nbfirr)))
    inside = np.zeros((n, n), bool)
    for k in range(nirrep):
        inside[off[k]:off[k + 1], off[k]:off[k + 1]] = True
    check(not S[~inside].any() and not H[~inside].any(), 'nonzero outside the irrep blocks')
    check(np.all(np.linalg.eigvalsh(T) > 0), 'kinetic matrix not positive definite')

    # The SCF eigenvectors are in the same basis: C^T S C = 1.
    C = pyaces.get_record('SCFEVCA0').reshape(n, n, order='F')
    check(np.abs(C.T @ S @ C - np.eye(n)).max() < 1e-12, 'C^T S C is not 1')

    # RHF: E(SCF) = sum over occupied (h_ii + e_i) + E_nuc, against xaces2's E(SCF).
    e = pyaces.get_record('SCFEVLA0', length=n)
    occ = np.argsort(e)[:5]
    hmo = np.einsum('pi,pq,qi->i', C[:, occ], H, C[:, occ])
    close(hmo.sum() + e[occ].sum() + scalar('NUCREP'), E_SCF_RHF,
          'E(SCF) rebuilt from Get1ehpy oneh')


def _two_electron(expect_nirrep, e_ref=E_SCF_RHF):
    """(pq|rs) from Get2ehpy: permutational symmetry, and with get_1e_ints the
    RHF energy E = 2 tr(DH) + 2 (pq|rs) D_pq D_rs - (pr|qs) D_pq D_rs + E_nuc."""
    pyaces.init()
    pyaces.run_scf(0)
    nirrep = int(scalar('NIRREP', np.int64))
    check(nirrep == expect_nirrep, f'NIRREP={nirrep}')
    n = int(scalar('NBASTOT', np.int64))
    G = pyaces.get_2e_ints()
    check(G.shape == (n, n, n, n), 'G shape')
    for perm in ((1, 0, 2, 3), (0, 1, 3, 2), (2, 3, 0, 1)):
        check(np.array_equal(G, G.transpose(perm)), f'G not symmetric under {perm}')
    check(np.all(np.einsum('pqpq->pq', G) >= 0), '(pq|pq) negative')

    H = pyaces.get_1e_ints('oneh')
    C = pyaces.get_record('SCFEVCA0').reshape(n, n, order='F')
    e = pyaces.get_record('SCFEVLA0', length=n)
    occ = np.argsort(e)[:5]
    D = C[:, occ] @ C[:, occ].T
    J = np.einsum('pqrs,rs->pq', G, D)
    K = np.einsum('prqs,rs->pq', G, D)
    close(2 * np.sum(D * H) + np.sum(D * (2 * J - K)) + scalar('NUCREP'), e_ref,
          'E(SCF) rebuilt from Get1ehpy and Get2ehpy')
    # The Fock matrix built from them is diagonal in the MO basis.
    F = H + 2 * J - K
    check(np.abs(C.T @ F @ C - np.diag(e)).max() < 1e-7, 'C^T F C is not diagonal')

    # A wrong name or dimension leaves the array alone.
    buf = np.full(n**4, 7.0)
    pyaces.ext().Get2ehpy('nosuch', buf, n)
    check((buf == 7.0).all(), 'Get2ehpy wrote for an unknown name')
    small = np.full((n - 1)**4, 7.0)
    pyaces.ext().Get2ehpy('2elints', small, n - 1)
    check((small == 7.0).all(), 'Get2ehpy wrote with a wrong Ndim')
    expect_raise(MemoryError, pyaces.get_2e_ints, 1e-9)


def test_two_electron_c2v():
    _two_electron(4)


def test_two_electron_c1():
    _two_electron(1)


def test_two_electron_631gs_c2v():
    _two_electron(4, E_SCF_631GS)


def test_two_electron_631gs_c1():
    _two_electron(1, E_SCF_631GS)


def test_one_electron_c2v():
    """Block-diagonal SO matrices; STO-3G H2O has an empty irrep (A2)."""
    _one_electron(4)


def test_one_electron_c1():
    _one_electron(1)


# --- gradients (T-28) ------------------------------------------------------

def _grads(e_ref, g_ref):
    pyaces.init()
    pyaces.run_grads()
    close(scalar('TOTENERG'), e_ref, 'energy')
    g = pyaces.get_record('GRADIENT')
    check(g.shape == (9,), f'GRADIENT shape {g.shape}')
    for i, (a, b) in enumerate(zip(g, g_ref)):
        close(a, b, f'GRADIENT[{i}]')
    expect_raise(RuntimeError, pyaces.run_scf, 0)          # SCF already ran
    expect_raise(RuntimeError, pyaces.run_grads, 0)


def test_grads_scf():
    _grads(E_SCF_RHF, G_SCF)


def test_grads_ccsd():
    _grads(E_CCSD, G_CCSD)


def test_run_opt():
    """A geometry optimization through run(): one process per cycle."""
    r = pyaces.run('opt', ZMATS['scf_opt'], os.path.realpath('GENBAS'),
                   records=['GRADIENT'])
    close(r.value, E_SCF_OPT, 'optimized SCF energy')
    check('optimization converged' in r.log, 'no convergence line in the log')
    for i, (a, b) in enumerate(zip(r.records['GRADIENT'], G_SCF_OPT)):
        close(a, b, f'GRADIENT[{i}] at the last cycle')


# --- table -----------------------------------------------------------------

# name -> (ZMAT, function)
# --- ECP ------------------------------------------------------------------------

def test_ecp_scf():
    # In process: ecplib's ECP_MAIN used to get joda's SYMEQV in the one .so,
    # so ECP1INTS covered only one of the two Cl atoms and vscf stopped.
    pyaces.init()
    pyaces.run_scf(0)
    close(scalar('TOTENERG'), E_ECP_SCF, 'ECP SCF energy')
    check(pyaces.record_length('ECP1INTS') == 136, 'ECP1INTS is not 16*17/2 long')


def test_ecp_run():
    genbas = os.path.realpath('GENBAS')
    zmat = ZMATS['cl2_ecp']
    r = pyaces.run('cc', zmat, genbas, workdir=os.path.abspath('run_cc'))
    close(r.value, E_ECP_CCSD, 'ECP CCSD energy through run()')
    expect_raise(FileNotFoundError, pyaces.run, 'scf', zmat, genbas,
                 ecpdata=os.path.abspath('no_such_ECPDATA'))
    # A GENBAS with no ECPDATA beside it: nothing is linked and vmol stops.
    os.makedirs('bare')
    os.symlink(genbas, os.path.join('bare', 'GENBAS'))
    expect_raise(pyaces.CalculationError, pyaces.run, 'scf', zmat,
                 os.path.abspath(os.path.join('bare', 'GENBAS')),
                 workdir=os.path.abspath('run_bare'))
    # (vmol's open leaves an empty ECPDATA file behind; it must not be a link.)
    check(not os.path.islink(os.path.join('run_bare', 'ECPDATA')), 'ECPDATA linked without one')


TESTS = {
    'records': ('rhf_scf', test_records),
    'scf_rhf': ('rhf_scf', test_scf_rhf),
    'scf_uhf': ('uhf_scf', test_scf_uhf),
    'run_records': ('rhf_scf', test_run_records),
    'hbar_from_scratch': ('ccsd', test_hbar_from_scratch),
    'hbar_after_scf': ('ccsd', test_hbar_after_scf),
    'lists': ('ccsd', test_lists),
    'stage_order': ('ccsd', test_stage_order),
    'one_electron_c2v': ('ccsd', test_one_electron_c2v),
    'one_electron_c1': ('ccsd_c1', test_one_electron_c1),
    'two_electron_c2v': ('ccsd', test_two_electron_c2v),
    'two_electron_c1': ('ccsd_c1', test_two_electron_c1),
    'two_electron_631gs_c2v': ('scf_631gs', test_two_electron_631gs_c2v),
    'two_electron_631gs_c1': ('scf_631gs_c1', test_two_electron_631gs_c1),
    'ecp_scf': ('cl2_ecp', test_ecp_scf),
    'ecp_run': ('cl2_ecp', test_ecp_run),
    'grads_scf': ('scf_grad', test_grads_scf),
    'grads_ccsd': ('ccsd_grad', test_grads_ccsd),
    'run_opt': ('scf_opt', test_run_opt),
}


if __name__ == '__main__':
    name = sys.argv[1]
    try:
        TESTS[name][1]()
    except Exception:
        traceback.print_exc()
        sys.stdout.flush()
        print('API_TEST_RESULT: FAIL', flush=True)
        sys.exit(1)
    print('API_TEST_RESULT: PASS', flush=True)
