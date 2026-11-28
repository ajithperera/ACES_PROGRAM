#!/usr/bin/env python3
"""Unit tests for the pyaces Python code that needs no aces2py build.

    python3 unit_tests.py [-v] [TestCase[.test] ...]

They cover what can be checked without the .so: iuhf_from_zmat, the moio
tables, run()'s argument checks, its work-directory set-up and its reading of
the worker's result (against a stand-in worker), the driver checks made
before anything is called, and the routing of SCRIPT cases (classify_suite's
CHAIN rule and script_bin/xaces2's refusal of a job pyaces does not run). Every test fails if aces2py gets imported. Only
the standard library and numpy are used (ccsd has no pytest).

run_tests.sh runs this before run_api_tests.py. The last lines are the same
"=== Summary ===" block as run_api_tests.py prints (PASS/FAIL counts).
"""

import os
import shutil
import sys
import tempfile
import textwrap
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'python'))
import pyaces  # noqa: E402
from pyaces import runner, drivers, moio  # noqa: E402
from pyaces._ext import recname  # noqa: E402

PYACES_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, PYACES_DIR)
import classify_suite  # noqa: E402


class NoExtension(unittest.TestCase):
    """Base class: the test must not import aces2py."""

    def tearDown(self):
        self.assertNotIn('aces2py', sys.modules, 'the test imported aces2py')


# --- iuhf_from_zmat ------------------------------------------------------------

class IuhfFromZmat(NoExtension):
    def test_default_is_rhf(self):
        self.assertEqual(pyaces.iuhf_from_zmat('H2O\nO\n\n*ACES2\nCALC=SCF\n'), 0)

    def test_ref_keywords(self):
        for kw, iuhf in (('REF=UHF', 1), ('REFERENCE=ROHF', 1), ('REF=RHF', 0),
                         ('ref = uhf', 1), ('CALC=CCSD,REF=UHF,BASIS=PVDZ', 1)):
            self.assertEqual(pyaces.iuhf_from_zmat(f'x\n*ACES2({kw})\n'), iuhf, kw)

    def test_qrhf(self):
        self.assertEqual(pyaces.iuhf_from_zmat('x\n*ACES2(QRHF_GENERAL=1)\n'), 1)
        self.assertEqual(pyaces.iuhf_from_zmat('x\n*ACES2(QRHF_GENERAL=1,MAKERHF=ON)\n'), 0)

    def test_comment_lines(self):
        # 035.ccsd has a commented-out "#REF=UHF".
        self.assertEqual(pyaces.iuhf_from_zmat('x\n#REF=UHF\n*ACES2(CALC=SCF)\n'), 0)
        self.assertEqual(pyaces.iuhf_from_zmat('x\n  # REF=UHF\n'), 0)


# --- moio ----------------------------------------------------------------------

class Moio(NoExtension):
    def test_lookups(self):
        self.assertEqual(moio.distribution_numbers('A<B'), [1])
        self.assertEqual(moio.list_numbers('T2(Ij,Ab):Ab,Ij'), [46])
        self.assertEqual(moio.distribution_numbers('no such'), [])
        self.assertEqual(moio.list_labels(999999), [])

    def test_repeats_kept(self):
        # The documented repeats are kept, not collapsed into a dict.
        self.assertEqual(moio.distribution_numbers('ia'), [14, 16])
        self.assertEqual(moio.list_numbers('HB(MI):MI'), [911, 912])
        self.assertIn('W<IJ||KA>:I<J,KA', moio.list_labels(7))
        self.assertIn('HB(IJ,KA):I<J,KA', moio.list_labels(7))

    def test_table_shape(self):
        for table in (moio.MO_DISTRIBUTIONS, moio.MO_LISTS):
            for label, number in table:
                self.assertIsInstance(label, str)
                self.assertIsInstance(number, int)
                self.assertGreater(number, 0)


# --- record names and the driver checks ----------------------------------------

class RecordNames(NoExtension):
    def test_recname(self):
        self.assertEqual(recname('IFLAGS'), 'IFLAGS  ')
        self.assertEqual(recname('TOTENERG'), 'TOTENERG')
        with self.assertRaises(ValueError):
            recname('TOOLONGNAME')


class DriverChecks(NoExtension):
    """The order checks run before aces2py is touched."""

    def setUp(self):
        self.saved = dict(drivers._state, done=set(drivers._state['done']))
        drivers._state.update(init=False, ee=False, jobarc_open=False, done=set())

    def tearDown(self):
        drivers._state.clear()
        drivers._state.update(self.saved)
        super().tearDown()

    def test_stage_before_init(self):
        for f in (pyaces.run_ints, pyaces.run_scf, pyaces.run_cc, pyaces.run_hbar,
                  pyaces.run_props, pyaces.run_pccd, pyaces.run_dirmp2, pyaces.run_intgrt):
            with self.assertRaisesRegex(RuntimeError, 'before init'):
                f()

    def test_after_run_ee(self):
        drivers._state['ee'] = True
        with self.assertRaisesRegex(RuntimeError, 'after run_ee'):
            pyaces.run_scf()
        with self.assertRaises(RuntimeError):
            pyaces.init()
        with self.assertRaises(RuntimeError):
            pyaces.run_ee()

    def test_jobarc_closed(self):
        drivers._state['init'] = True
        with self.assertRaisesRegex(RuntimeError, 'JOBARC is closed'):
            pyaces.run_scf()
        with self.assertRaisesRegex(RuntimeError, 'not open'):
            pyaces.close_jobarc()

    def test_open_jobarc(self):
        with self.assertRaisesRegex(RuntimeError, 'before init'):
            pyaces.open_jobarc()
        drivers._state.update(init=True, jobarc_open=True)
        with self.assertRaisesRegex(RuntimeError, 'already open'):
            pyaces.open_jobarc()

    def test_run_ee_bad_iuhf(self):
        with self.assertRaises(ValueError):
            pyaces.run_ee(2)
        self.assertFalse(drivers._state['ee'])

    def test_parts_without_records(self):
        # The branches that do not read JOBARC.
        self.assertEqual(drivers._parts('ints'), {'ints'})
        self.assertEqual(drivers._parts('pccd'), {'ints', 'scf', 'cc'})
        self.assertEqual(drivers._parts('props'), {'props'})
        with self.assertRaises(ValueError):
            drivers._parts('nonsense')


# --- run() -----------------------------------------------------------------------

# A stand-in for pyaces_run_case.py: it takes the same arguments and does what
# $FAKE_MODE says, so run()'s handling of each outcome can be checked.
FAKE_WORKER = textwrap.dedent('''\
    import json, os, sys, time
    import numpy as np
    workdir, entry, iuhf, record = sys.argv[1:5]
    extra = json.loads(sys.argv[5]) if len(sys.argv) > 5 else []
    os.chdir(workdir)
    mode = os.environ['FAKE_MODE']
    with open('args.json', 'w') as f:
        json.dump(sys.argv[1:], f)
    print('PYACES_CASE: fake worker, mode', mode)
    if mode == 'success':
        arrays = {'_iuhf': np.array([0 if iuhf == 'auto' else int(iuhf)])}
        arrays[record] = np.array([-1.25, 2.5])
        for name, kind in extra:
            arrays[name] = (np.arange(3, dtype=np.int64) if kind == 'i'
                            else np.linspace(0.0, 1.0, 4))
        np.savez('pyaces_result.npz', **arrays)
        print('PYACES_CASE_VALUE: np.float64(-1.25)')
        print('PYACES_CASE_RESULT: SUCCESS -1.2500000000')
    elif mode == 'no_file':
        print('PYACES_CASE_RESULT: SUCCESS -1.2500000000')
    elif mode == 'tagged':
        print('PYACES_CASE_RESULT: RUNCC_FAILED')
        sys.exit(1)
    elif mode == 'crash':
        os.abort()
    elif mode == 'aces_exit':
        print(' @ACES_EXIT: An ACES error has occurred.')
        sys.exit(1)
    elif mode == 'sleep':
        time.sleep(30)
''')


class Run(NoExtension):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix='pyaces-unit-')
        cls.worker = os.path.join(cls.tmp, 'fake_worker.py')
        with open(cls.worker, 'w') as f:
            f.write(FAKE_WORKER)
        # A basis directory with GENBAS and ECPDATA, and one with GENBAS only.
        cls.genbas = cls._library('with_ecp', ('GENBAS', 'ECPDATA'))
        cls.bare_genbas = cls._library('bare', ('GENBAS',))

    @classmethod
    def _library(cls, name, files):
        d = os.path.join(cls.tmp, name)
        os.makedirs(d)
        for f in files:
            with open(os.path.join(d, f), 'w') as fh:
                fh.write(f + '\n')
        return os.path.join(d, 'GENBAS')

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def setUp(self):
        self.saved_worker = runner._WORKER
        runner._WORKER = self.worker
        self.saved_mode = os.environ.get('FAKE_MODE')

    def tearDown(self):
        runner._WORKER = self.saved_worker
        if self.saved_mode is None:
            os.environ.pop('FAKE_MODE', None)
        else:
            os.environ['FAKE_MODE'] = self.saved_mode
        super().tearDown()

    def workdir(self, name):
        return os.path.join(self.tmp, 'runs', name)

    def run_fake(self, mode, name, **kwargs):
        os.environ['FAKE_MODE'] = mode
        kwargs.setdefault('workdir', self.workdir(name))
        return pyaces.run('scf', 'ZMAT TEXT\n', self.genbas, **kwargs)

    # argument checks, before anything starts

    def test_bad_arguments(self):
        os.environ['FAKE_MODE'] = 'success'
        bad = [
            (ValueError, dict(method='nonsense')),
            (ValueError, dict(iuhf=2)),
            (TypeError, dict(records=[('IFLAGS', np.int32)])),
            (ValueError, dict(records=['TOOLONGNAME'])),
            (ValueError, dict(records=[''])),
            (ValueError, dict(records=['TOTENERG'])),             # the main record again
            (ValueError, dict(records=['SCFEVLA0', 'SCFEVLA0'])),
            (ValueError, dict(record='TOOLONGNAME')),
            (FileNotFoundError, dict(ecpdata=os.path.join(self.tmp, 'missing'))),
        ]
        for i, (exc, kw) in enumerate(bad):
            method = kw.pop('method', 'scf')
            wd = self.workdir(f'bad{i}')
            with self.assertRaises(exc, msg=str(kw)):
                pyaces.run(method, 'ZMAT TEXT\n', self.genbas, workdir=wd, **kw)
            self.assertFalse(os.path.exists(wd), f'{kw}: the work directory was made')

    # success

    def test_success(self):
        r = self.run_fake('success', 'ok',
                          records=['SCFEVLA0', ('IFLAGS', np.int64), ('NBASTOT', 'int64')])
        self.assertEqual(r.value, -1.25)
        self.assertEqual(r.record, 'TOTENERG')
        self.assertEqual(r.iuhf, 0)
        self.assertEqual(sorted(r.records), ['IFLAGS', 'NBASTOT', 'SCFEVLA0', 'TOTENERG'])
        np.testing.assert_array_equal(r.records['TOTENERG'], [-1.25, 2.5])
        self.assertEqual(r.records['IFLAGS'].dtype, np.int64)
        self.assertEqual(r.records['SCFEVLA0'].dtype, np.float64)
        self.assertIn('fake worker', r.log)
        self.assertEqual(r.workdir, self.workdir('ok'))          # a named workdir stays

    def test_worker_arguments(self):
        import json
        self.run_fake('success', 'args', iuhf=1, records=[('IFLAGS', np.int64), 'SCFEVLA0'])
        with open(os.path.join(self.workdir('args'), 'args.json')) as f:
            args = json.load(f)
        self.assertEqual(args[1:4], ['Runscf', '1', 'TOTENERG'])
        self.assertEqual(json.loads(args[4]), [['IFLAGS', 'i'], ['SCFEVLA0', 'f']])
        self.run_fake('success', 'auto')
        with open(os.path.join(self.workdir('auto'), 'args.json')) as f:
            self.assertEqual(json.load(f)[2], 'auto')

    def test_work_directory(self):
        wd = self.workdir('files')
        self.run_fake('success', 'files')
        with open(os.path.join(wd, 'ZMAT')) as f:
            self.assertEqual(f.read(), 'ZMAT TEXT\n')
        self.assertEqual(os.readlink(os.path.join(wd, 'GENBAS')), self.genbas)
        self.assertEqual(os.readlink(os.path.join(wd, 'ECPDATA')),
                         os.path.join(os.path.dirname(self.genbas), 'ECPDATA'))
        # No ECPDATA beside GENBAS: nothing is linked.
        os.environ['FAKE_MODE'] = 'success'
        wd = self.workdir('bare')
        pyaces.run('scf', 'ZMAT TEXT\n', self.bare_genbas, workdir=wd)
        self.assertFalse(os.path.lexists(os.path.join(wd, 'ECPDATA')))
        # A ZMAT given as a path is read.
        path = os.path.join(self.tmp, 'zmat_file')
        with open(path, 'w') as f:
            f.write('FROM A FILE\n')
        wd = self.workdir('path')
        pyaces.run('scf', path, self.genbas, workdir=wd)
        with open(os.path.join(wd, 'ZMAT')) as f:
            self.assertEqual(f.read(), 'FROM A FILE\n')

    def test_temporary_directory(self):
        os.environ['FAKE_MODE'] = 'success'
        r = pyaces.run('scf', 'ZMAT TEXT\n', self.genbas)
        self.assertIsNone(r.workdir)
        r = pyaces.run('scf', 'ZMAT TEXT\n', self.genbas, keep=True)
        self.assertTrue(os.path.isfile(os.path.join(r.workdir, 'pyaces_result.npz')))
        shutil.rmtree(r.workdir)

    # failures

    def _fails(self, mode, name, status, rc, **kwargs):
        with self.assertRaises(pyaces.CalculationError) as cm:
            self.run_fake(mode, name, **kwargs)
        e = cm.exception
        self.assertEqual(e.status, status)
        self.assertEqual(e.returncode, rc)
        self.assertEqual(e.workdir, kwargs.get('workdir', self.workdir(name)))
        return e

    def test_tagged_failure(self):
        e = self._fails('tagged', 'tagged', 'RUNCC_FAILED', 1)
        self.assertIn('RUNCC_FAILED', e.log_tail)

    def test_success_without_file(self):
        self._fails('no_file', 'nofile', 'NO_RESULT_FILE', 0)

    def test_crash(self):
        e = self._fails('crash', 'crash', 'CRASH', -6)              # os.abort(): SIGABRT
        self.assertIn('fake worker', e.log_tail)

    def test_aces_error(self):
        # aces_exit ends the worker without a tag: a positive exit, not a crash
        e = self._fails('aces_exit', 'aces_exit', 'ACES_ERROR', 1)
        self.assertIn('@ACES_EXIT', e.log_tail)

    def test_timeout(self):
        self._fails('sleep', 'timeout', 'TIMEOUT', None, timeout=1)

    def test_failed_temporary_directory_kept(self):
        os.environ['FAKE_MODE'] = 'tagged'
        with self.assertRaises(pyaces.CalculationError) as cm:
            pyaces.run('scf', 'ZMAT TEXT\n', self.genbas)
        self.assertTrue(os.path.isdir(cm.exception.workdir))
        shutil.rmtree(cm.exception.workdir)


# --- SCRIPT cases: CHAIN routing and script_bin/xaces2 --------------------------

SCF_ZMAT = 'H2O\nO\nH 1 R\nH 1 R 2 A\n\nR=0.96\nA=104.5\n\n*ACES2(BASIS=STO-3G,CALC=SCF)\n'


def job(zmat, run='xaces2 || exit 1'):
    return f'cat <<. >ZMAT\n{zmat}.\n{run}\n'


class ClassifyScript(NoExtension):
    def route(self, text):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'SCRIPT')
            with open(path, 'w') as f:
                f.write(text)
            return classify_suite.classify_script('case', path)

    def test_chain(self):
        cat, reason, entry = self.route(
            'ln -s $GENBAS . || exit 1\n' + job(SCF_ZMAT) + 'mv NEWMOS $USERDIR/x\n'
            + job(SCF_ZMAT.replace('CALC=SCF', 'CALC=CCSD')))
        self.assertEqual((cat, entry), ('CHAIN', 'Script'))
        self.assertIn('2 xaces2 job(s) (Runscf, Runcc)', reason)

    def test_comments_and_zmat_text_do_not_count(self):
        title = SCF_ZMAT.replace('H2O', 'H2O, the xjoda input of xvmol')
        cat, _, _ = self.route('# xjoda and xa2proc are not run\n' + job(title))
        self.assertEqual(cat, 'CHAIN')

    def test_other_programs(self):
        cat, reason, entry = self.route(job(SCF_ZMAT, 'xjoda && xrunpccd || exit 1'))
        self.assertEqual((cat, entry), ('SCRIPT', None))
        self.assertIn('runs xjoda, xrunpccd itself', reason)

    def test_sourced_check(self):
        cat, reason, _ = self.route(job(SCF_ZMAT, '. "$(dirname "$0")/../../check.sh"'))
        self.assertEqual(cat, 'SCRIPT')
        self.assertIn('sources check.sh', reason)

    def test_excluded_job(self):
        cat, reason, _ = self.route(
            job(SCF_ZMAT) + job(SCF_ZMAT.replace('CALC=SCF', 'CALC=SCF,VIB=EXACT')))
        self.assertEqual(cat, 'SCRIPT')
        self.assertTrue(reason.startswith('job 2 of 2: VIB=EXACT'), reason)

    def test_no_job(self):
        self.assertEqual(self.route('cat <<. >GUESS\n1\n.\n')[0], 'SCRIPT')

    def test_higher_order_props(self):
        kw, starred = classify_suite.parse_zmat_text(
            SCF_ZMAT.replace('CALC=SCF', 'CALC=CCSD,PROPS=EOM_NLO'))
        self.assertEqual(classify_suite.classify('case', kw, starred)[0], 'EXCLUDED')
        kw, starred = classify_suite.parse_zmat_text(
            SCF_ZMAT.replace('CALC=SCF', 'CALC=CCSD,PROPS=FIRST_ORDER'))
        self.assertEqual(classify_suite.classify('case', kw, starred)[0], 'CC')


class SuiteReference(NoExtension):
    """The aces2 suite's reference line and tolerances as the TSV carries them (T-30)."""

    def write(self, d, name, text):
        path = os.path.join(d, name)
        with open(path, 'w') as f:
            f.write(text)
        return path

    def test_nth_element(self):
        with tempfile.TemporaryDirectory() as d:
            path = self.write(d, 'test_results',
                              'a zmat.a\nTOTENERG 1\n-1.0\n\nb new (2026-11)\nGEN_OSCS 7\n4.1E-02\n')
            e = classify_suite.parse_test_results(path)
        self.assertEqual(e['a']['record'], 'TOTENERG')
        self.assertEqual(e['b']['record'], 'GEN_OSCS#7')
        self.assertEqual(e['b']['value'], '4.1E-02')

    def test_tolerance_overrides(self):
        with tempfile.TemporaryDirectory() as d:
            path = self.write(d, 'run_tests.py',
                              'import sys\nsys.exit("not run")\n'
                              'TOLERANCE_OVERRIDES = {\n    "b": 1e-11,\n}\n')
            self.assertEqual(classify_suite.tolerance_overrides(path), {'b': 1e-11})
            self.assertEqual(classify_suite.tolerance_overrides(
                self.write(d, 'none.py', 'X = 1\n')), {})


class ScriptXaces2(NoExtension):
    """script_bin/xaces2 refuses, before loading anything, a job pyaces does not run."""
    XACES2 = os.path.join(PYACES_DIR, 'script_bin', 'xaces2')

    def run_in(self, zmat):
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            if zmat is not None:
                with open(os.path.join(d, 'ZMAT'), 'w') as f:
                    f.write(zmat)
            return subprocess.run([sys.executable, self.XACES2], cwd=d,
                                  capture_output=True, text=True)

    def test_excluded_job(self):
        r = self.run_in(SCF_ZMAT.replace('CALC=SCF', 'CALC=SCF,VIB=EXACT'))
        self.assertEqual(r.returncode, 1)
        self.assertIn('@PYACES_XACES2: pyaces does not run this job: VIB=EXACT', r.stdout)

    def test_no_zmat(self):
        r = self.run_in(None)
        self.assertEqual(r.returncode, 1)
        self.assertIn('@PYACES_XACES2: no ZMAT', r.stdout)


def main():
    argv = [a for a in sys.argv[1:] if a != '-v']
    loader = unittest.TestLoader()
    module = sys.modules[__name__]
    suite = (loader.loadTestsFromNames(argv, module) if argv
             else loader.loadTestsFromModule(module))
    result = unittest.TextTestRunner(verbosity=2 if '-v' in sys.argv else 1,
                                     stream=sys.stdout).run(suite)
    failed = len(result.failures) + len(result.errors)
    print('\n=== Summary ===')
    print(f'  PASS: {result.testsRun - failed - len(result.skipped)}')
    if failed:
        print(f'  FAIL: {failed}')
    print()
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
