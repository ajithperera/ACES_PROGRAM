"""Run one ACES II calculation in a child process.

aces_exit() ends the whole process, so an ACES II error inside the caller's
interpreter cannot be caught. run() starts pyaces_run_case.py -- the same
worker the test suite uses, including its FNO handling -- in a fresh process
and turns its result into a return value or a CalculationError. The worker
writes the records to pyaces_result.npz in the work directory; the log only
says whether it succeeded.
"""

import os
import re
import shutil
import subprocess
import sys
import json
import tempfile
from dataclasses import dataclass, field

import numpy as np

from ._ext import ext_dir

_PYACES_DIR = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
_WORKER = os.path.join(_PYACES_DIR, 'pyaces_run_case.py')

# method name -> aces2py entry point
ENTRY_POINTS = {
    'scf': 'Runscf', 'cc': 'Runcc', 'ee': 'Runee', 'pccd': 'Runpccd',
    'dirmp2': 'Rundirmp2', 'ks': 'Runintgrt', 'hbar': 'Runhbar',
    'props': 'Runprops', 'grad': 'Rungrads', 'opt': 'Optimize',
}


class CalculationError(RuntimeError):
    """The child process did not produce the records. status is the worker's
    PYACES_CASE_RESULT tag (e.g. RUNCC_FAILED, RECORD_MISSING), or, when the
    worker left none: ACES_ERROR (it exited with a nonzero code: aces_exit, a
    STOP or a Fortran runtime error; log_tail has the message), CRASH (killed
    by a signal, e.g. SIGSEGV), TIMEOUT or NO_RESULT_FILE."""

    def __init__(self, message, status, returncode, workdir, log_tail):
        super().__init__(message)
        self.status = status
        self.returncode = returncode
        self.workdir = workdir
        self.log_tail = log_tail


RESULT_FILE = 'pyaces_result.npz'


@dataclass
class Result:
    """value is the first element of record; records holds every requested
    record as a whole 1-D array (record and the extra ones), keyed by name."""
    value: float
    record: str
    workdir: str
    log: str
    records: dict = field(default_factory=dict)
    iuhf: int = None


def _record_specs(records):
    """[(name, 'f'|'i')] from names (float64) or (name, dtype) pairs."""
    specs = []
    for item in records:
        name, dtype = (item, np.float64) if isinstance(item, str) else item
        if not isinstance(name, str) or not 1 <= len(name) <= 8:
            raise ValueError(f'a JOBARC record name has 1 to 8 characters, not {name!r}')
        kind = np.dtype(dtype)
        if kind == np.float64:
            specs.append([name, 'f'])
        elif kind == np.int64:
            specs.append([name, 'i'])
        else:
            raise TypeError(f'records are float64 or int64, not {kind} ({name!r})')
    return specs


def iuhf_from_zmat(text):
    """0 for an RHF reference, 1 otherwise (REF/REFERENCE=UHF or ROHF, or QRHF),
    guessed from the ZMAT text; lines starting with '#' are comments. run() no
    longer uses it: the worker reads IFLAGS after Init()."""
    text = '\n'.join(l for l in text.splitlines() if not l.lstrip().startswith('#'))
    kw = text.upper().replace(' ', '')
    m = re.search(r'\bREF(?:ERENCE)?=(\w+)', kw)
    ref = m.group(1) if m else 'RHF'
    qrhf = re.search(r'\bQRHF_G', kw) is not None and 'MAKERHF' not in kw
    return 0 if ref == 'RHF' and not qrhf else 1


def run(method, zmat, genbas, iuhf=None, record='TOTENERG', workdir=None,
        timeout=None, keep=False, ecpdata=None, records=()):
    """Run one calculation and return Result(value, record, workdir, log,
    records, iuhf).

    method  'scf', 'cc', 'ee', 'pccd', 'dirmp2', 'ks', 'hbar', 'props',
            'grad' (single-point gradient: ask for the GRADIENT record), 'opt'
            (geometry optimization, one Init()+Rungrads cycle per process until
            Joda reports convergence; the records are the last cycle's), or an
            entry-point name such as 'Runcc'.
    zmat    ZMAT text, or a path to a ZMAT file.
    genbas  path to the GENBAS basis library (symlinked into the work dir).
    ecpdata path to the ECPDATA library (symlinked as ECPDATA; vmol and
            ecplib read it under that name for ECP=ON). None: the ECPDATA
            next to GENBAS, if there is one.
    iuhf    0 (RHF) or 1 (UHF/ROHF/QRHF); when None the worker takes it from
            IFLAGS(11) after Init(), as aces_init does.
    record  float64 record whose first element is Result.value; it must be
            nonzero. The whole record is in Result.records too.
    records more records to return whole, each a name (float64) or a
            (name, np.float64 | np.int64) pair. A missing one is a
            CalculationError with status RECORD_MISSING.
    workdir directory to run in (created, must not hold another job); a
            temporary one is used when None and removed afterwards unless
            keep=True or the run fails.
    """
    entry = ENTRY_POINTS.get(method, method)
    if entry not in ENTRY_POINTS.values():
        raise ValueError(f'unknown method {method!r}; use one of {sorted(ENTRY_POINTS)}')
    if os.path.isfile(zmat):
        with open(zmat) as f:
            zmat = f.read()
    if iuhf not in (None, 0, 1):
        raise ValueError(f'iuhf must be 0, 1 or None, not {iuhf!r}')
    extra = _record_specs(records)
    _record_specs([record])
    names = [record] + [name for name, _ in extra]
    if len(set(names)) != len(names):
        raise ValueError(f'a record is asked for twice: {names}')
    if ecpdata is None:
        ecpdata = os.path.join(os.path.dirname(os.path.abspath(genbas)), 'ECPDATA')
        if not os.path.isfile(ecpdata):
            ecpdata = None
    elif not os.path.isfile(ecpdata):
        raise FileNotFoundError(f'ECPDATA file {ecpdata!r} does not exist')

    temporary = workdir is None
    workdir = tempfile.mkdtemp(prefix='pyaces-') if temporary else os.path.abspath(workdir)
    os.makedirs(workdir, exist_ok=True)
    with open(os.path.join(workdir, 'ZMAT'), 'w') as f:
        f.write(zmat)
    libraries = [('GENBAS', genbas)] + ([('ECPDATA', ecpdata)] if ecpdata else [])
    for name, path in libraries:
        link = os.path.join(workdir, name)
        if not os.path.exists(link):
            os.symlink(os.path.abspath(path), link)

    env = dict(os.environ, PYACES_EXT_DIR=ext_dir())
    log_path = os.path.join(workdir, 'run.log')
    try:
        with open(log_path, 'w') as log:
            proc = subprocess.run(
                [sys.executable, '-u', _WORKER, workdir, entry,
                 'auto' if iuhf is None else str(iuhf), record, json.dumps(extra)],
                stdout=log, stderr=subprocess.STDOUT, env=env, timeout=timeout)
        rc = proc.returncode
    except subprocess.TimeoutExpired:
        rc = None
    with open(log_path, errors='replace') as f:
        text = f.read()

    m = re.search(r'^PYACES_CASE_RESULT: SUCCESS', text, re.M)
    result_path = os.path.join(workdir, RESULT_FILE)
    if rc == 0 and m and os.path.isfile(result_path):
        with np.load(result_path) as npz:
            arrays = {k: npz[k] for k in npz.files}
        iuhf_used = int(arrays.pop('_iuhf')[0])
        result = Result(float(arrays[record][0]), record, workdir, text,
                        arrays, iuhf_used)
        if temporary and not keep:
            shutil.rmtree(workdir, ignore_errors=True)
            result.workdir = None
        return result

    tag = re.search(r'^PYACES_CASE_RESULT: (\S+)', text, re.M)
    if rc is None:
        status = 'TIMEOUT'
    elif rc == 0 and m:
        status = 'NO_RESULT_FILE'
    else:
        # aces_exit ends the worker inside Fortran, before it can print a tag
        status = tag.group(1) if tag else 'CRASH' if rc < 0 else 'ACES_ERROR'
    tail = '\n'.join(text.splitlines()[-25:])
    raise CalculationError(
        f'{entry}(iuhf={"auto" if iuhf is None else iuhf}) failed: {status} (exit {rc}); log in {log_path}',
        status, rc, workdir, tail)
