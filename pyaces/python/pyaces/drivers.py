"""In-process calculation drivers: lower-case names for aces2py's Run* entry points.

iuhf is 0 for RHF and 1 for UHF/ROHF. Call init() first, except before
run_ee(), which reads ZMAT itself and must be the only stage of its process.

ACES II modules assume they run once per process: Vtran or Vcc twice has
converged to wrong answers, and run_hbar() after run_cc() redoes Vtran. So
each driver works out which parts it is about to run -- the same way the
Fortran entry point chooses its branch (IIII on disk, the SCFEVCA0 and
CC_DONE records) -- and raises RuntimeError, before calling anything, if one
of them already ran in this process. Allowed sequences include
init/run_ints/run_scf, init/run_scf/run_cc, init/run_scf/run_hbar,
init/run_scf/run_dirmp2 and init/run_cc/run_props.

The state is this process's; a new process in the same directory starts
afresh (the Fortran then skips what JOBARC says is done).
"""

import os

from ._ext import ext

_state = {'init': False, 'ee': False, 'jobarc_open': False, 'done': set()}


def _have(record):
    from .records import record_length
    return record_length(record) is not None


def _parts(stage):
    """The parts the Fortran entry point will run now, as it decides."""
    if stage == 'ints':
        return {'ints'}
    if stage == 'scf':                       # Runscf: IIII on disk skips Ints_
        return {'scf'} if os.path.exists('IIII') else {'ints', 'scf'}
    if stage == 'cc':                        # Runcc: SCFEVCA0 skips Ints_/Vscf
        return {'cc'} if _have('SCFEVCA0') else {'ints', 'scf', 'cc'}
    if stage == 'hbar':
        if _have('SCFEVCA0'):
            return {'cc', 'hbar'}
        if _have('CC_DONE '):
            return {'hbar'}
        return {'ints', 'scf', 'cc', 'hbar'}
    if stage == 'pccd':                      # Runpccd: always the whole chain
        return {'ints', 'scf', 'cc'}
    if stage in ('dirmp2', 'intgrt'):        # SCFEVCA0 skips Ints_/Vscf
        return {stage} if _have('SCFEVCA0') else {'ints', 'scf', stage}
    if stage == 'props':
        return {'props'}
    raise ValueError(stage)


def _check(stage):
    if _state['ee']:
        raise RuntimeError(f'run_{stage}() after run_ee(): run_ee() must be the only stage of its process')
    if not _state['init']:
        raise RuntimeError(f'run_{stage}() before init()')
    if not _state['jobarc_open']:
        raise RuntimeError(f'run_{stage}() while JOBARC is closed; call open_jobarc() first')
    parts = _parts(stage)
    again = parts & _state['done']
    if again:
        raise RuntimeError(
            f'run_{stage}() would run {", ".join(sorted(again))} a second time in this '
            f'process (done: {", ".join(sorted(_state["done"]))}); '
            'start a new process, e.g. with pyaces.run()')
    return parts


def _stage(stage, entry, iuhf):
    parts = _check(stage)
    getattr(ext(), entry)(iuhf)
    _state['done'] |= parts


def init():
    """Read ZMAT (Joda) and set up core memory, flags and lists. Once per process."""
    if _state['init'] or _state['ee']:
        raise RuntimeError('init() a second time in this process')
    ext().Init()
    _state['init'] = True
    _state['jobarc_open'] = True


def run_ints(iuhf):
    _stage('ints', 'Runints', iuhf)


def run_scf(iuhf):
    _stage('scf', 'Runscf', iuhf)


def run_cc(iuhf):
    _stage('cc', 'Runcc', iuhf)


def run_hbar(iuhf):
    _stage('hbar', 'Runhbar', iuhf)


def run_props(iuhf):
    _stage('props', 'Runprops', iuhf)


def run_pccd(iuhf):
    _stage('pccd', 'Runpccd', iuhf)


def run_dirmp2(iuhf):
    _stage('dirmp2', 'Rundirmp2', iuhf)


def run_intgrt(iuhf):
    _stage('intgrt', 'Runintgrt', iuhf)


def run_ee(iuhf):
    """The whole EOM-CC chain from ZMAT (it runs Joda itself): no init() before it,
    and nothing in the same process before or after it."""
    if _state['init'] or _state['ee']:
        raise RuntimeError('run_ee() must be the only stage of its process (no init() before it)')
    _state['ee'] = True
    ext().Runee(iuhf)
    _state['jobarc_open'] = True


def close_jobarc():
    """Flush and close JOBARC (e.g. before an external program reads it)."""
    if not _state['jobarc_open']:
        raise RuntimeError('close_jobarc(): JOBARC is not open')
    ext().Acesjafin()
    _state['jobarc_open'] = False


def open_jobarc():
    """Reopen JOBARC after close_jobarc(); reopening an open session would be fatal."""
    if _state['jobarc_open']:
        raise RuntimeError('open_jobarc(): JOBARC is already open')
    if not (_state['init'] or _state['ee']):
        raise RuntimeError('open_jobarc() before init()')
    ext().Acesjainit()
    _state['jobarc_open'] = True
