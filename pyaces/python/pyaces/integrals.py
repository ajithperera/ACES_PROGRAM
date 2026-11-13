"""AO/SO integrals of the current in-process session, from the integral files."""

import os

import numpy as np

from ._ext import ext, recname

ONE_ELECTRON = ('overlap', 'oneh', 'kinetic')


def get_1e_ints(name):
    """One-electron integrals as a dense (nbas, nbas) array.

    name is 'overlap', 'oneh' (core Hamiltonian) or 'kinetic'. With symmetry
    the basis is the SO basis with the functions in irrep order (the order of
    NUMBASIR), so the matrix is block diagonal; without symmetry it is the AO
    basis. Run init() and run_ints() first.
    """
    if name not in ONE_ELECTRON:
        raise ValueError(f'name is one of {ONE_ELECTRON}, not {name!r}')
    if ext().Getreclenpy(recname('NBASTOT')) < 1:
        raise RuntimeError('NBASTOT is not in JOBARC; run init() first')
    nbas = np.zeros(1, dtype=np.int64)
    ext().IGetrecpy(recname('NBASTOT'), nbas)
    n = int(nbas[0])
    out = np.zeros(n * n, dtype=np.float64)
    ext().Get1ehpy(name, out, n)
    return out.reshape(n, n, order='F')


def get_2e_ints(max_gib=4.0):
    """Two-electron integrals (pq|rs) as a dense (nbas, nbas, nbas, nbas) array.

    Chemists' notation, every permutation filled in, in the basis of
    get_1e_ints (SO functions in irrep order with symmetry, AO without), read
    from the IIII/IJIJ/IIJJ/IJKL files in the current directory. Run init()
    and run_ints() (or a later stage) first. The array takes 8*nbas**4 bytes;
    a request over max_gib GiB raises MemoryError before anything is read.
    """
    if ext().Getreclenpy(recname('NBASTOT')) < 1:
        raise RuntimeError('NBASTOT is not in JOBARC; run init() first')
    if not os.path.exists('IIII'):
        raise RuntimeError('no IIII file in the current directory; run run_ints() first')
    nbas = np.zeros(1, dtype=np.int64)
    ext().IGetrecpy(recname('NBASTOT'), nbas)
    n = int(nbas[0])
    if 8 * n**4 > max_gib * 2**30:
        raise MemoryError(f'(pq|rs) for {n} functions needs {8 * n**4 / 2**30:.1f} GiB '
                          f'(max_gib={max_gib})')
    out = np.zeros(n**4, dtype=np.float64)
    ext().Get2ehpy('2elints', out, n)
    if not out.any():
        raise RuntimeError('Get2ehpy returned no integrals; the integral files are '
                           'from another basis (see the @Get2ehpy message)')
    return out.reshape(n, n, n, n, order='F')
