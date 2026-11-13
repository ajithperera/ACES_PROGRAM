"""JOBARC record access for the current in-process session."""

import numpy as np

from ._ext import ext, recname


def record_length(name):
    """Length of a record in integer words, or None if it does not exist."""
    n = int(ext().Getreclenpy(recname(name)))
    return None if n < 0 else n


def get_record(name, dtype=np.float64, length=None):
    """Read a record and return it as a new 1-D array.

    dtype is np.float64 or np.int64 (one 8-byte word per element). The length
    defaults to the record's own length. A missing record raises KeyError
    here; asking aces2py for it directly would end the process.
    """
    dtype = np.dtype(dtype)
    if length is None:
        length = record_length(name)
        if length is None:
            raise KeyError(f'JOBARC has no record {name!r}')
    out = np.zeros(length, dtype=dtype)
    if dtype == np.float64:
        ext().Dgetrecpy(recname(name), out)
    elif dtype == np.int64:
        ext().IGetrecpy(recname(name), out)
    else:
        raise TypeError(f'records are float64 or int64, not {dtype}')
    return out


def put_record(name, values):
    """Write a float64 or int64 record (the dtype of values decides which)."""
    a = np.ascontiguousarray(values)
    if a.dtype.kind == 'f':
        ext().Dputrecpy(recname(name), a.astype(np.float64, copy=False).ravel())
    elif a.dtype.kind in 'iu':
        ext().Iputrecpy(recname(name), a.astype(np.int64, copy=False).ravel())
    else:
        raise TypeError(f'records are float64 or int64, not {a.dtype}')


# getcrec/putcrec stage a character record in a buffer of 1024 8-byte words.
STRING_RECORD_MAX = 8192


def get_string_record(name, nbytes=None):
    """Read a character record as bytes.

    nbytes defaults to the whole record (8 bytes per word of record_length)
    and may be at most STRING_RECORD_MAX. The result can be shorter than
    nbytes: f2py drops the trailing padding (NUL bytes) after the string. A missing record raises KeyError and
    a request longer than the record ValueError; aces2py would end the
    process in both cases, and for nbytes over the limit.
    """
    words = record_length(name)
    if words is None:
        raise KeyError(f'JOBARC has no record {name!r}')
    if nbytes is None:
        nbytes = 8 * words
    if nbytes < 1:
        raise ValueError(f'nbytes must be positive, not {nbytes}')
    if nbytes > 8 * words:
        raise ValueError(f'record {name!r} has {8 * words} bytes, {nbytes} requested')
    if nbytes > STRING_RECORD_MAX:
        raise ValueError(f'at most {STRING_RECORD_MAX} bytes can be read, '
                         f'{nbytes} requested')
    return bytes(ext().Cgetrecpy(recname(name), nbytes))[:nbytes]


def put_string_record(name, data):
    """Write a character record (at most STRING_RECORD_MAX bytes); data is bytes or str."""
    if isinstance(data, str):
        data = data.encode()
    if not 1 <= len(data) <= STRING_RECORD_MAX:
        raise ValueError(f'a character record holds 1 to {STRING_RECORD_MAX} '
                         f'bytes, not {len(data)}')
    ext().Cputrecpy(recname(name), len(data), data)
