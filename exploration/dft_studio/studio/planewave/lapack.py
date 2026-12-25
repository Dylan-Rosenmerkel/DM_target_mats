"""Two routines of the LAPACK and BLAS libraries that scipy brings along, called so that several threads can use them at the same time.

scipy's own functions hold Python's lock while they work: four threads that diagonalise small matrices with scipy.linalg.eigh are no faster than one.
A call through ctypes gives the lock back, and four threads do nearly four times as much. If scipy was built in a way that this module does not know,
its functions are used as they are."""

import ctypes
import re

import numpy as np
import scipy.linalg

_ANY = ctypes.c_void_p
_ROUTINES = {}
_LETTER = {'f': 's', 'd': 'd', 'F': 'c', 'D': 'z'}


def _routine(module, name, arguments):
    """The routine as a function of pointers, or None. scipy publishes the address together with the C type, which is checked first."""
    if name not in _ROUTINES:
        _ROUTINES[name] = None
        try:
            capsule = __import__(f'scipy.linalg.{module}', fromlist=['x']).__pyx_capi__[name]
            api = ctypes.pythonapi
            api.PyCapsule_GetName.restype, api.PyCapsule_GetName.argtypes = (
                ctypes.c_char_p,
                [ctypes.py_object],
            )
            api.PyCapsule_GetPointer.restype = _ANY
            api.PyCapsule_GetPointer.argtypes = [ctypes.py_object, ctypes.c_char_p]
            kind = api.PyCapsule_GetName(capsule)
            if re.fullmatch(rb'void \((\w+ \*(, )?)*\)', kind) and kind.count(b'*') == arguments:
                wide = any(
                    x in kind
                    for x in (b'int64', b'long ', b'__pyx_t_5scipy_6linalg_13cython_lapack_blas_int')
                )
                if not wide:
                    _ROUTINES[name] = ctypes.CFUNCTYPE(None, *[_ANY] * arguments)(
                        api.PyCapsule_GetPointer(capsule, kind)
                    )
        except (ImportError, AttributeError, KeyError, ValueError):
            pass
    return _ROUTINES[name]


def _int(x):
    return ctypes.byref(ctypes.c_int(x))


def _char(x):
    return ctypes.byref(ctypes.c_char(x))


def _at(x):
    return x.ctypes.data_as(_ANY)


def lowest_eigenpairs(A, n):
    """The n lowest eigenvalues of a Hermitian matrix and their vectors in columns, in double precision. Uses the lower triangle."""
    a = np.array(A, dtype=np.result_type(A, float), order='F')
    size, whole = len(a), np.iscomplexobj(a)
    n = min(n, size)
    call = _routine('cython_lapack', 'zheevr' if whole else 'dsyevr', 23 if whole else 21)
    if call is None or not n:
        return scipy.linalg.eigh(a, subset_by_index=(0, n - 1), driver='evr', check_finite=False)
    if not np.isfinite(a).all():
        raise ValueError('the matrix contains numbers that are not finite')
    e, x = np.empty(size), np.empty((size, n), a.dtype, order='F')
    support, found, failed = np.empty(2 * size, np.int32), np.zeros(1, np.int32), np.zeros(1, np.int32)
    zero = ctypes.byref(ctypes.c_double(0.0))
    room, whole_numbers = np.empty(40 * size, a.dtype), np.empty(10 * size, np.int32)
    extra = np.empty(24 * size)
    call(
        *(
            _char(b'V'),
            _char(b'I'),
            _char(b'L'),
            _int(size),
            _at(a),
            _int(size),
            zero,
            zero,
            _int(1),
            _int(n),
            zero,
        ),
        *(_at(found), _at(e), _at(x), _int(size), _at(support), _at(room), _int(len(room))),
        *((_at(extra), _int(len(extra))) if whole else ()),
        *(_at(whole_numbers), _int(len(whole_numbers)), _at(failed)),
    )
    if failed[0] or found[0] != n:
        raise np.linalg.LinAlgError('the eigenvalues did not converge')
    return e[:n], x


def divide_right(x, c):
    """x times the inverse of c^+, c being a lower triangular matrix."""
    call = _routine('cython_blas', _LETTER[x.dtype.char] + 'trsm', 11) if c.dtype == x.dtype else None
    if call is None:
        return scipy.linalg.solve_triangular(c, x.conj().T, lower=True, check_finite=False).conj().T
    y, c = np.array(x, order='F'), np.asfortranarray(c)
    one = np.ones(1, x.dtype)
    call(
        *(_char(b'R'), _char(b'L'), _char(b'C'), _char(b'N'), _int(y.shape[0]), _int(y.shape[1])),
        *(_at(one), _at(c), _int(len(c)), _at(y), _int(max(len(y), 1))),
    )
    return y
