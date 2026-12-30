"""spglib with one way to say that it found nothing: None.

By default spglib returns None for a structure that it cannot make sense of, for example one with two atoms on the same place. As soon as phonopy is
loaded, which happens with the first look at vibrations, it raises an exception instead, in the whole program. Studio asks only through this module, so
that its answer does not depend on what was looked at before. `spglib` is None where the package is not installed."""

import functools
import warnings

try:
    import spglib as _library
except ImportError:
    _library = None


class _Spglib:
    def __getattr__(self, name):
        f = getattr(_library, name)
        if not callable(f):
            return f

        @functools.wraps(f)
        def ask(*args, **kw):
            try:
                with warnings.catch_warnings():
                    warnings.filterwarnings(
                        'ignore', message='Set OLD_ERROR_HANDLING', category=DeprecationWarning
                    )
                    return f(*args, **kw)
            except Exception as e:  # noqa: BLE001 (which class it is depends on the version)
                if type(e).__name__.startswith('Spglib'):
                    return None
                raise

        setattr(self, name, ask)
        return ask


spglib = _Spglib() if _library else None
