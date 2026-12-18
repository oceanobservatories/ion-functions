import warnings
import functools

from importlib.metadata import PackageNotFoundError, version as _package_version

try:
    __version__ = _package_version("ion-functions")  # set from version.py at install time
except PackageNotFoundError:  # running from a source tree that was never installed
    __version__ = "unknown"


def deprecated(reason=None):
    """
    Mark a function as deprecated.

    Use as a bare decorator (``@deprecated``) or with a reason
    (``@deprecated("reason")``). Each call to the decorated function
    emits a DeprecationWarning; the reason, if given, is appended to the
    warning message. The warning is always shown, but the change to the
    warnings filter is confined to the warning itself and does not alter
    the caller's filter settings.

    Parameters
    ----------
    reason : str or callable, optional
        Explanation appended to the warning message. When the decorator
        is used without arguments, this is the decorated function.

    Returns
    -------
    callable
        The decorated function, or a decorator when a reason is given.
    """
    def decorate(func):
        message = f"Call to deprecated function {func.__name__}."
        if reason:
            message += f" {reason}"

        @functools.wraps(func)
        def new_func(*args, **kwargs):
            with warnings.catch_warnings():
                warnings.simplefilter('always', DeprecationWarning)
                warnings.warn(message, category=DeprecationWarning, stacklevel=2)
            return func(*args, **kwargs)

        return new_func

    if callable(reason):  # used as a bare @deprecated
        func, reason = reason, None
        return decorate(func)
    return decorate
