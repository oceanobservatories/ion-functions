"""
Shared helpers for the ion-functions unit tests.
"""
import numpy as np


def as_scalar(value):
    """
    Return the single element of a size-1 result as a Python scalar.

    Functions called with scalar inputs return 1-element arrays; storing
    one of those into an element of a preallocated array is an error in
    NumPy 2.5. Raises ValueError if the result has more than one element.
    """
    return np.asarray(value).item()
