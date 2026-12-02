#!/usr/bin/env python

"""
@package 
@file base_test_cases
@author Christopher Mueller
@brief 
"""

from unittest import TestCase

import numpy as np


class BaseUnitTestCase(TestCase):

    # Prevent test docstring from printing - uses test name instead
    # @see
    # http://www.saltycrane.com/blog/2012/07/how-prevent-nose-unittest-using-docstring-when-verbosity-2/
    def shortDescription(self):
        return None


def as_scalar(value):
    """
    Return the single element of a size-1 result as a Python scalar.

    Functions called with scalar inputs return 1-element arrays; storing
    one of those into an element of a preallocated array is deprecated in
    NumPy 1.25. Raises ValueError if the result has more than one element.
    """
    return np.asarray(value).item()
