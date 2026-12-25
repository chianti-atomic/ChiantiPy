"""
Tests for the functions in tools/util.py that do not need the CHIANTI database.
"""
import array

import numpy as np
import pytest

from ChiantiPy.tools import util


@pytest.mark.parametrize('value', [
    [1.e+6, 2.e+6],
    (1.e+6, 2.e+6),
    array.array('d', [1.e+6, 2.e+6]),
    np.array([1.e+6, 2.e+6]),
])
def test_attr_check_sequences(value):
    result = util.attr_check('temperature', value)
    assert result['name'] == 'temperature'
    assert result['nvalue'] == 2
    assert isinstance(result['new_value'], np.ndarray)
    assert np.allclose(result['new_value'], [1.e+6, 2.e+6])


@pytest.mark.parametrize('value', [(1.e+6,), array.array('d', [1.e+6])])
def test_attr_check_single_element(value):
    result = util.attr_check('temperature', value)
    assert result['nvalue'] == 1
    assert np.allclose(result['new_value'], [1.e+6])


@pytest.mark.parametrize('value', [1000000, 1.e+6, np.float64(1.e+6)])
def test_attr_check_scalars(value):
    result = util.attr_check('temperature', value)
    assert result['nvalue'] == 1
    assert result['new_value'] == 1.e+6
