"""Tests for signed degrees, minutes and seconds."""

from decimal import localcontext
from math import copysign

import pytest

from pygeodetics.utils import deg2dms, dms2deg


@pytest.fixture(autouse=True)
def isolate_decimal_precision():
    with localcontext():
        yield


@pytest.mark.parametrize(
    "degrees, minutes, seconds, expected",
    [
        (0, 30, 0, 0.5),
        (-0.0, 30, 0, -0.5),
        (0, 0, 45, 0.0125),
        (-0.0, 0, 45, -0.0125),
        (-45, 30, 0, -45.5),
    ],
)
def test_dms_direction(degrees, minutes, seconds, expected):
    assert dms2deg(degrees, minutes, seconds) == pytest.approx(expected)


@pytest.mark.parametrize("angle", [-0.125, 0.125])
def test_subdegree_round_trip(angle):
    degrees, minutes, seconds = deg2dms(angle)
    assert degrees == 0
    assert copysign(1, degrees) == copysign(1, angle)
    assert (minutes, seconds) == (7, 30)
    assert dms2deg(degrees, minutes, seconds) == pytest.approx(angle)


def test_negative_minute_boundary():
    degrees, minutes, seconds = deg2dms(-1 / 60)
    assert (minutes, seconds) == (1, 0)
    assert dms2deg(degrees, minutes, seconds) == pytest.approx(-1 / 60)


def test_seconds_rounding_carries_before_applying_sign():
    assert deg2dms(-0.9999999, sig_figs=4) == (-1, 0, 0)
