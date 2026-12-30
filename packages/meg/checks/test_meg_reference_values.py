"""Derive the expected field of a dipole in a sphere without Sarvas's closed form.

Outside a spherically symmetric conductor the field is the negative gradient of
a magnetic scalar potential, and the radial component there equals that of the
dipole in an unbounded medium (Sarvas, 1987, §4). The potential at a point is
thus the integral of that radial component along the ray from the point to
infinity, and its gradient is taken here by a fourth-order central difference.
"""

import numpy as np
import pytest
from scipy.integrate import quad

# Values written in src/meg/forward.qvr.md, test "the sphere adds return
# currents to the tangential field".
ABOVE_X = -1.0 / (10.0 * np.sqrt(5.0))
OBLIQUE = (0.015586122014445146, 0.04973360445974702, 0.056782855862950544)


def _unbounded(origin: np.ndarray, moment: np.ndarray, point: np.ndarray) -> np.ndarray:
    offset = point - origin
    return np.cross(moment, offset) / np.linalg.norm(offset) ** 3


def _potential(origin: np.ndarray, moment: np.ndarray, point: np.ndarray) -> float:
    direction = point / np.linalg.norm(point)
    integrand = lambda t: _unbounded(origin, moment, point + t * direction) @ direction  # noqa: E731
    return quad(integrand, 0.0, np.inf, epsabs=1e-14, epsrel=1e-13, limit=500)[0]


def _field(origin: np.ndarray, moment: np.ndarray, point: np.ndarray, step: float = 1e-4) -> np.ndarray:
    gradient = np.zeros(3)
    for axis in range(3):
        offset = np.zeros(3)
        offset[axis] = step
        gradient[axis] = (
            -_potential(origin, moment, point + 2 * offset)
            + 8 * _potential(origin, moment, point + offset)
            - 8 * _potential(origin, moment, point - offset)
            + _potential(origin, moment, point - 2 * offset)
        ) / (12 * step)
    return -gradient


ORIGIN = np.array([1.0, 0.0, 0.0])
MOMENT = np.array([0.0, 1.0, 0.0])


def test_tangential_component_above():
    field = _field(ORIGIN, MOMENT, np.array([0.0, 0.0, 2.0]))
    assert field[0] == pytest.approx(ABOVE_X, abs=1e-11)
    assert field[1] == pytest.approx(0.0, abs=1e-11)


def test_oblique_pickup():
    field = _field(ORIGIN, MOMENT, np.array([1.0, 1.0, 2.0]))
    assert np.abs(field - np.array(OBLIQUE)).sum() < 1e-11
