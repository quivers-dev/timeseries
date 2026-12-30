"""Derive the expected values of the EEG tests independently of the QVR code.

The spherical spline values solve the bordered system of Perrin et al. (1989)
directly, with the constant as an unknown, where the module adds a rank-one
term and uses a Cholesky factorization. The tangential sphere potential sums
the Legendre series of a point source on an insulating sphere and
differentiates it with respect to the source position, where the module
evaluates the closed form.
"""

import numpy as np
import pytest
from numpy.polynomial import legendre
from scipy.special import eval_legendre

# Values written in src/eeg/montage.qvr.md, test "interpolation through four
# electrodes weights three degrees".
INTERPOLATED = (3.7081581160639194, 1.6064943966034493, 1.0)

# Values written in src/eeg/montage.qvr.md, test "a smoothing constant trades
# the measured values for a smoother surface", at a smoothing constant of 1/2.
SMOOTHED = (2.644258784344463, 2.356720598650543, 2.310995985480249)

# Value of the closed form in src/eeg/forward.qvr.md, test "a tangential dipole
# gets the boundary correction perpendicular to its position".
_H = np.sqrt(1.25)
TANGENTIAL = 2.0 / _H**3 + (1.0 + 1.0 / _H) / (1.0 + _H)


def _kernel(cosine: np.ndarray, order: float, top: int) -> np.ndarray:
    total = np.zeros_like(cosine)
    for n in range(1, top + 1):
        coefficients = [0.0] * n + [1.0]
        total = total + (2 * n + 1) / (n * (n + 1)) ** order * legendre.legval(cosine, coefficients)
    return total / (4.0 * np.pi)


def _interpolate(electrodes: np.ndarray, targets: np.ndarray, order: float, top: int, smoothing: float = 0.0) -> np.ndarray:
    """Solve the bordered system of the spherical spline for every target.

    Parameters
    ----------
    electrodes : np.ndarray
        The electrode positions, one row each.
    targets : np.ndarray
        The target positions, one row each.
    order : float
        The order m of the spline.
    top : int
        The highest degree N of the truncated series.
    smoothing : float
        The smoothing constant added to the diagonal of the kernel matrix.

    Returns
    -------
    np.ndarray
        The weights, a row for each electrode and a column for each target.
    """
    measured = electrodes / np.linalg.norm(electrodes, axis=1, keepdims=True)
    query = targets / np.linalg.norm(targets, axis=1, keepdims=True)
    count = len(measured)
    system = np.zeros((count + 1, count + 1))
    system[:count, :count] = _kernel(measured @ measured.T, order, top) + smoothing * np.eye(count)
    system[:count, count] = 1.0
    system[count, :count] = 1.0
    right = np.vstack([_kernel(measured @ query.T, order, top), np.ones((1, len(query)))])
    return np.linalg.inv(system)[:count, :] @ right


def _point_source(position: np.ndarray, electrode: np.ndarray, top: int = 400) -> float:
    distance = np.linalg.norm(position)
    cosine = position @ electrode / (distance * np.linalg.norm(electrode))
    degrees = np.arange(1, top + 1)
    return float(np.sum((2 * degrees + 1) / degrees * distance**degrees * eval_legendre(degrees, cosine)))


def _dipole(position: np.ndarray, moment: np.ndarray, electrode: np.ndarray, step: float = 1e-5) -> float:
    gradient = np.zeros(3)
    for axis in range(3):
        offset = np.zeros(3)
        offset[axis] = step
        gradient[axis] = (
            -_point_source(position + 2 * offset, electrode)
            + 8 * _point_source(position + offset, electrode)
            - 8 * _point_source(position - offset, electrode)
            + _point_source(position - 2 * offset, electrode)
        ) / (12 * step)
    return float(moment @ gradient)


def test_spline_kernel_at_one():
    assert _kernel(np.array(1.0), 1.0, 2) == pytest.approx((3.0 / 2.0 + 5.0 / 6.0) / (4.0 * np.pi), abs=1e-15)


def test_interpolation_through_four_electrodes():
    electrodes = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]])
    targets = np.array([[0.0, 0.0, -1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 2.0]])
    values = np.array([1.0, 2.0, 3.0, 4.0]) @ _interpolate(electrodes, targets, 2.0, 3)
    assert np.abs(values - np.array(INTERPOLATED)).sum() < 1e-13


def test_smoothed_interpolation_through_four_electrodes():
    electrodes = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]])
    targets = np.array([[0.0, 0.0, -1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 2.0]])
    values = np.array([1.0, 2.0, 3.0, 4.0]) @ _interpolate(electrodes, targets, 2.0, 3, 0.5)
    assert np.abs(values - np.array(SMOOTHED)).sum() < 1e-13


def test_tangential_dipole_series():
    series = _dipole(np.array([0.0, 0.0, 0.5]), np.array([1.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]))
    assert series == pytest.approx(TANGENTIAL, abs=1e-9)
