"""Independent values for the literals that the `electrophysiology` tests assert.

Each value is computed here from its definition with the Python standard
library: the referenced Gaussian score as a normal log density of the
residual's coordinate in the basis, and the phase measures from complex
exponentials and signs.
"""

import cmath
import math

REFERENCE_SCORE = -1.9189385332046727
LOCKED_PLV = 0.7071067811865476


def referenced_score(observed: list[float], predicted: list[float], basis: list[float], scale: float) -> float:
    """Return the Gaussian log density of a residual in a one-column basis.

    Parameters
    ----------
    observed : list[float]
        The recorded channels.
    predicted : list[float]
        The predicted channels.
    basis : list[float]
        One orthonormal column of the referenced subspace.
    scale : float
        The noise standard deviation.

    Returns
    -------
    float
        The log density of the residual's coordinate under a normal law of the given scale.
    """
    coordinate = sum(b * (y - m) for b, y, m in zip(basis, observed, predicted))
    return -0.5 * math.log(2.0 * math.pi) - math.log(scale) - 0.5 * (coordinate / scale) ** 2


def plv(phases: list[float]) -> float:
    """Return the phase-locking value of a list of phase differences.

    Parameters
    ----------
    phases : list[float]
        Phase differences in radians.

    Returns
    -------
    float
        The modulus of the mean unit phasor.
    """
    return abs(sum(cmath.exp(1j * phase) for phase in phases) / len(phases))


def ppc(phases: list[float]) -> float:
    """Return the pairwise phase consistency of a list of phase differences.

    Parameters
    ----------
    phases : list[float]
        Phase differences in radians.

    Returns
    -------
    float
        The mean cosine of the differences over distinct pairs.
    """
    n = len(phases)
    total = sum(math.cos(phases[i] - phases[j]) for i in range(n) for j in range(n) if i != j)
    return total / (n * (n - 1))


def pli(parts: list[float]) -> float:
    """Return the phase-lag index of the imaginary parts of cross-spectra.

    Parameters
    ----------
    parts : list[float]
        Imaginary parts of the trials' cross-spectra.

    Returns
    -------
    float
        The modulus of the mean sign.
    """
    return abs(sum(math.copysign(1.0, x) if x != 0.0 else 0.0 for x in parts) / len(parts))


def wpli(parts: list[float]) -> float:
    """Return the weighted phase-lag index of the imaginary parts of cross-spectra.

    Parameters
    ----------
    parts : list[float]
        Imaginary parts of the trials' cross-spectra.

    Returns
    -------
    float
        The modulus of their sum divided by the sum of their moduli.
    """
    return abs(sum(parts)) / sum(abs(x) for x in parts)


def test_referenced_score() -> None:
    """The residual (1, -1) has coordinate sqrt(2) in the basis (1, -1) / sqrt(2)."""
    root = 1.0 / math.sqrt(2.0)
    value = referenced_score([1.0, -1.0], [0.0, 0.0], [root, -root], 1.0)
    assert abs(value - REFERENCE_SCORE) < 1e-15


def test_phase_measures() -> None:
    """The phase measures of the connectivity fixture."""
    assert abs(plv([0.0, math.pi / 2.0]) - LOCKED_PLV) < 1e-15
    assert abs(ppc([0.0, math.pi / 2.0])) < 1e-15
    assert abs(pli([1.0, -1.0, 2.0]) - 1.0 / 3.0) < 1e-15
    assert wpli([1.0, -1.0, 2.0]) == 0.5
