"""Independent values for the response tests of the SPM12 example in `fmri`.

The double-gamma values are computed with the Python standard library: the
density from its closed form and the integrals from the finite sums of the
Erlang distribution function, which hold at the integer shapes 6 and 16 of
the SPM12 response. Nothing here shares code with `gammainc` or the QVR
gamma bases, and the QVR tests compare against the literals asserted here.
"""

import math

import pytest

DISPERSION_COLUMN = 0.07325651876353145


def gamma_density(shape: float, scale: float, lag: float) -> float:
    """Return a gamma density.

    Parameters
    ----------
    shape : float
        The shape of the density.
    scale : float
        Its scale, in seconds.
    lag : float
        The lag at which to evaluate it, in seconds.

    Returns
    -------
    float
        The density, or zero at a lag that is not positive.
    """
    if lag <= 0.0:
        return 0.0
    x = lag / scale
    return math.exp((shape - 1.0) * math.log(x) - x - math.lgamma(shape)) / scale


def erlang_cdf(shape: int, lag: float) -> float:
    """Return the Erlang distribution function with unit scale.

    Parameters
    ----------
    shape : int
        The integer shape.
    lag : float
        The lag, in seconds.

    Returns
    -------
    float
        ``1 - exp(-lag) * sum_{j < shape} lag^j / j!``, or zero at a lag
        that is not positive.
    """
    if lag <= 0.0:
        return 0.0
    total = sum(lag**j / math.factorial(j) for j in range(shape))
    return 1.0 - math.exp(-lag) * total


def spm_density(lag: float, peak_dispersion: float = 1.0) -> float:
    """Return the SPM12 double-gamma response.

    Parameters
    ----------
    lag : float
        The lag, in seconds.
    peak_dispersion : float
        The dispersion of the peak density, which keeps its delay of 6 s.

    Returns
    -------
    float
        The peak density minus one sixth of the undershoot density.
    """
    peak = gamma_density(6.0 / peak_dispersion, peak_dispersion, lag)
    return peak - gamma_density(16.0, 1.0, lag) / 6.0


def spm_integral(lag: float) -> float:
    """Return the integral of the SPM12 double-gamma response.

    Parameters
    ----------
    lag : float
        The lag, in seconds.

    Returns
    -------
    float
        The Erlang distribution function of shape 6 minus one sixth of that
        of shape 16.
    """
    return erlang_cdf(6, lag) - erlang_cdf(16, lag) / 6.0


def test_spm_values() -> None:
    """Pin the response at 5 s and its integral at 5 s and 32 s."""
    assert spm_density(5.0) == pytest.approx(0.17544116219546388, abs=1e-15)
    assert spm_integral(5.0) == pytest.approx(0.3840278437932944, abs=1e-15)
    assert spm_integral(32.0) == pytest.approx(0.8334433170882383, abs=1e-15)


def test_dispersion_column() -> None:
    """Pin the dispersion column at 5 s with the SPM12 step of 0.01 s."""
    column = (spm_density(5.0) - spm_density(5.0, 1.01)) / 0.01
    assert column == pytest.approx(DISPERSION_COLUMN, abs=1e-13)

