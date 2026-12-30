"""Independent values for the latency-law tests in `chronometry.laws`.

Each expected value is computed from the closed-form density or survival
function with the Python standard library alone, so that it shares no code
with the distributions that the QVR tests evaluate. The QVR tests compare
against the literals asserted here.
"""

import math

import pytest


def normal_cdf(x: float) -> float:
    """Return the standard normal distribution function.

    Parameters
    ----------
    x : float
        The point at which to evaluate the function.

    Returns
    -------
    float
        The probability that a standard normal variable is at most ``x``.
    """
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def ex_gaussian_log_density(t: float, mu: float, sigma: float, tau: float) -> float:
    """Return the ex-Gaussian log density in its closed form.

    Parameters
    ----------
    t : float
        The time.
    mu : float
        The mean of the Gaussian component.
    sigma : float
        The standard deviation of the Gaussian component.
    tau : float
        The mean of the exponential component.

    Returns
    -------
    float
        The log of ``(1/tau) exp(mu/tau + sigma^2/(2 tau^2) - t/tau) Phi((t - mu)/sigma - sigma/tau)``.
    """
    exponent = mu / tau + sigma * sigma / (2.0 * tau * tau) - t / tau
    return -math.log(tau) + exponent + math.log(normal_cdf((t - mu) / sigma - sigma / tau))


def wald_log_density(t: float, drift: float, threshold: float) -> float:
    """Return the log density of the first passage of ``drift * t + B_t`` through ``threshold``.

    Parameters
    ----------
    t : float
        The time.
    drift : float
        The drift rate.
    threshold : float
        The threshold.

    Returns
    -------
    float
        The log of ``a / sqrt(2 pi t^3) exp(-(a - v t)^2 / (2 t))``.
    """
    return math.log(threshold) - 0.5 * math.log(2.0 * math.pi * t**3) - (threshold - drift * t) ** 2 / (2.0 * t)


def gamma_log_density(t: float, shape: float, rate: float) -> float:
    """Return the gamma log density.

    Parameters
    ----------
    t : float
        The time.
    shape : float
        The shape.
    rate : float
        The rate.

    Returns
    -------
    float
        The log of ``rate^shape t^(shape - 1) exp(-rate t) / Gamma(shape)``.
    """
    return shape * math.log(rate) + (shape - 1.0) * math.log(t) - rate * t - math.lgamma(shape)


def gamma_two_log_survival(t: float, rate: float) -> float:
    """Return the log survival of a gamma law with shape two.

    Parameters
    ----------
    t : float
        The time.
    rate : float
        The rate.

    Returns
    -------
    float
        The log of ``exp(-rate t) (1 + rate t)``.
    """
    return -rate * t + math.log1p(rate * t)


def test_ex_gaussian_constant() -> None:
    """The ex-Gaussian test value at mu 0.3, sigma 0.8, tau 2 and t 1."""
    expected = -math.log(2.0) - 0.27 + math.log(normal_cdf(0.475))
    assert ex_gaussian_log_density(1.0, 0.3, 0.8, 2.0) == pytest.approx(expected, abs=1e-15)
    assert math.log(normal_cdf(0.475)) == pytest.approx(-0.3818367005703773, abs=1e-15)


def test_wald_constants() -> None:
    """The Wald test values at drift 2 and threshold 3, at the mean 1.5 and at 1."""
    at_mean = 0.5 * math.log(9.0 / (2.0 * math.pi * 3.375))
    off_mean = 0.5 * math.log(9.0 / (2.0 * math.pi)) - 0.5
    assert wald_log_density(1.5, 2.0, 3.0) == pytest.approx(at_mean, abs=1e-14)
    assert wald_log_density(1.0, 2.0, 3.0) == pytest.approx(off_mean, abs=1e-14)


def test_gamma_constants() -> None:
    """The gamma test values at shape 2 and rate 3, at t 0.7."""
    assert gamma_log_density(0.7, 2.0, 3.0) == pytest.approx(math.log(6.3) - 2.1, abs=1e-14)
    assert gamma_two_log_survival(0.7, 3.0) == pytest.approx(math.log(3.1) - 2.1, abs=1e-14)


def test_mixed_race_constant() -> None:
    """The race of an exponential clock with rate 2 and a Weibull clock with shape 2 and scale 1 at t 0.7."""
    weibull_log_density = math.log(2.0 * 0.7) - 0.7**2
    exponential_log_survival = -2.0 * 0.7
    assert weibull_log_density + exponential_log_survival == pytest.approx(math.log(1.4) - 0.49 - 1.4, abs=1e-15)
    exponential_log_density = math.log(2.0) - 2.0 * 0.7
    weibull_log_survival = -(0.7**2)
    assert exponential_log_density + weibull_log_survival == pytest.approx(math.log(2.0) - 1.4 - 0.49, abs=1e-15)
