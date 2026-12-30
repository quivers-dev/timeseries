"""Independent values for the literals that the `convolution` tests assert.

The Erlang distribution function with an integer shape k and scale s is
1 - exp(-x/s) * sum_{j<k} (x/s)^j / j!, a finite sum that the standard library
evaluates without the regularized incomplete gamma function that the QVR
kernel calls.
"""

import math

ERLANG_SHAPE_2_AT_1 = 0.26424111765711533


def erlang_cdf(shape: int, scale: float, lag: float) -> float:
    """Return the Erlang distribution function by its finite sum.

    Parameters
    ----------
    shape : int
        The integer shape k.
    scale : float
        The scale s.
    lag : float
        The lag at which to evaluate it.

    Returns
    -------
    float
        The probability of a value at most `lag`, zero at a lag that is not positive.
    """
    if lag <= 0.0:
        return 0.0
    x = lag / scale
    return 1.0 - math.exp(-x) * sum(x**j / math.factorial(j) for j in range(shape))


def test_erlang_integral() -> None:
    """The integral of the shape-2, scale-1 Erlang kernel at 1 is 1 - 2/e."""
    assert abs(erlang_cdf(2, 1.0, 1.0) - ERLANG_SHAPE_2_AT_1) < 1e-15
    assert abs(1.0 - 2.0 / math.e - ERLANG_SHAPE_2_AT_1) < 1e-15
