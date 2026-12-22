"""Check scores and derivatives against independent PyTorch computations.

The mixture is compared with ``torch.logsumexp``, including two alternatives
with equal terms, where each must receive half of the derivative, and with
exact sums of exponentials computed by ``math.fsum``. The AR(1) scores, with
zero and nonzero means, are compared with the Gaussian density of the observed
samples under the stationary covariance, which integrates out every missing
sample.
"""

from math import exp, fsum, inf, log, pi
from pathlib import Path

import pytest
import torch
from quivers.continuous import TensorBackend
from quivers.dsl import loads
from quivers.packages.workspace import Workspace, package_build
from quivers.qiec import invoke_entry
from quivers.qiec.numbers import NumberDomain

# The package's own build gives its module root, the `source` directory of
# qvr.toml, and the roots of any non-builtin dependency.
_BUILD = package_build(Workspace(Path(__file__).resolve().parents[1]))
_ROOTS = (
    _BUILD.root.module_root(),
    *(package.module_root() for package in _BUILD.packages if package.source != "builtin"),
)
_NUMBERS = NumberDomain(real="float64")
# The weights of the package's programs are differentiated, so the entries run under the tensor backend.
_BACKEND = TensorBackend()


# The entries unwrap each result to its value, or to NaN with a problem code.
_ENTRIES = """
import observation as O
import observation.series as S
import std.data as D
import std.math as Math

define unwrap(result : D.Result[O.Problem, Real]) : Real[Fin 2] !{} =
    case result
        D.Ok(value) =>
            return [0.0, value]
        D.Err(_) =>
            let undefined <- Math.nan()
            return [1.0, undefined]

export define mixture[m : Nat](w : Real[Fin m], y : Real[Fin m]) : Real[Fin 2] !{} =
    let result <- O.mixture[m](w, y)
    unwrap(result)

export define gaussian_ar1[n : Nat](x : Real[Fin n], mean : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], sd : Real, rho : Real) : Real[Fin 2] !{} =
    let result <- S.gaussian_ar1[n](x, mean, observed, first, sd, rho)
    unwrap(result)
"""


@pytest.fixture(scope="module")
def entries():
    return loads(_ENTRIES, roots=_ROOTS).qiec


def _value(run) -> torch.Tensor:
    status, value = run.value
    assert float(status.detach()) == 0.0, "the computation reported a problem"
    return value


@pytest.mark.parametrize(
    ("weights", "likelihoods"),
    [
        ([log(3.0), 0.0], [log(0.2), log(0.8)]),
        ([1000.0, 1000.0], [log(0.09), log(0.09)]),
        ([0.0, 0.0], [-1.5, -1.5]),
        ([0.0, float("-inf")], [-1.0, 0.0]),
        ([0.5, -0.25, 2.0], [-3.0, -0.5, -7.0]),
    ],
)
def test_mixture_matches_logsumexp(entries, weights, likelihoods) -> None:
    w = torch.tensor(weights, dtype=torch.float64, requires_grad=True)
    y = torch.tensor(likelihoods, dtype=torch.float64, requires_grad=True)
    result = invoke_entry(entries, "mixture", (w, y), static_arguments=(f"m={len(weights)}",), numbers=_NUMBERS, distributions=_BACKEND)
    got = _value(result)
    expected = torch.logsumexp(w + y, 0) - torch.logsumexp(w, 0)
    torch.testing.assert_close(got, expected, atol=1e-12, rtol=1e-12)
    got_gradients = torch.autograd.grad(got, (w, y))
    expected_gradients = torch.autograd.grad(expected, (w, y))
    torch.testing.assert_close(got_gradients, expected_gradients, atol=1e-12, rtol=1e-12)


def test_tied_alternatives_share_the_derivative(entries) -> None:
    w = torch.tensor([1000.0, 1000.0], dtype=torch.float64, requires_grad=True)
    y = torch.tensor([log(0.09), log(0.09)], dtype=torch.float64, requires_grad=True)
    got = _value(invoke_entry(entries, "mixture", (w, y), static_arguments=("m=2",), numbers=_NUMBERS, distributions=_BACKEND))
    weight_gradient, likelihood_gradient = torch.autograd.grad(got, (w, y))
    torch.testing.assert_close(likelihood_gradient, torch.tensor([0.5, 0.5], dtype=torch.float64), atol=1e-12, rtol=0.0)
    torch.testing.assert_close(weight_gradient, torch.zeros(2, dtype=torch.float64), atol=1e-12, rtol=0.0)


def _reference_mixture(weights: list[float], likelihoods: list[float]) -> tuple[float, list[float], list[float]]:
    """Return the mixture score and its derivatives from exact sums of exponentials.

    The log weights and the joint terms are each shifted by their largest
    finite entry before exponentiating, so that no sum overflows.

    Parameters
    ----------
    weights : list[float]
        The log weight of each alternative.
    likelihoods : list[float]
        The log likelihood of the response under each alternative.

    Returns
    -------
    tuple[float, list[float], list[float]]
        The score, its derivative in each log weight, and its derivative in
        each log likelihood.
    """
    joint = [w + y for w, y in zip(weights, likelihoods, strict=True)]
    weight_shift = max(weights)
    joint_shift = max(joint)
    prior = [exp(w - weight_shift) for w in weights]
    posterior = [exp(t - joint_shift) for t in joint]
    prior_total = fsum(prior)
    posterior_total = fsum(posterior)
    score = joint_shift + log(posterior_total) - weight_shift - log(prior_total)
    likelihood_gradient = [p / posterior_total for p in posterior]
    weight_gradient = [p / posterior_total - q / prior_total for p, q in zip(posterior, prior, strict=True)]
    return score, weight_gradient, likelihood_gradient


@pytest.mark.parametrize(
    ("weights", "likelihoods", "closed_form"),
    [
        ([log(3.0), 0.0], [log(0.2), log(0.8)], log(0.35)),
        ([1000.0, 1000.0], [log(0.09), log(0.09)], log(0.09)),
        ([0.0, 0.0], [-1.5, -1.5], -1.5),
        ([0.0, -inf], [-1.0, 0.0], -1.0),
        ([0.5, -0.25, 2.0], [-3.0, -0.5, -7.0], None),
    ],
)
def test_mixture_matches_exact_sums(entries, weights, likelihoods, closed_form) -> None:
    w = torch.tensor(weights, dtype=torch.float64, requires_grad=True)
    y = torch.tensor(likelihoods, dtype=torch.float64, requires_grad=True)
    result = invoke_entry(entries, "mixture", (w, y), static_arguments=(f"m={len(weights)}",), numbers=_NUMBERS, distributions=_BACKEND)
    got = _value(result)
    score, weight_gradient, likelihood_gradient = _reference_mixture(weights, likelihoods)
    if closed_form is not None:
        assert abs(score - closed_form) < 1e-12
    torch.testing.assert_close(got, torch.tensor(score, dtype=torch.float64), atol=1e-12, rtol=1e-12)
    got_weight, got_likelihood = torch.autograd.grad(got, (w, y))
    torch.testing.assert_close(got_weight, torch.tensor(weight_gradient, dtype=torch.float64), atol=1e-12, rtol=1e-12)
    torch.testing.assert_close(
        got_likelihood, torch.tensor(likelihood_gradient, dtype=torch.float64), atol=1e-12, rtol=1e-12
    )


def _segments(first: list[bool]) -> list[tuple[int, int]]:
    ends = [i for i in range(1, len(first)) if first[i]] + [len(first)]
    return list(zip([0, *ends[:-1]], ends, strict=True))


def _dense(x, observed, first, sd, rho):
    """Integrate out missing samples by selecting the observed covariance."""
    total = sd.new_zeros(())
    for i, j in _segments(first.tolist()):
        (indices,) = observed[i:j].nonzero(as_tuple=True)
        if len(indices):
            distance = (indices[:, None] - indices[None, :]).abs()
            covariance = (sd.square() / (1 - rho.square())) * rho.pow(distance)
            values = x[i:j][indices]
            total = total - 0.5 * (
                len(indices) * log(2 * pi) + torch.logdet(covariance) + values @ torch.linalg.solve(covariance, values)
            )
    return total


@pytest.mark.parametrize(
    ("mask", "flags", "coefficient", "values"),
    [
        ("1", "1", 0.5, [2.0]),
        ("101", "100", 0.5, [2.0, float("nan"), 0.5]),
        ("1011", "1010", 0.5, [2.0, 5.0, 0.5, -0.2]),
        ("10011", "11000", -0.4, [1.0, 2.0, 3.0, 4.0, 5.0]),
        ("001011", "101000", -0.8, [0.0, 1.0, 3.0, 0.0, 0.2, -2.0]),
    ],
)
def test_gaussian_ar1_matches_the_dense_covariance(entries, mask, flags, coefficient, values) -> None:
    n = len(mask)
    x = torch.tensor(values, dtype=torch.float64, requires_grad=True)
    mean = torch.zeros(n, dtype=torch.float64)
    observed = torch.tensor([c == "1" for c in mask])
    first = torch.tensor([c == "1" for c in flags])
    sd = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)
    rho = torch.tensor(coefficient, dtype=torch.float64, requires_grad=True)
    result = invoke_entry(
        entries, "gaussian_ar1", (x, mean, observed, first, sd, rho), static_arguments=(f"n={n}",), numbers=_NUMBERS, distributions=_BACKEND
    )
    got = _value(result)
    expected = _dense(x, observed, first, sd, rho)
    torch.testing.assert_close(got, expected, atol=1e-12, rtol=1e-12)
    got_gradients = torch.autograd.grad(got, (x, sd, rho), allow_unused=True)
    expected_gradients = torch.autograd.grad(expected, (x, sd, rho), allow_unused=True)
    for a, b, variable in zip(got_gradients, expected_gradients, (x, sd, rho), strict=True):
        a = torch.zeros_like(variable) if a is None else a
        b = torch.zeros_like(variable) if b is None else b
        torch.testing.assert_close(torch.nan_to_num(a), torch.nan_to_num(b), atol=1e-12, rtol=1e-12)


@pytest.mark.parametrize(
    ("mask", "flags", "coefficient", "values", "means"),
    [
        ("1011", "1010", 0.5, [2.0, float("nan"), 0.5, -0.2], [0.3, -1.0, 0.25, 0.1]),
        ("10011", "11000", -0.4, [1.0, 2.0, 3.0, 4.0, 5.0], [0.5, 0.5, -0.5, 1.0, 2.0]),
    ],
)
def test_gaussian_ar1_with_a_mean_matches_the_dense_covariance(entries, mask, flags, coefficient, values, means) -> None:
    n = len(mask)
    x = torch.tensor(values, dtype=torch.float64, requires_grad=True)
    mean = torch.tensor(means, dtype=torch.float64, requires_grad=True)
    observed = torch.tensor([c == "1" for c in mask])
    first = torch.tensor([c == "1" for c in flags])
    sd = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)
    rho = torch.tensor(coefficient, dtype=torch.float64, requires_grad=True)
    result = invoke_entry(
        entries, "gaussian_ar1", (x, mean, observed, first, sd, rho), static_arguments=(f"n={n}",), numbers=_NUMBERS, distributions=_BACKEND
    )
    got = _value(result)
    expected = _dense(x - mean, observed, first, sd, rho)
    torch.testing.assert_close(got, expected, atol=1e-12, rtol=1e-12)
    variables = (x, mean, sd, rho)
    got_gradients = torch.autograd.grad(got, variables, allow_unused=True)
    expected_gradients = torch.autograd.grad(expected, variables, allow_unused=True)
    for a, b, variable in zip(got_gradients, expected_gradients, variables, strict=True):
        a = torch.zeros_like(variable) if a is None else a
        b = torch.zeros_like(variable) if b is None else b
        torch.testing.assert_close(torch.nan_to_num(a), torch.nan_to_num(b), atol=1e-12, rtol=1e-12)
