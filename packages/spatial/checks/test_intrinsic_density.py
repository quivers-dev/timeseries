"""Independent value for the intrinsic-density test in `spatial.priors`.

The expected value is computed from the eigenvalues of the precision with
NumPy, following the density that Rue and Held (2005) give for a Gaussian
Markov random field whose precision is singular. It shares no code with the
projector and Gaussian law that the QVR test evaluates.
"""

import numpy as np
import pytest


def laplacian(edges: list[tuple[int, int, float]], size: int) -> np.ndarray:
    """Return the weighted graph Laplacian of a list of edges.

    Parameters
    ----------
    edges : list[tuple[int, int, float]]
        The edges as (first end, second end, weight).
    size : int
        The number of locations.

    Returns
    -------
    np.ndarray
        The matrix of degrees minus adjacency.
    """
    matrix = np.zeros((size, size))
    for first, second, weight in edges:
        matrix[first, first] += weight
        matrix[second, second] += weight
        matrix[first, second] -= weight
        matrix[second, first] -= weight
    return matrix


def intrinsic_log_density(precision: np.ndarray, field: np.ndarray, rank: int) -> float:
    """Return the log density of an intrinsic Gaussian Markov random field.

    Parameters
    ----------
    precision : np.ndarray
        The singular, positive semidefinite precision.
    field : np.ndarray
        The field at which to evaluate the density.
    rank : int
        The rank of the precision.

    Returns
    -------
    float
        The log of ``(2 pi)^(-rank/2) |Q|*^(1/2) exp(-x' Q x / 2)``, where
        ``|Q|*`` is the product of the ``rank`` largest eigenvalues.
    """
    eigenvalues = np.linalg.eigvalsh(precision)
    generalized = float(np.sum(np.log(eigenvalues[-rank:])))
    return -0.5 * rank * np.log(2.0 * np.pi) + 0.5 * generalized - 0.5 * float(field @ precision @ field)


def test_cycle_density() -> None:
    """Pin the intrinsic density on a connected graph with a cycle.

    The graph is a triangle with weights 1, 2 and 3 and a pendant edge of
    weight 0.5; it is connected, so the precision has rank three.
    """
    edges = [(0, 1, 1.0), (1, 2, 2.0), (0, 2, 3.0), (2, 3, 0.5)]
    precision = 1.5 * laplacian(edges, 4)
    field = np.array([0.3, -1.2, 0.8, 2.0])
    eigenvalues = np.linalg.eigvalsh(precision)
    assert abs(eigenvalues[0]) < 1e-12
    assert eigenvalues[1] > 0.5
    value = intrinsic_log_density(precision, field, 3)
    assert value == pytest.approx(-9.393096710772614, abs=1e-12)
