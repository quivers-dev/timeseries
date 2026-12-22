---
title: "Distances between patterns"
description: "Squared Euclidean, Mahalanobis, and cross-validated Mahalanobis distances between condition patterns, for representational similarity analysis."
---

A comparison of conditions needs the distance between the patterns that they evoke, with the noise in the channels taken into account. Representational similarity analysis compares a model with a recording through the distances between the patterns evoked by each pair of conditions ([Kriegeskorte, Mur, & Bandettini, 2008](https://doi.org/10.3389/neuro.06.004.2008)). This module defines three such distances.

Let $x$ and $y$ be two patterns over the same channels and $d = x - y$. The squared Euclidean distance $d^{\mathsf T} d$ gives every channel equal weight. If the noise has covariance $S$, the squared Mahalanobis distance

$$d^{\mathsf T} S^{-1} d$$

gives less weight to channels that are noisy and accounts for noise that channels share.

Both distances are biased upward when the patterns are estimates. Noise adds to the squared difference, so two conditions with the same true pattern have a positive expected distance. The cross-validated Mahalanobis distance removes this bias by estimating the difference twice, from independent parts of the data ([Walther et al., 2016](https://doi.org/10.1016/j.neuroimage.2015.12.012)),

$$d_1^{\mathsf T} S^{-1} d_2.$$

If the errors in $d_1$ and $d_2$ are independent with mean zero, then for a fixed $S$ its expected value is the squared Mahalanobis distance between the true patterns. An individual estimate can thus be negative.

The block below defines the three functions over a static number of channels. `euclidean_squared` and `mahalanobis_squared` take the two patterns, whereas `crossnobis` takes the two estimated differences $d_1$ and $d_2$, which the client computes from its own partition of the data. The two Mahalanobis functions solve a linear system in `covariance` and do not check that it is symmetric or positive definite, so the client is responsible for supplying a nonsingular noise covariance.

```qvr
export define euclidean_squared[Channel : Nat](x : Real[Fin Channel], y : Real[Fin Channel]) : Real !{} =
    let difference = x - y
    return sum(difference * difference)

export define mahalanobis_squared[Channel : Nat](
    x : Real[Fin Channel], y : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real !{} =
    let difference = x - y
    return sum(difference * solve(covariance, difference))

export define crossnobis[Channel : Nat](
    first : Real[Fin Channel], second : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real !{} =
    return sum(first * solve(covariance, second))
```

## Example

For $d = (2, 3)$ and $S = \operatorname{diag}(2, 3)$, the squared Euclidean distance is $4 + 9 = 13$ and the squared Mahalanobis distance is $4/2 + 9/3 = 5$. With no noise, the two estimates of the difference agree, and the cross-validated distance is also 5.

The test checks the first value by exact equality and the other two to an absolute tolerance of $10^{-12}$. Since the covariance is diagonal and the two differences are equal, the test illustrates the three formulas on one input. A second test takes the correlated noise covariance $\begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$ and the distinct differences $d_1 = (1, 0)$ and $d_2 = (0, 1)$. The squared Mahalanobis distance of $d_1$ is $2/3$, and the cross-validated estimate from $d_1$ and $d_2$ is $-1/3$, a negative value that only an estimate from distinct partitions can take. Both are compared to within $10^{-12}$.

```qvr
define distances() : Bool !{} =
    let d = [2.0, 3.0]
    let zero = [0.0, 0.0]
    let covariance = [[2.0, 0.0], [0.0, 3.0]]
    let euclidean <- euclidean_squared[2](d, zero)
    let mahalanobis <- mahalanobis_squared[2](d, zero, covariance)
    let independent <- crossnobis[2](d, d, covariance)
    return euclidean == 13.0 && abs(mahalanobis - 5.0) < 1e-12 && abs(independent - 5.0) < 1e-12

define correlated_distances() : Bool !{} =
    let first = [1.0, 0.0]
    let second = [0.0, 1.0]
    let zero = [0.0, 0.0]
    let covariance = [[2.0, 1.0], [1.0, 2.0]]
    let mahalanobis <- mahalanobis_squared[2](first, zero, covariance)
    let cross <- crossnobis[2](first, second, covariance)
    return abs(mahalanobis - 2.0 / 3.0) < 1e-12 && abs(cross + 1.0 / 3.0) < 1e-12

test "noise-free partitions recover a known Mahalanobis distance" [numbers=float64] =
    expect distances()

test "a correlated noise covariance couples the channels and can give a negative estimate" [numbers=float64] =
    expect correlated_distances()
```

## References

- Kriegeskorte, N., Mur, M., & Bandettini, P. A. (2008). Representational similarity analysis – connecting the branches of systems neuroscience. *Frontiers in Systems Neuroscience*, 2. [doi:10.3389/neuro.06.004.2008](https://doi.org/10.3389/neuro.06.004.2008)
- Walther, A., Nili, H., Ejaz, N., Alink, A., Kriegeskorte, N., & Diedrichsen, J. (2016). Reliability of dissimilarity measures for multi-voxel pattern analysis. *NeuroImage*, 137, 188–200. [doi:10.1016/j.neuroimage.2015.12.012](https://doi.org/10.1016/j.neuroimage.2015.12.012)

## Laws of the distances

The properties below state how the three distances relate. The Mahalanobis distance under the identity is the Euclidean one, and it is symmetric and zero only on the diagonal pair. The cross-validated distance of a difference with itself is its Mahalanobis distance from zero, and it is symmetric in the two partitions under a symmetric covariance.

```qvr
define metric_laws(x : Real[Fin 3], y : Real[Fin 3], a : Real[Fin 3, Fin 3]) : Bool !{} =
    let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let covariance = matmul(a, transpose(a)) + identity
    let euclidean <- euclidean_squared[3](x, y)
    let plain <- mahalanobis_squared[3](x, y, identity)
    let forward <- mahalanobis_squared[3](x, y, covariance)
    let backward <- mahalanobis_squared[3](y, x, covariance)
    let same <- mahalanobis_squared[3](x, x, covariance)
    let size = 1.0 + euclidean + forward
    return abs(euclidean - plain) <= 1e-10 * size && abs(forward - backward) <= 1e-10 * size && same == 0.0 && forward >= 0.0

property "the Mahalanobis distance generalizes the Euclidean one and is a symmetric squared norm" [numbers=float64, cases=40, seed=37, size=3] forall (x : Real[Fin 3], y : Real[Fin 3], a : Real[Fin 3, Fin 3]) =
    expect metric_laws(x, y, a)

define cross_laws(first : Real[Fin 3], second : Real[Fin 3], a : Real[Fin 3, Fin 3]) : Bool !{} =
    let covariance = matmul(a, transpose(a)) + [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let zero = 0.0 * first
    let diagonal_pair <- crossnobis[3](first, first, covariance)
    let distance <- mahalanobis_squared[3](first, zero, covariance)
    let forward <- crossnobis[3](first, second, covariance)
    let backward <- crossnobis[3](second, first, covariance)
    let size = 1.0 + abs(distance) + abs(forward)
    return abs(diagonal_pair - distance) <= 1e-10 * size && abs(forward - backward) <= 1e-10 * size

property "the cross-validated distance agrees with the Mahalanobis distance on one partition and is symmetric" [numbers=float64, cases=40, seed=41, size=3] forall (first : Real[Fin 3], second : Real[Fin 3], a : Real[Fin 3, Fin 3]) =
    expect cross_laws(first, second, a)
```

