---
title: "Distances between patterns"
description: "Squared Euclidean, Mahalanobis, and cross-validated Mahalanobis distances between condition patterns, for representational similarity analysis."
---

A comparison of conditions needs the distance between the patterns that they evoke, with the noise in the channels taken into account. Representational similarity analysis compares a model with a recording through the distances between the patterns evoked by each pair of conditions ([Kriegeskorte et al., 2008, "The Representational Dissimilarity Matrix"](https://doi.org/10.3389/neuro.06.004.2008)). This module defines three such distances and the inner product on the channels that they share.

Let $x$ and $y$ be two patterns over the same channels and $d = x - y$. The squared Euclidean distance $d^{\mathsf T} d$ gives every channel equal weight. If the noise has covariance $S$, the squared Mahalanobis distance

$$d^{\mathsf T} S^{-1} d$$

gives less weight to channels that are noisy and accounts for noise that channels share.

Both distances are biased upward when the patterns are estimates. Noise adds to the squared difference, so two conditions with the same true pattern have a positive expected distance. The cross-validated Mahalanobis distance removes this bias by estimating the difference twice, from independent parts of the data ([Walther et al., 2016, "Crossvalidation", Eq. 9](https://doi.org/10.1016/j.neuroimage.2015.12.012)),

$$d_1^{\mathsf T} S^{-1} d_2.$$

If the errors in $d_1$ and $d_2$ are independent with mean zero, then for a fixed $S$ its expected value is the squared Mahalanobis distance between the true patterns. An individual estimate can thus be negative.

## The three distances and the channel metric

The block below defines the three distances as functions over a static number of channels. `euclidean_squared` and `mahalanobis_squared` take the two patterns, whereas `crossnobis` takes the two estimated differences $d_1$ and $d_2$, which the client computes from its own partition of the data. Each function has the empty effect row, and the type checker establishes that the patterns and the covariance agree on the number of channels.

The two Mahalanobis functions solve a linear system in `covariance` and do not check that it is symmetric or positive definite, and so the client must pass a nonsingular noise covariance.

The three distances are values of one inner product on the channels, $\langle a, b \rangle_M = a^{\mathsf T} M b$, with $M = I$ for the Euclidean distance and $M = S^{-1}$ for the other two. A squared distance is $\langle d, d \rangle_M$ and the cross-validated distance is $\langle d_1, d_2 \rangle_M$.

`ChannelMetric` is the signature of such an inner product, with a type of parameters indexed by the number of channels and the one operation `inner`. Its instances are `Euclidean`, which has no parameters, and `Whitened`, which takes the noise covariance as its parameter and solves a linear system in it. `squared_distance` is written once against the signature: `euclidean_squared` and `mahalanobis_squared` call it at `Euclidean` and at `Whitened`, and `crossnobis` calls `Whitened.inner` on the two differences.

```qvr
export signature ChannelMetric
    family Parameters[Channel : Nat] : Type
    define inner[Channel : Nat](p : Parameters[Channel], a : Real[Fin Channel], b : Real[Fin Channel]) : Real !{}

export module Euclidean : ChannelMetric
    export family Parameters[Channel : Nat] : Type = Unit
    export define inner[Channel : Nat](p : Parameters[Channel], a : Real[Fin Channel], b : Real[Fin Channel]) : Real !{} =
        return sum(a * b)

export module Whitened : ChannelMetric
    export family Parameters[Channel : Nat] : Type = Real[Fin Channel, Fin Channel]
    export define inner[Channel : Nat](p : Parameters[Channel], a : Real[Fin Channel], b : Real[Fin Channel]) : Real !{} =
        return sum(a * solve(p, b))

export define squared_distance[Channel : Nat](module G : ChannelMetric, p : G.Parameters[Channel], x : Real[Fin Channel], y : Real[Fin Channel]) : Real !{} =
    let difference = x - y
    G.inner[Channel](p, difference, difference)

export define euclidean_squared[Channel : Nat](x : Real[Fin Channel], y : Real[Fin Channel]) : Real !{} =
    squared_distance[Channel](Euclidean, unit, x, y)

export define mahalanobis_squared[Channel : Nat](
    x : Real[Fin Channel], y : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real !{} =
    squared_distance[Channel](Whitened, covariance, x, y)

export define crossnobis[Channel : Nat](
    first : Real[Fin Channel], second : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real !{} =
    Whitened.inner[Channel](covariance, first, second)
```

## Example

For $d = (2, 3)$ and $S = \operatorname{diag}(2, 3)$, the squared Euclidean distance is $4 + 9 = 13$ and the squared Mahalanobis distance is $4/2 + 9/3 = 5$. With no noise, the two estimates of the difference agree, and the cross-validated distance is also 5.

The first test checks the first value by exact equality and the other two to an absolute tolerance of $10^{-12}$. Since the covariance is diagonal and the two differences are equal, the test illustrates the three formulas on one input.

The second test takes the correlated noise covariance $\begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$ and the distinct differences $d_1 = (1, 0)$ and $d_2 = (0, 1)$. The squared Mahalanobis distance of $d_1$ is $2/3$, and the cross-validated estimate from $d_1$ and $d_2$ is $-1/3$, a negative value that only an estimate from distinct partitions can take. Both are compared to within $10^{-12}$.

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

## Laws of the distances

The properties below state how the three distances relate. Each runs on 40 generated cases of patterns over three channels, with the covariance $AA^{\mathsf T} + I$ for a generated matrix $A$, which is symmetric and positive definite. The comparisons are to within $10^{-10}$ relative to the size of the distances.

In the first property, the Mahalanobis distance under the identity covariance is the Euclidean one, and under the generated covariance it is symmetric in the two patterns, nonnegative, and exactly zero from a pattern to itself. In the second, the cross-validated distance of a difference with itself is its Mahalanobis distance from zero, and it is symmetric in the two partitions under the generated covariance, which is symmetric.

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

The last property states the laws of an inner product once against `ChannelMetric` and checks them for both instances: symmetry, $\langle a, b \rangle = \langle b, a \rangle$, linearity in the second argument, and a squared distance that is nonnegative and zero from a pattern to itself. Linearity is checked at one combination of two generated patterns.

These laws hold of any symmetric positive semidefinite $M$, and so the property also checks a law that ties `Whitened` to the inverse of its covariance. With the Cholesky factorization $S = LL^{\mathsf T}$, the inner product of `Whitened` on $a$ and $b$ is that of `Euclidean` on $L^{-1}a$ and $L^{-1}b$, and at the identity covariance the two instances agree.

```qvr
define inner_laws[Channel : Nat](module G : ChannelMetric, p : G.Parameters[Channel], a : Real[Fin Channel], b : Real[Fin Channel], c : Real[Fin Channel]) : Bool !{} =
    let ab <- G.inner[Channel](p, a, b)
    let ba <- G.inner[Channel](p, b, a)
    let ac <- G.inner[Channel](p, a, c)
    let combined <- G.inner[Channel](p, a, 2.0 * b - c)
    let distance <- squared_distance[Channel](G, p, a, b)
    let same <- squared_distance[Channel](G, p, a, a)
    let size = 1.0 + abs(ab) + abs(ac) + distance
    return abs(ab - ba) <= 1e-10 * size && abs(combined - (2.0 * ab - ac)) <= 1e-10 * size && distance >= 0.0 && same == 0.0

define both_metrics(a : Real[Fin 3], b : Real[Fin 3], c : Real[Fin 3], root : Real[Fin 3, Fin 3]) : Bool !{} =
    let covariance = matmul(root, transpose(root)) + [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let plain <- inner_laws[3](Euclidean, unit, a, b, c)
    let whitened <- inner_laws[3](Whitened, covariance, a, b, c)
    let pinned <- whitening_agrees(a, b, covariance)
    return plain && whitened && pinned

# The law that pins the whitened metric to the inverse covariance: with
# C = L L^T, the whitened inner product of a and b is the Euclidean inner
# product of L^-1 a and L^-1 b, and at the identity the two metrics agree.
define whitening_agrees(a : Real[Fin 3], b : Real[Fin 3], covariance : Real[Fin 3, Fin 3]) : Bool !{} =
    let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let lower = cholesky(covariance)
    let unwhiten = triangular_solve(lower, identity, lower=true)
    let white_a = matmul(unwhiten, a)
    let white_b = matmul(unwhiten, b)
    let whitened <- Whitened.inner[3](covariance, a, b)
    let euclidean <- Euclidean.inner[3](unit, white_a, white_b)
    let at_identity <- Whitened.inner[3](identity, a, b)
    let plain <- Euclidean.inner[3](unit, a, b)
    let size = 1.0 + sum(abs(a)) * sum(abs(b))
    return abs(whitened - euclidean) <= 1e-10 * size && abs(at_identity - plain) <= 1e-10 * size

property "each channel metric is a symmetric bilinear form with nonnegative squared distances, and the whitened one whitens" [numbers=float64, cases=40, seed=43, size=3] forall (a : Real[Fin 3], b : Real[Fin 3], c : Real[Fin 3], root : Real[Fin 3, Fin 3]) =
    expect both_metrics(a, b, c, root)
```

## References

- Kriegeskorte, N., Mur, M., & Bandettini, P. A. (2008). Representational similarity analysis – connecting the branches of systems neuroscience. *Frontiers in Systems Neuroscience*, 2, 4. [doi:10.3389/neuro.06.004.2008](https://doi.org/10.3389/neuro.06.004.2008)
- Walther, A., Nili, H., Ejaz, N., Alink, A., Kriegeskorte, N., & Diedrichsen, J. (2016). Reliability of dissimilarity measures for multi-voxel pattern analysis. *NeuroImage*, 137, 188–200. [doi:10.1016/j.neuroimage.2015.12.012](https://doi.org/10.1016/j.neuroimage.2015.12.012)
