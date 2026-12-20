---
title: "Distances between patterns"
description: "Squared Euclidean, Mahalanobis, and cross-validated Mahalanobis distances between condition patterns, for representational similarity analysis."
---

Representational similarity analysis compares a model with a recording through the distances between the patterns evoked by each pair of conditions ([Kriegeskorte, 2008](https://doi.org/10.3389/neuro.06.004.2008)). This module gives three such distances.

Let $x$ and $y$ be two patterns over the same channels and $d = x - y$. The squared Euclidean distance $d^{\mathsf T} d$ gives every channel equal weight. If the noise has covariance $S$, the squared Mahalanobis distance

$$d^{\mathsf T} S^{-1} d$$

gives less weight to channels that are noisy and accounts for noise that channels share.

Both are biased when the patterns are estimates. Noise adds to the squared difference, so two conditions with the same true pattern have a positive expected distance. The cross-validated distance avoids this by estimating the difference twice, from independent parts of the data ([Walther et al., 2016](https://doi.org/10.1016/j.neuroimage.2015.12.012)),

$$d_1^{\mathsf T} S^{-1} d_2.$$

If the errors in $d_1$ and $d_2$ are independent with mean zero, then its expected value is the squared Mahalanobis distance between the true patterns, for a fixed $S$. An individual estimate can thus be negative. `crossnobis` takes the two differences, not the patterns, as its arguments.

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

```qvr
define distances() : Bool !{} =
    let d = [2.0, 3.0]
    let zero = [0.0, 0.0]
    let covariance = [[2.0, 0.0], [0.0, 3.0]]
    let euclidean <- euclidean_squared[2](d, zero)
    let mahalanobis <- mahalanobis_squared[2](d, zero, covariance)
    let independent <- crossnobis[2](d, d, covariance)
    return euclidean == 13.0 && abs(mahalanobis - 5.0) < 1e-12 && abs(independent - 5.0) < 1e-12

test "noise-free partitions recover a known Mahalanobis distance" [numbers=float64] =
    expect distances()
```

## References

- Kriegeskorte, N. (2008). Representational similarity analysis – connecting the branches of systems neuroscience. *Frontiers in Systems Neuroscience*. [doi:10.3389/neuro.06.004.2008](https://doi.org/10.3389/neuro.06.004.2008)
- Walther, A., Nili, H., Ejaz, N., Alink, A., Kriegeskorte, N., & Diedrichsen, J. (2016). Reliability of dissimilarity measures for multi-voxel pattern analysis. *NeuroImage*, 137, 188–200. [doi:10.1016/j.neuroimage.2015.12.012](https://doi.org/10.1016/j.neuroimage.2015.12.012)
