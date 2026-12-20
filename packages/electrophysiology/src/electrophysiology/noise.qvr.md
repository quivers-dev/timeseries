---
title: "Noise in retained sensor coordinates"
description: "A Gaussian log density for referenced or projected recordings, evaluated on an orthonormal basis of the directions that remain."
---

Referencing a recording to the average of its channels, or projecting an artifact out of it, removes one or more directions from the space of sensor values. The noise in the processed recording then has a singular covariance matrix, and a Gaussian density over all of the channels does not exist. This module defines the density on the directions that remain.

Let the columns of $U \in \mathbb{R}^{C \times K}$ be an orthonormal basis of those directions. The coordinates of the residual are $Z = (Y - \widehat{Y})\,U$, a matrix with $K < C$ columns. If the noise before processing is independent across channels with standard deviation $\sigma$, and the processing is an orthogonal projection, then the entries of $Z$ are also independent with standard deviation $\sigma$, and

$$\log p(Z) = -\frac{\lVert Z \rVert_F^2}{2\sigma^2} - T K \log\!\big(\sigma \sqrt{2\pi}\big).$$

Scoring the $C$ processed channels as though they were independent would instead count $TC$ observations where there are $TK$, and the estimate of $\sigma$ would be too small.

Another orthonormal basis for the same directions gives the same density. The basis must span the range of the processing that was applied to the data, and the prediction must have been processed in the same way. [`eeg.reference`](https://github.com/quivers-dev/timeseries/blob/main/packages/eeg/src/eeg/reference.qvr.md) constructs $U$ for the average reference. `coordinates` returns the projected values for use with another noise law, such as one of the models in [`observation.series`](https://github.com/quivers-dev/timeseries/blob/main/packages/observation/src/observation/series.qvr.md).

```qvr
export define coordinates[Time : Nat, Channel : Nat, Rank : Nat](
    values : Real[Fin Time, Fin Channel],
    basis : Real[Fin Channel, Fin Rank],
) : Real[Fin Time, Fin Rank] !{} =
    return matmul(values, basis)

export define referenced_gaussian[Time : Nat, Channel : Nat, Rank : Nat](
    observed : Real[Fin Time, Fin Channel],
    predicted : Real[Fin Time, Fin Channel],
    basis : Real[Fin Channel, Fin Rank],
    scale : Real,
) : Real !{} =
    let residual <- coordinates[Time, Channel, Rank](observed - predicted, basis)
    let standardized = residual / scale
    let per_time = sum(0.0 - 0.5 * standardized * standardized - log(scale) - 0.9189385332046727)
    return sum(per_time)
```

## Example

The average reference over two channels leaves the single direction $(1, -1)/\sqrt{2}$. The observation $(1, -1)$ has the coordinate $\sqrt{2}$, so with a zero prediction and $\sigma = 1$ its log density is $-1 - \log\sqrt{2\pi} \approx -1.9189$.

```qvr
define reference_score() : Real !{} =
    let inverse_root = 1.0 / sqrt(2.0)
    let result <- referenced_gaussian[1, 2, 1](
        [[1.0, -1.0]], [[0.0, 0.0]], [[inverse_root], [0.0 - inverse_root]], 1.0,
    )
    return result

test "referenced Gaussian uses one retained coordinate" [numbers=float64] =
    expect reference_score() == -1.9189385332046727 within 1e-12
```
