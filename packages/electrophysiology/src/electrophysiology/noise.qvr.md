---
title: "Noise in retained sensor coordinates"
description: "A Gaussian log density for referenced or projected recordings, evaluated on an orthonormal basis of the directions that remain."
---

A recording from which a reference or a projection has removed a part must be scored with that removal taken into account. Referencing a recording to the average of its channels, or projecting an artifact out of it, removes one or more directions from the space of sensor values. The noise in the processed recording then has a singular covariance matrix, and a Gaussian density over all of the channels does not exist. This module defines the density on the directions that remain.

Let $C$ be the number of channels and $T$ the number of times, and let the columns of $U \in \mathbb{R}^{C \times K}$ be an orthonormal basis of the $K < C$ retained directions. For a recording $Y$ and a prediction $\widehat{Y}$, the coordinates of the residual are $Z = (Y - \widehat{Y})\,U$, a matrix with $T$ rows and $K$ columns. If the noise before processing is independent across channels with standard deviation $\sigma$, and the processing is an orthogonal projection, then the entries of $Z$ are also independent with standard deviation $\sigma$, and

$$\log p(Z) = -\frac{\lVert Z \rVert_F^2}{2\sigma^2} - T K \log\!\big(\sigma \sqrt{2\pi}\big).$$

Scoring the $C$ processed channels as though they were independent would instead count $TC$ observations where there are $TK$, and the maximum likelihood estimate of $\sigma$ would be too small by the factor $\sqrt{K/C}$.

Another orthonormal basis for the same directions gives the same density, since the change of basis is an orthogonal map of the coordinates and leaves $\lVert Z \rVert_F$ unchanged. The basis must span the range of the processing that was applied to the data, and the prediction must have been processed in the same way. [`eeg.reference`](https://github.com/quivers-dev/timeseries/blob/main/packages/eeg/src/eeg/reference.qvr.md) constructs $U$ for the average reference.

`coordinates` returns the product of `values` with `basis` for any two matrices of matching shape, and it has no failure case. It also gives the projected values for another noise law, such as one of the models in [`observation.series`](https://github.com/quivers-dev/timeseries/blob/main/packages/observation/src/observation/series.qvr.md).

The program `coordinate_law` states the density. It observes a matrix of coordinates, with a row for each time and a column for each retained direction, under independent normal laws with mean zero and standard deviation `scale`, and the log weight of that observation is $\log p(Z)$.

`referenced_gaussian` returns the log density above for `observed` $Y$, `predicted` $\widehat{Y}$, `basis` $U$ and `scale` $\sigma$, as the log weight of `coordinate_law` at the coordinates of the residual. The type checker establishes only that the shapes agree. The function returns `InvalidParameters` unless the scale is positive and finite and the columns of the basis are orthonormal, which it measures by requiring the absolute entries of $U^{\mathsf T} U - I$ to sum to at most $10^{-9}$. It does not check that $K < C$.

```qvr
import std.data as D
import std.math as Math
import electrophysiology.preprocess as P
import std.weights as weights

program coordinate_law[Time : Nat, Rank : Nat](coordinates : Real[Fin Time, Fin Rank], scale : Real) : Time -> Time
    let spread = scale
    observe coordinates : Time <- Normal(loc=0.0, scale=spread) [over=Rank]
    return coordinates

export coordinate_law

define coordinate_run[Time : Nat, Rank : Nat](coordinates : Real[Fin Time, Fin Rank], scale : Real) : Real[Fin Time, Fin Rank] * LogWeight !{} =
    handle score with weights.weigh in
        coordinate_law[Time, Rank](coordinates, scale)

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
) : D.Result[P.Problem, Real] !{} =
    let identity = diag(for k : Fin Rank. 1.0)
    let deviation = sum(sum(abs(matmul(transpose(basis), basis) - identity)))
    let bounded <- Math.finite(scale)
    if scale > 0.0 && bounded && deviation <= 1e-9 then
        let residual <- coordinates[Time, Channel, Rank](observed - predicted, basis)
        let run <- coordinate_run[Time, Rank](residual, scale)
        return D.Ok(weight_value(run[1]))
    else
        return D.Err(P.InvalidParameters)
```

## Example

The average reference over two channels leaves the single direction $(1, -1)/\sqrt{2}$. The observation $(1, -1)$ has the coordinate $\sqrt{2}$, so with a zero prediction and $\sigma = 1$ its log density is $-1 - \log\sqrt{2\pi} \approx -1.9189$. The first test compares the returned value with that number to within $10^{-12}$. Scoring both channels as independent would instead give $-1 - 2\log\sqrt{2\pi} \approx -2.8379$, and so the tolerance separates the two treatments.

The second test checks four refusals, which are a scale of zero, a negative scale, a basis column of length $\sqrt{2}$, and two unit columns with an inner product of $1/2$. The property then checks the invariance under a change of basis that is stated above. On 60 drawn cases, with the scale taken from $0.5$, $1$ and $3$, it scores the same data under the Helmert basis of three channels and under that basis rotated by a drawn angle, and it requires the two scores to agree to within $10^{-9}(1 + |s|)$ for a score $s$.

```qvr
define score(result : D.Result[P.Problem, Real]) : Real !{} =
    case result
        D.Ok(value) =>
            return value
        D.Err(_) =>
            let undefined <- Math.nan()
            return undefined

define reference_score() : Real !{} =
    let inverse_root = 1.0 / sqrt(2.0)
    let result <- referenced_gaussian[1, 2, 1](
        [[1.0, -1.0]], [[0.0, 0.0]], [[inverse_root], [0.0 - inverse_root]], 1.0,
    )
    score(result)

test "referenced Gaussian uses one retained coordinate" [numbers=float64] =
    expect reference_score() == -1.9189385332046727 within 1e-12

define refused(result : D.Result[P.Problem, Real]) : Bool !{} =
    case result
        D.Err(P.InvalidParameters) =>
            return true
        _ =>
            return false

define invalid_arguments() : Bool !{} =
    let inverse_root = 1.0 / sqrt(2.0)
    let retained = [[inverse_root], [0.0 - inverse_root]]
    let zero_scale <- referenced_gaussian[1, 2, 1]([[1.0, -1.0]], [[0.0, 0.0]], retained, 0.0)
    let negative_scale <- referenced_gaussian[1, 2, 1]([[1.0, -1.0]], [[0.0, 0.0]], retained, -1.0)
    let long_basis <- referenced_gaussian[1, 2, 1]([[1.0, -1.0]], [[0.0, 0.0]], [[1.0], [-1.0]], 1.0)
    let skew_basis <- referenced_gaussian[1, 3, 2]([[1.0, -1.0, 0.0]], [[0.0, 0.0, 0.0]], [[inverse_root, inverse_root], [0.0 - inverse_root, 0.0], [0.0, 0.0 - inverse_root]], 1.0)
    let r1 <- refused(zero_scale)
    let r2 <- refused(negative_scale)
    let r3 <- refused(long_basis)
    let r4 <- refused(skew_basis)
    return r1 && r2 && r3 && r4

test "a nonpositive scale or a basis that is not orthonormal is refused" [numbers=float64] =
    expect invalid_arguments()

define rotation_invariant(observed : Real[Fin 2, Fin 3], predicted : Real[Fin 2, Fin 3], angle : Real, scale : Real) : Bool !{} =
    let first = 1.0 / sqrt(2.0)
    let second = 1.0 / sqrt(6.0)
    let helmert = [[first, second], [0.0 - first, second], [0.0, -2.0 * second]]
    let rotation = [[cos(angle), 0.0 - sin(angle)], [sin(angle), cos(angle)]]
    let original <- referenced_gaussian[2, 3, 2](observed, predicted, helmert, scale)
    let rotated <- referenced_gaussian[2, 3, 2](observed, predicted, matmul(helmert, rotation), scale)
    let a <- score(original)
    let b <- score(rotated)
    return abs(a - b) <= 1e-9 * (1.0 + abs(a))

property "orthonormal bases of the same directions give the same score" [numbers=float64, cases=60, seed=19] forall (observed : Real[Fin 2, Fin 3], predicted : Real[Fin 2, Fin 3], angle : Real, scale : Real in [0.5, 1.0, 3.0]) =
    expect rotation_invariant(observed, predicted, angle, scale)
```
