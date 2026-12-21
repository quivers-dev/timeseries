---
title: "When two designs predict the same means"
description: "Compares the column spaces of two predictor sets under shared controls by numerical rank, before any data are collected."
---

Two hypotheses that lead to different predictors may still be indistinguishable by any data. Two sets of predictors may make the same predictions about the data once their coefficients are free to vary, and no experiment with that design can then decide between the hypotheses on the basis of fitted means. This module checks for this situation from the predictors alone, before any data are collected or fit.

## Equality of column spaces

Let $X$ and $Y$ be two sets of predictors for the same $n$ observations, and let $C$ contain the controls that both models include. The means that a regression can produce are the linear combinations of its columns, so the two models can produce the same means exactly when

$$
\operatorname{col}\,[C\ X]=\operatorname{col}\,[C\ Y].
$$

Both spaces are contained in $\operatorname{col}\,[C\ X\ Y]$. They are thus equal if and only if

$$\operatorname{rank}\,[C\ X] = \operatorname{rank}\,[C\ Y] = \operatorname{rank}\,[C\ X\ Y].$$

If the two models also assume the same noise, then they assign the same probability to every data set under corresponding coefficients. Priors on the coefficients can still distinguish them.

## Numerical rank

The nonzero eigenvalues of $DD^{\mathsf T}$ are the squares of the singular values of $D$, and $DD^{\mathsf T}$ has a row and column for each observation whatever the number of predictors. The module thus counts the eigenvalues of

$$CC^{\mathsf T} + XX^{\mathsf T}, \qquad CC^{\mathsf T} + YY^{\mathsf T}, \qquad CC^{\mathsf T} + XX^{\mathsf T} + YY^{\mathsf T}$$

that strictly exceed the square of `tolerance`. The tolerance is an absolute bound on the singular values, so its appropriate value depends on the scale of the predictors.

Forming the products squares the condition number and so loses precision. In double precision, singular values smaller than about $10^{-8}$ times the largest cannot be told from zero, and a tolerance below that level counts rounding error as rank.

## The comparison and its contract

`linear_means[n, c, a, b](controls, left, right, tolerance)` takes $C$, $X$ and $Y$ as matrices with $n$ rows and returns a `Comparison` with the three ranks, in the order `left_rank` for $[C\ X]$, `right_rank` for $[C\ Y]$ and `joint_rank` for $[C\ X\ Y]$. Its field `equivalent` is true exactly when both of the first two equal the third.

The function returns `Err(InvalidTolerance)`, the one constructor of this module's `Problem`, when the tolerance is not positive, when its square is not finite, or when its square underflows to zero. It does not check that the predictors are finite.

The block below ends with a worked example in which every model includes an intercept. The predictor $(3, 1, 1)$ equals $1 + 2\,(1, 0, 0)$, so it spans the same space as $(1, 0, 0)$ once the intercept is included, while $(0, 1, 0)$ does not. With a tolerance of $10^{-6}$, the test expects the first comparison to be equivalent with joint rank 2 and the second not to be, with joint rank 3.

```qvr
import std.data as D
import std.math as Math

export family Problem : Type deriving (Eq)
    constructor InvalidTolerance : Problem

export record Comparison {left_rank : Int, right_rank : Int, joint_rank : Int, equivalent : Bool}

define gram_rank[n : Nat](gram : Real[Fin n, Fin n], threshold : Real) : Int !{} =
    let spectrum = eigvalsh(gram)
    return sum(select(spectrum > threshold, 1, 0))

export define linear_means[n : Nat, c : Nat, a : Nat, b : Nat](controls : Real[Fin n, Fin c], left : Real[Fin n, Fin a], right : Real[Fin n, Fin b], tolerance : Real) : D.Result[Problem, Comparison] !{} =
    let cutoff = tolerance * tolerance
    let valid <- Math.finite(cutoff)
    if not valid || tolerance <= 0.0 || cutoff == 0.0 then
        return D.Err(InvalidTolerance)
    else
        let shared = matmul(controls, transpose(controls))
        let first = matmul(left, transpose(left))
        let second = matmul(right, transpose(right))
        let x <- gram_rank[n](shared + first, cutoff)
        let y <- gram_rank[n](shared + second, cutoff)
        let joint <- gram_rank[n](shared + first + second, cutoff)
        return D.Ok({left_rank = x, right_rank = y, joint_rank = joint, equivalent = x == joint && y == joint})

define compares() : Bool !{} =
    let controls = [[1.0], [1.0], [1.0]]
    let first = [[1.0], [0.0], [0.0]]
    let changed_basis = [[3.0], [1.0], [1.0]]
    let different = [[0.0], [1.0], [0.0]]
    let equal <- linear_means[3, 1, 1, 1](controls, first, changed_basis, 1e-6)
    let unequal <- linear_means[3, 1, 1, 1](controls, first, different, 1e-6)
    case (equal, unequal)
        (D.Ok(same), D.Ok(other)) =>
            return same.equivalent && same.joint_rank == 2 && not other.equivalent && other.joint_rank == 3
        _ =>
            return false

test "reparameterizing a link preserves its fitted means under shared controls" [numbers=float64] =
    expect compares()
```
