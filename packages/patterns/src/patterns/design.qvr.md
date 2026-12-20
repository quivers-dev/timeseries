---
title: "When two designs predict the same means"
description: "Compares the column spaces of two predictor sets under shared controls by numerical rank, before any data are collected."
---

Two hypotheses may lead to different predictors and still make the same predictions about the data, once the coefficients are free to vary. No experiment with that design can then decide between them. This module checks for this before any data are collected or fit.

## Equality of column spaces

Let $X$ and $Y$ be two sets of predictors for the same observations, and let $C$ contain the controls that both models include. The means that a regression can produce are the linear combinations of its columns, so the two models can produce the same means exactly when

$$
\operatorname{col}\,[C\ X]=\operatorname{col}\,[C\ Y].
$$

Both spaces are contained in $\operatorname{col}\,[C\ X\ Y]$. They are thus equal if and only if

$$\operatorname{rank}\,[C\ X] = \operatorname{rank}\,[C\ Y] = \operatorname{rank}\,[C\ X\ Y].$$

`linear_means` returns the three ranks and whether they agree. If the models also assume the same noise, then they assign the same probability to every data set, under corresponding coefficients. Priors on the coefficients can still distinguish them.

## Numerical rank

The nonzero eigenvalues of $DD^{\mathsf T}$ are the squares of the singular values of $D$, and $DD^{\mathsf T}$ has a row and column for each observation whatever the number of predictors. The module counts the eigenvalues of

$$CC^{\mathsf T} + XX^{\mathsf T}, \qquad CC^{\mathsf T} + YY^{\mathsf T}, \qquad CC^{\mathsf T} + XX^{\mathsf T} + YY^{\mathsf T}$$

that exceed the square of `tolerance`, which is an absolute bound on the singular values and depends on the scale of the predictors. Squaring loses precision. In double precision, singular values smaller than about $10^{-8}$ times the largest cannot be told from zero.

In the example, all models include an intercept. The predictor $(3, 1, 1)$ equals $1 + 2\,(1, 0, 0)$, so it is equivalent to $(1, 0, 0)$, while $(0, 1, 0)$ is not.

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
