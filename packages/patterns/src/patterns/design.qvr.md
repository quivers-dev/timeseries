---
title: "When two designs predict the same means"
description: "Compares the column spaces of two predictor sets under shared controls by numerical rank, before any data are collected."
---

Two hypotheses that lead to different predictors may still be indistinguishable by any data. Once their coefficients are free to vary, the two sets of predictors may make the same predictions about the data, and no experiment with that design can then decide between the hypotheses on the basis of fitted means. This module checks for this situation from the predictors alone, before any data are collected or fit.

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

that strictly exceed the square of `tolerance` times the largest eigenvalue, with the builtin `matrix_rank`. A singular value of a design thus counts when it exceeds `tolerance` times the largest, and so the tolerance is relative and does not depend on the scale of the predictors.

Forming the products squares the condition number and so loses precision. In double precision, singular values smaller than about $10^{-8}$ times the largest cannot be told from zero, and a tolerance below that level counts rounding error as rank.

## The comparison and its contract

`linear_means[n, c, a, b](controls, left, right, tolerance)` takes $C$, $X$ and $Y$ as matrices with $n$ rows and returns a `Comparison` with the three ranks, in the order `left_rank` for $[C\ X]$, `right_rank` for $[C\ Y]$ and `joint_rank` for $[C\ X\ Y]$. Its field `equivalent` is true exactly when both of the first two equal the third. The function has the empty effect row, and the type checker establishes that the three matrices have the same number of rows.

The function returns `Err(InvalidTolerance)`, the one constructor of this module's `Problem`, when the tolerance is not positive, when its square is not finite, or when its square underflows to zero. It does not check that the predictors are finite.

The block below defines the function and three tests, in each of which every model includes an intercept. In the first, the predictor $(3, 1, 1)$ equals $1 + 2\,(1, 0, 0)$, so it spans the same space as $(1, 0, 0)$ once the intercept is included, while $(0, 1, 0)$ does not. With a tolerance of $10^{-6}$, the test expects the first comparison to be equivalent with joint rank 2 and the second not to be, with joint rank 3.

The second test multiplies the intercept and the predictors $(1, 0, 0)$ and $(0, 1, 0)$ by $10^{-9}$. With the same tolerance of $10^{-6}$ it expects the ranks 2, 2 and 3 and a comparison that is not equivalent, as for the unscaled design.

The third test requires `InvalidTolerance` for the tolerances $0$, $-1$, a value that is not a number, $+\infty$, and $10^{-200}$, whose square underflows to zero. It also nests one design in the other. With an intercept, $(1, 0, 0, 0)$ spans a subspace of the two columns $(1, 0, 0, 0)$ and $(0, 1, 0, 0)$, so the comparison has ranks 2, 3 and 3 and is not equivalent, and with the two designs swapped it has ranks 3, 2 and 3 and is again not equivalent.

```qvr
import std.data as D
import std.math as Math

export family Problem : Type deriving (Eq)
    constructor InvalidTolerance : Problem

export record Comparison {left_rank : Int, right_rank : Int, joint_rank : Int, equivalent : Bool}

export define linear_means[n : Nat, c : Nat, a : Nat, b : Nat](controls : Real[Fin n, Fin c], left : Real[Fin n, Fin a], right : Real[Fin n, Fin b], tolerance : Real) : D.Result[Problem, Comparison] !{} =
    let cutoff = tolerance * tolerance
    let valid <- Math.finite(cutoff)
    if not valid || tolerance <= 0.0 || cutoff == 0.0 then
        return D.Err(InvalidTolerance)
    else
        let shared = matmul(controls, transpose(controls))
        let first = matmul(left, transpose(left))
        let second = matmul(right, transpose(right))
        let x = matrix_rank(shared + first, cutoff)
        let y = matrix_rank(shared + second, cutoff)
        let joint = matrix_rank(shared + first + second, cutoff)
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

define scale_free() : Bool !{} =
    let controls = [[1e-9], [1e-9], [1e-9]]
    let first = [[1e-9], [0.0], [0.0]]
    let different = [[0.0], [1e-9], [0.0]]
    let small <- linear_means[3, 1, 1, 1](controls, first, different, 1e-6)
    case small
        D.Ok(c) =>
            return c.left_rank == 2 && c.right_rank == 2 && c.joint_rank == 3 && not c.equivalent
        D.Err(_) =>
            return false

test "the ranks of a design do not change when every predictor is scaled down" [numbers=float64] =
    expect scale_free()

define refusals_and_ranks() : Bool !{} =
    let controls = [[1.0], [1.0], [1.0], [1.0]]
    let left = [[1.0], [0.0], [0.0], [0.0]]
    let right = [[1.0, 0.0], [0.0, 1.0], [0.0, 0.0], [0.0, 0.0]]
    let undefined <- Math.nan()
    let infinity <- Math.inf()
    let tolerances = [0.0, -1.0, undefined, infinity, 1e-200]
    let refused <- traverse(tolerances, t -> refuses(controls, left, right, t))
    let nested <- linear_means[4, 1, 1, 2](controls, left, right, 1e-6)
    let swapped <- linear_means[4, 1, 2, 1](controls, right, left, 1e-6)
    case (nested, swapped)
        (D.Ok(c), D.Ok(d)) =>
            return sum(select(refused, 0, 1)) == 0 && c.left_rank == 2 && c.right_rank == 3 && c.joint_rank == 3 && not c.equivalent && d.left_rank == 3 && d.right_rank == 2 && d.joint_rank == 3 && not d.equivalent
        _ =>
            return false
where
    define refuses(controls : Real[Fin 4, Fin 1], left : Real[Fin 4, Fin 1], right : Real[Fin 4, Fin 2], tolerance : Real) : Bool !{} =
        let result <- linear_means[4, 1, 1, 2](controls, left, right, tolerance)
        case result
            D.Err(InvalidTolerance) =>
                return true
            D.Ok(_) =>
                return false

test "a tolerance that is not positive or whose square is not a positive finite number is refused, and nested designs differ in rank" [numbers=float64] =
    expect refusals_and_ranks()
```
