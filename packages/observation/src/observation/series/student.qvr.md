---
title: "Student innovations"
description: "A Student law for the standardized prediction errors of any Gaussian series noise model, around its one-step predictions."
---

Artifacts give recordings more extreme values than a normal law allows, and a Gaussian noise model then lets a few samples dominate the fit. `Student(E)` takes the prediction errors $e_i = r_i - m_i$ and scales $s_i = \sqrt{V_i}$ of a base model `E`, which must implement `GaussianSeriesNoise` of [the interface](interface.qvr.md), and gives each standardized error a Student law with $\nu$ degrees of freedom,

$$\log p(r) = \sum_{i\ \text{observed}} \big[\log t_\nu(e_i / s_i) - \log s_i\big].$$

Its parameters are valid when those of the base model are and $\nu$ is positive and finite. As $\nu$ grows, the score approaches that of the base model. For any fixed pattern of missing samples, the prediction errors are a triangular transformation of the observed residuals, so the score is a normalized density. For a fully observed AR(1) series, it is the density of the process with Student innovations, started from a Student law with the stationary scale.

With missing samples, the predictions are still those of the Gaussian base model. For a Student AR(1) process, the law obtained by propagating across a gap is not the one that this recursion assumes, and so the masked densities are not marginals of one joint law. Thus `Student(E)` implements the signature `SeriesNoise` alone. It defines no `predictions`, so it cannot be passed to `conditional_log_density`, whose module argument must implement `GaussianSeriesNoise`, and conditional scoring would require a separate computation.

The quantity $s_i$ is the scale of the Student law. The standard deviation of the error is $s_i \sqrt{\nu/(\nu - 2)}$ for $\nu > 2$ and is infinite or undefined otherwise.

The block below defines the law and the functor. The program `student_law` observes a row of residuals under the `StudentT` family, with a location, a scale and a weight for each residual, so that the density and its normalizing constant are those of that family. `Student(E).law` reads the location and the scale of each sample from `E.predictions`, gives a recorded sample weight one and a missing one weight zero, and runs `student_law`. At parameters that `valid` refuses it runs `refused_law` of the interface, whose weight is $-\infty$.

```qvr
import observation.series.interface (GaussianSeriesNoise, Iid, log_density, positive_sd, refused_law)
import std.math as Math

program student_law[Row : Nat](residual : Real[Fin Row], weight : Real[Fin Row], center : Real[Fin Row], spread : Real[Fin Row], df : Real) : Row -> Real 1
    observe residual : Row <- StudentT(df=df, loc=center, scale=spread) [weights=weight]
    return residual

export student_law

export module Student(E : GaussianSeriesNoise)
    export family Parameters : Type = {base : E.Parameters, df : Real}

    export define valid(p : Parameters) : Bool !{} =
        let base_ok <- E.valid(p.base)
        let df_ok <- positive_sd(p.df)
        return base_ok && df_ok

    # Each recorded residual is a Student variate around the base model's
    # one-step prediction, with the predicted deviation as its scale.
    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        let base_ok <- E.valid(p.base)
        let df_ok <- positive_sd(p.df)
        if base_ok && df_ok then
            let present = select(observed, residual, 0.0)
            let moments <- E.predictions[n](p.base, present, observed, first)
            let center = for i : Fin n. moments[i, 0]
            let spread = for i : Fin n. moments[i, 1]
            student_law[n](present, select(observed, 1.0, 0.0), center, spread, p.df)
        else
            refused_law[n](residual)
```

## Tests

The first test scores a series of three residuals, the second of which is missing, under `Student(Iid)` with a base scale of 2. At $\nu = 1$ the law is Cauchy and at $\nu = 3$ the density has a closed form, and the test compares both scores with those forms to within $10^{-12}$. The second checks that `valid` accepts three degrees of freedom over a base scale of one, and that it refuses degrees of freedom that are zero, negative, infinite or not a number, and a base scale of zero.

The third test scores three observed residuals under `Student(Iid)` at two sets of parameters that `valid` refuses, one with zero degrees of freedom and one with a base scale of zero. It requires `log_density` to return $-\infty$ at each.

```qvr
module StudentIid = Student(Iid)

define moderate_df() : Bool !{} =
    let pi = 3.141592653589793
    let residual = [1.0, 7.0, -3.0]
    let observed = [true, false, true]
    let first = [true, false, false]
    let cauchy : StudentIid.Parameters = {base = 2.0, df = 1.0}
    let three : StudentIid.Parameters = {base = 2.0, df = 3.0}
    let a <- log_density[3](StudentIid, cauchy, residual, observed, first)
    let b <- log_density[3](StudentIid, three, residual, observed, first)
    let expected_a = (0.0 - log(pi) - log(2.0) - log1p(0.25)) + (0.0 - log(pi) - log(2.0) - log1p(2.25))
    let constant_three = log(2.0 / (pi * sqrt(3.0)))
    let expected_b = (constant_three - log(2.0) - 2.0 * log1p(0.25 / 3.0)) + (constant_three - log(2.0) - 2.0 * log1p(2.25 / 3.0))
    return abs(a - expected_a) < 1e-12 && abs(b - expected_b) < 1e-12

test "the Student score at one and three degrees of freedom matches the Cauchy and t3 densities" [numbers=float64] =
    expect moderate_df()

define df_validity() : Bool !{} =
    let infinity <- Math.inf()
    let undefined <- Math.nan()
    let good : StudentIid.Parameters = {base = 1.0, df = 3.0}
    let zero : StudentIid.Parameters = {base = 1.0, df = 0.0}
    let negative : StudentIid.Parameters = {base = 1.0, df = -2.0}
    let unbounded : StudentIid.Parameters = {base = 1.0, df = infinity}
    let missing : StudentIid.Parameters = {base = 1.0, df = undefined}
    let flat_base : StudentIid.Parameters = {base = 0.0, df = 3.0}
    let a <- StudentIid.valid(good)
    let b <- StudentIid.valid(zero)
    let c <- StudentIid.valid(negative)
    let d <- StudentIid.valid(unbounded)
    let e <- StudentIid.valid(missing)
    let f <- StudentIid.valid(flat_base)
    return a && not b && not c && not d && not e && not f

test "Student parameters need a valid base and positive finite degrees of freedom" [numbers=float64] =
    expect df_validity()

define refused_scores() : Bool !{} =
    let residual = [0.3, -1.2, 0.8]
    let observed = [true, true, true]
    let first = [true, false, false]
    let zero_df : StudentIid.Parameters = {base = 1.0, df = 0.0}
    let flat_base : StudentIid.Parameters = {base = 0.0, df = 3.0}
    let a <- log_density[3](StudentIid, zero_df, residual, observed, first)
    let b <- log_density[3](StudentIid, flat_base, residual, observed, first)
    let infinity <- Math.inf()
    return a == -infinity && b == -infinity

test "the Student log density is minus infinity at parameters that valid refuses" [numbers=float64] =
    expect refused_scores()
```
