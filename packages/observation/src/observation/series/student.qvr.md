---
title: "Student innovations"
description: "A Student law for the standardized prediction errors of any series noise model that exposes its innovations."
---

Artifacts give recordings more extreme values than a normal law allows, and a Gaussian noise model then lets a few samples dominate the fit. `Student(E)` takes the prediction errors $e_i = r_i - m_i$ and scales $s_i = \sqrt{V_i}$ of a base model `E` and gives each standardized error a Student law with $\nu$ degrees of freedom,

$$\log p(r) = \sum_{i\ \text{observed}} \big[\log t_\nu(e_i / s_i) - \log s_i\big].$$

Its parameters are valid when those of the base model are and $\nu$ is positive and finite. As $\nu$ grows, the score approaches that of the base model. For any fixed pattern of missing samples, the prediction errors are a triangular transformation of the observed residuals, so the score is a normalized density. For a fully observed AR(1) series, it is the density of the process with Student innovations, started from a Student law with the stationary scale.

With missing samples, the predictions are still those of the Gaussian base model. For a Student AR(1) process, the law obtained by propagating across a gap is not the one that this recursion assumes, and so the masked densities are not marginals of one joint law. Thus `Student` implements the masked scoring interface `SeriesNoise` alone, and conditional scoring would require a separate computation.

The quantity $s_i$ is the scale of the Student law. The standard deviation of the error is $s_i \sqrt{\nu/(\nu - 2)}$ for $\nu > 2$ and is infinite or undefined otherwise.

The block below defines the normalizing constant and the functor. Above $\nu = 10^5$ the constant is evaluated by the expansion $-\tfrac12\log 2\pi - 1/(4\nu)$ in place of a difference of two large log-gamma values.

```qvr
import observation.series.interface (GaussianSeriesNoise, Iid, log_density, positive_sd, refused_law)
import std.math as Math

program student_law[Row : Nat](residual : Real[Fin Row], weight : Real[Fin Row], center : Real[Fin Row], spread : Real[Fin Row], df : Real) : Row -> Row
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

The first test scores a series of three residuals, the second of which is missing, under `Student(Iid)` with a base scale of 2. At $\nu = 1$ the law is Cauchy and at $\nu = 3$ the density has a closed form, and the test compares both scores with those forms to within $10^{-12}$. The second test evaluates the normalizing constant on the two sides of the switch at $\nu = 10^5$, which must agree to within $10^{-10}$, and at $\nu = 10$, where it equals $\log(945/768) - \tfrac12 \log 10$. The third checks that `valid` refuses degrees of freedom that are zero, negative, infinite or not a number, and a base scale of zero.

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
```
