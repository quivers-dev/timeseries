---
title: "Scores of recorded durations"
description: "The log likelihood of an exact, censored, or missing duration under any latency law, with shortcuts for log-normal times."
---

This module gives the log likelihood of a [recorded duration](../chronometry.qvr.md#recorded-durations) under a latency law. Let the law have density $f$ and cumulative distribution function $F$. The display below gives the contribution of each kind of record.

$$
\begin{array}{ll}
\texttt{Time}(t) & \log f(t)\\
\texttt{AtLeast}(t) & \log\,[1 - F(t)]\\
\texttt{AtMost}(t) & \log F(t)\\
\texttt{Between}(t, t') & \log\,[F(t') - F(t)]\\
\texttt{Missing} & 0.
\end{array}
$$

An exact time contributes a density, whose value depends on the unit of time, while a censored one contributes a probability, whose value does not. For a log-normal law, for instance, $\log f(t)$ includes the term $-\log t$ for the change of variables from $\log t$ to $t$. Omitting that term shifts the log likelihood by an amount that does not depend on the parameters. A fit to one data set in one unit is thus unaffected, but a comparison between the log-normal and a law stated for $t$ itself would be incorrect.

Discarding censored trials in place of scoring them would bias a model toward short latencies, since the trials that reach a deadline are the slow ones.

`score` takes a law as a module argument, with its parameters and a duration. It first reports `InvalidParameters` if the law's `valid` check fails, whatever the duration. It then reports `InvalidObservation` if a recorded time is not positive and finite, or if the bounds of a `Between` record do not satisfy $t < t'$. A `Missing` record under valid parameters scores zero. The censored cases are evaluated as the log mass of an interval of the law. The two kinds of record thus treat nonpositive times differently: `Time(t)` with $t \leq 0$ is refused as a record that cannot occur, while `AtMost(t)` is $\log F(t)$ of the law as given and includes whatever mass the law puts below zero. A model that excludes that mass conditions on $T > 0$ with [`Selected`](composition.qvr.md).

`lognormal` is `score` for the log-normal law with $\mu$ = `log_mean` and $\sigma$ = `log_sd`. `observed_lognormal` returns the log densities of an array of exact times `y`, with one location `center[i]` per time and a common `scale`. It checks nothing, so the times and the scale must be positive.

```qvr
import chronometry as C
import chronometry.laws as L
import observation as O
import std.data as D
import std.math as M

define interval(law : Sampleable[Real], low : Real, high : Real) : Real !{} =
    return weight_value(log_mass(Restrict(base=law, low=low, high=high)))

export define score(module L : C.LatencyLaw, p : L.Params, duration : C.Duration) : D.Result[O.Problem, Real] !{} =
    let valid <- L.valid(p)
    if valid then
        let law <- L.law(p)
        let infinity <- M.inf()
        case duration
            C.Missing =>
                return D.Ok(0.0)
            C.Time(time) =>
                let admissible <- C.positive(time)
                if admissible then
                    return D.Ok(weight_value(log_prob(law, time)))
                else
                    return D.Err(O.InvalidObservation)
            C.AtLeast(time) =>
                let admissible <- C.positive(time)
                if admissible then
                    let mass <- interval(law, time, infinity)
                    return D.Ok(mass)
                else
                    return D.Err(O.InvalidObservation)
            C.AtMost(time) =>
                let admissible <- C.positive(time)
                if admissible then
                    let mass <- interval(law, -infinity, time)
                    return D.Ok(mass)
                else
                    return D.Err(O.InvalidObservation)
            C.Between(low, high) =>
                let positive_low <- C.positive(low)
                let positive_high <- C.positive(high)
                if positive_low && positive_high && high > low then
                    let mass <- interval(law, low, high)
                    return D.Ok(mass)
                else
                    return D.Err(O.InvalidObservation)
    else
        return D.Err(O.InvalidParameters)

export define lognormal(duration : C.Duration, log_mean : Real, log_sd : Real) : D.Result[O.Problem, Real] !{} =
    score(L.LogNormalLaw, {mu = log_mean, sigma = log_sd}, duration)

export define observed_lognormal[n : Nat](
    y : Real[Fin n], center : Real[Fin n], scale : Real,
) : Real[Fin n] !{} =
    let log_time = log(y)
    let z = (log_time - center) / scale
    return -0.9189385332046727 - log(scale) - 0.5 * z * z - log_time
```

## Example

A log-normal law with $\mu = 0$ has median 1, so either side of 1 has probability $1/2$. With $\mu = \log 2$ and $\sigma = 1$, the density at 2 is the standard normal density at zero times $1/2$, the factor from the change of variables. A Weibull law with $\lambda = 1$ has survival probability $e^{-1}$ at 1. The test below checks these four values to within $10^{-12}$, and it checks that an interval whose bounds are reversed is an invalid observation.

```qvr
define score_example() : Bool !{} =
    let left <- lognormal(C.AtMost(1.0), 0.0, 1.0)
    let right <- lognormal(C.AtLeast(1.0), 0.0, 1.0)
    let exact <- lognormal(C.Time(2.0), log(2.0), 1.0)
    let weibull <- score(L.WeibullLaw, {shape = 2.0, scale = 1.0}, C.AtLeast(1.0))
    let reversed <- lognormal(C.Between(2.0, 1.0), 0.0, 1.0)
    case (left, right, exact, weibull, reversed)
        (D.Ok(a), D.Ok(b), D.Ok(c), D.Ok(d), D.Err(O.InvalidObservation)) =>
            return abs(a - log(0.5)) < 1e-12 && abs(b - log(0.5)) < 1e-12 && abs(c + 1.612085713764618) < 1e-12 && abs(d + 1.0) < 1e-12
        _ =>
            return false

test "censoring uses tail probabilities and exact times use measure densities" [numbers=float64] =
    expect score_example()
```
