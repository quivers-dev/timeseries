# Scores of recorded durations

An exact time contributes $\log f(y)$ in the units of the response.
A lower threshold contributes $\log S(y)$, an upper threshold contributes
$\log F(y)$, and an interval contributes the log mass between its
endpoints. Missing observations contribute zero. For a log-normal
duration, $\log f(y)$ includes $-\log y$ from the change of variables.
Threshold and interval scores use probabilities and require no Jacobian.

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

The log-normal probability of either side of its median is $1/2$.
With log center $\log 2$ and unit scale, observing 2 gives the standard
normal density at zero times the Jacobian $1/2$. A unit-scale Weibull
has survival $e^{-1}$ at 1.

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
