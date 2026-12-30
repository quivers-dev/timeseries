---
title: "Scores of recorded durations"
description: "The log likelihood of an exact, censored, or missing duration under any latency law, with shortcuts for log-normal times."
---

A likelihood for response times must score what was recorded about each trial, which is an exact time on some trials and only a bound on others. This module gives the log likelihood of a [recorded duration](../chronometry.qvr.md#recorded-durations) under a latency law. Let the law have density $f$ and cumulative distribution function $F$. The display below gives the contribution of each kind of record.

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

`score` takes a [recorded law](../chronometry.qvr.md#latency-laws), that is, a module that implements `RecordedLatency`, with its parameters and a duration. It first reports `InvalidParameters` if the law's `valid` check fails, whatever the duration. It then reports `InvalidObservation` if the record is not [`admissible`](../chronometry.qvr.md#recorded-durations), which is the case if a recorded time is not positive and finite, or if the bounds of a `Between` record do not satisfy $t < t'$. A `Missing` record under valid parameters scores zero.

Every other record is scored as the weight of the law's `record`, which observes the time under the law with the censoring code of the record. The private `recorded_run` handles the score effect of `record` with `weigh` of `std.weights`, and `censored_weight` reads the weight.

Exact and left-censored records differ in how they treat the mass that a law puts on nonpositive times. `Time(t)` with $t \leq 0$ is refused as a record that cannot occur, while `AtMost(t)` is $\log F(t)$ of the law as given and includes whatever mass the law puts below zero. A model that excludes that mass conditions on $T > 0$ with [`Selected`](composition.qvr.md).

`lognormal` is `score` for the log-normal law with $\mu$ = `log_mean` and $\sigma$ = `log_sd`. `observed_lognormal` returns the log densities of an array of exact times `y`, with one location `center[i]` per time and a common `scale`. It checks nothing, so the times and the scale must be positive.

The program `lognormal_times[Row]`, of type `Row -> Real 1`, observes the same array of times in one plate under the `LogNormal` family. `observed_lognormal_joint` returns the weight of that program, which is the joint log density of the times, and the private `lognormal_times_run` handles its score effect. Neither the program nor `observed_lognormal_joint` checks its arguments.

```qvr
import chronometry as C
import chronometry.laws as L
import observation as O
import std.data as D
import std.math as M
import std.weights as weights

object Trial : FinSet 1

define recorded_run(module R : C.RecordedLatency, p : R.Params, time : Real, upper : Real, code : Int) : Real * LogWeight !{} =
    handle score with weights.weigh in
        R.record(p, time, upper, code)

# The weight of the program that records the time under the latency law R.
define censored_weight(module R : C.RecordedLatency, p : R.Params, time : Real, upper : Real, code : Int) : Real !{} =
    let run <- recorded_run(R, p, time, upper, code)
    return weight_value(run[1])

export define score(module R : C.RecordedLatency, p : R.Params, duration : C.Duration) : D.Result[O.Problem, Real] !{} =
    let valid <- R.valid(p)
    if valid then
        let recorded <- C.censoring(duration)
        case recorded
            D.None =>
                return D.Ok(0.0)
            D.Some(c) =>
                let admissible <- C.admissible(c)
                if admissible then
                    let weight <- censored_weight(R, p, c.time, c.upper, c.code)
                    return D.Ok(weight)
                else
                    return D.Err(O.InvalidObservation)
    else
        return D.Err(O.InvalidParameters)

export define lognormal(duration : C.Duration, log_mean : Real, log_sd : Real) : D.Result[O.Problem, Real] !{} =
    score(L.LogNormalLaw, {mu = log_mean, sigma = log_sd}, duration)

export define observed_lognormal[n : Nat](
    y : Real[Fin n], center : Real[Fin n], scale : Real,
) : Real[Fin n] !{} =
    return for i : Fin n. weight_value(log_prob(LogNormal(loc=center[i], scale=scale), y[i]))

program lognormal_times[Row : Nat](y : Real[Fin Row], center : Real[Fin Row], scale : Real) : Row -> Real 1
    observe y : Row <- LogNormal(loc=center, scale=scale)
    return y

export lognormal_times

define lognormal_times_run[Row : Nat](y : Real[Fin Row], center : Real[Fin Row], scale : Real) : Real[Fin Row] * LogWeight !{} =
    handle score with weights.weigh in
        lognormal_times[Row](y, center, scale)

# The joint log density of observed log-normal times: the weight of
# `lognormal_times`.
export define observed_lognormal_joint[n : Nat](y : Real[Fin n], center : Real[Fin n], scale : Real) : Real !{} =
    let run <- lognormal_times_run[n](y, center, scale)
    return weight_value(run[1])
```

## Example

A log-normal law with $\mu = 0$ has median 1, so either side of 1 has probability $1/2$. With $\mu = \log 2$ and $\sigma = 1$, the density at 2 is the standard normal density at zero times $1/2$, the factor from the change of variables. A Weibull law with $\lambda = 1$ has survival probability $e^{-1}$ at 1. The test below checks these four values to within $10^{-12}$, and it checks that an interval whose bounds are reversed is an invalid observation.

The property in the same block checks which records `score` refuses. For five kinds of record, four lower times and three widths (60 assignments), `lognormal` with $\mu = 0$ and $\sigma = 1$ must return zero for a missing record and `InvalidObservation` exactly when the record is not `admissible`. For every admissible record it must return the value that the private `closed_form` selects by the censoring code, to within $10^{-12}$ relative to one plus the magnitude of that value.

`closed_form` is `log_prob` or `log_mass` of the `LogNormal` family. The property thus checks that `score` passes the right code and bounds to the law, and the next section checks the values themselves against the normal distribution function.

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

define recorded_case(kind : Int, low : Real, width : Real) : C.Duration !{} =
    if kind == 0 then
        return C.Time(low)
    else
        if kind == 1 then
            return C.AtLeast(low)
        else
            if kind == 2 then
                return C.AtMost(low)
            else
                if kind == 3 then
                    return C.Between(low, low + width)
                else
                    return C.Missing

# The log mass or density of the standard log-normal law that a censoring's
# code names.
define closed_form(c : C.Censoring) : Real !{} =
    let law = LogNormal(loc=0.0, scale=1.0)
    let infinity <- M.inf()
    if c.code == 0 then
        return weight_value(log_prob(law, c.time))
    else
        if c.code == 1 then
            return weight_value(log_mass(Restrict(base=law, low=c.time, high=infinity)))
        else
            if c.code == -1 then
                return weight_value(log_mass(Restrict(base=law, low=0.0 - infinity, high=c.time)))
            else
                return weight_value(log_mass(Restrict(base=law, low=c.time, high=c.upper)))

define scored_as_censored(kind : Int, low : Real, width : Real) : Bool !{} =
    let duration <- recorded_case(kind, low, width)
    let recorded <- C.censoring(duration)
    let scored <- lognormal(duration, 0.0, 1.0)
    case (recorded, scored)
        (D.None, D.Ok(value)) =>
            return value == 0.0
        (D.Some(c), D.Err(O.InvalidObservation)) =>
            let admissible <- C.admissible(c)
            return not admissible
        (D.Some(c), D.Ok(value)) =>
            let admissible <- C.admissible(c)
            let expected <- closed_form(c)
            return admissible && abs(value - expected) <= 1e-12 * (1.0 + abs(expected))
        _ =>
            return false

property "score refuses exactly the inadmissible censorings and weighs the rest by their code" [numbers=float64] forall (kind : Int in [0, 1, 2, 3, 4], low : Real in [-1, 0, 1/2, 3], width : Real in [-1, 0, 2]) =
    expect scored_as_censored(kind, low, width)
```

## The censored observation and the distribution function

`score` reads every censored record through the `record` of its law, whose censored observation the compiler measures with the distribution function of the law. The first property below checks that this measure is the one in the display above for the log-normal law, whose distribution function is $F(t) = \Phi\big((\log t - \mu)/\sigma\big)$. At four times, three locations and three scales (36 assignments), the left, right and interval records must score $\log F(t)$, $\log[1 - F(t)]$ and $\log[F(2t) - F(t)]$, each computed from `erfc`, to within $10^{-10}$ relative to one plus the magnitude of the value. The interval is computed as a difference of upper tails when $t$ lies above the median and of lower tails otherwise, so that it does not lose its digits to cancellation.

The test after it draws a latency from the log-normal law inside a program and checks that the draw is positive and that `lognormal` scores it with the density in closed form, including the term $-\log t$. This test checks the scorer at a random point and does not constrain the sampler.

The next test checks the sampler. It draws 2000 latencies and requires the standardized log times $z = (\log t - \mu)/\sigma$ to have a mean within $4/\sqrt{n}$ of 0, a variance within $4\sqrt{2/n}$ of 1, and a fraction below 0 within $2/\sqrt{n}$ of $1/2$, each of which is four standard errors. Under a normal approximation to the three statistics, a sampler whose location is off by $\sigma/5$ or whose scale is off by a tenth would fail it with probability above 0.98.

The last property checks, at three times, three locations and three scales (27 assignments), that the scores of `observed_lognormal` sum to the weight of `lognormal_times`, the plate that observes every time. Each assignment gives an array of three times, each with its own location. The property compares both the sum of the scores and the weight of the plate with the sum over the array of $\log \varphi\big((\log t - \mu)/\sigma\big) - \log \sigma - \log t$, the density of the normal law of $\log t$ with the change of variables, to within $10^{-10}$ relative to one plus its magnitude.

```qvr
define tails(time : Real, log_mean : Real, log_sd : Real) : Bool !{} =
    let z = (log(time) - log_mean) / log_sd
    let below = 0.5 * erfc(0.0 - z / sqrt(2.0))
    let above = 0.5 * erfc(z / sqrt(2.0))
    let left <- lognormal(C.AtMost(time), log_mean, log_sd)
    let right <- lognormal(C.AtLeast(time), log_mean, log_sd)
    let inside <- lognormal(C.Between(time, 2.0 * time), log_mean, log_sd)
    let z_high = (log(2.0 * time) - log_mean) / log_sd
    let upper_tail_gap = above - 0.5 * erfc(z_high / sqrt(2.0))
    let lower_tail_gap = 0.5 * erfc(0.0 - z_high / sqrt(2.0)) - below
    let between = select(z > 0.0, upper_tail_gap, lower_tail_gap)
    case (left, right, inside)
        (D.Ok(a), D.Ok(b), D.Ok(c)) =>
            return abs(a - log(below)) <= 1e-10 * (1.0 + abs(log(below))) && abs(b - log(above)) <= 1e-10 * (1.0 + abs(log(above))) && abs(c - log(between)) <= 1e-10 * (1.0 + abs(log(between)))
        _ =>
            return false

property "left, right and interval records score the normal distribution function of the log time" [numbers=float64] forall (time : Real in [1/4, 1, 2, 7], log_mean : Real in [-1, 0, 3/2], log_sd : Real in [1/2, 1, 2]) =
    expect tails(time, log_mean, log_sd)

instance random : Random

define density_gap(time : Real, log_mean : Real, log_sd : Real) : Real !{} =
    let scored <- lognormal(C.Time(time), log_mean, log_sd)
    let z = (log(time) - log_mean) / log_sd
    let expected = -0.9189385332046727 - log(log_sd) - 0.5 * z * z - log(time)
    case scored
        D.Ok(value) =>
            return select(time > 0.0, abs(value - expected) / (1.0 + abs(expected)), 1.0)
        D.Err(_) =>
            return 1.0

program drawn_latency(log_mean : Real, log_sd : Real) : Trial -> Real 1
    let law = LogNormal(loc=log_mean, scale=log_sd)
    let time <- sample law
    let gap <- density_gap(time, log_mean, log_sd)
    return gap

test "a drawn latency is positive and scores its log-normal density" [numbers=float64, seed=5] =
    expect drawn_latency(0.5, 0.75) == 0.0 within 1e-10

object Draws : FinSet 2000

# The number of moments of 2000 standardized log latencies that lie more than
# four standard errors from those of the standard normal law: the mean, the
# variance, and the fraction of draws below the median.
program drawn_moments(log_mean : Real, log_sd : Real) : Trial -> Real 1
    let times : Draws <- sample LogNormal(loc=log_mean, scale=log_sd)
    let count = real(length(times))
    let z = (log(times) - log_mean) / log_sd
    let center = sum(z) / count
    let spread = sum((z - center) * (z - center)) / (count - 1.0)
    let below = sum(select(z < 0.0, 1.0, 0.0)) / count
    let misses = select(abs(center) > 4.0 / sqrt(count), 1.0, 0.0) + select(abs(spread - 1.0) > 4.0 * sqrt(2.0 / count), 1.0, 0.0) + select(abs(below - 0.5) > 2.0 / sqrt(count), 1.0, 0.0)
    return misses

test "2000 drawn latencies have the mean, variance and median of their log-normal law" [numbers=float64, seed=11] =
    expect drawn_moments(0.5, 0.75) == 0.0 within 1e-10

define plate_agrees(t : Real, mu : Real, sigma : Real) : Bool !{} =
    let y = [t, 2.0 * t, 0.5]
    let center = [mu, mu - 1.0, 0.25]
    let scores <- observed_lognormal[3](y, center, sigma)
    let joint <- observed_lognormal_joint[3](y, center, sigma)
    let z = (log(y) - center) / sigma
    let closed = sum(-0.9189385332046727 - 0.5 * z * z - log(sigma) - log(y))
    let size = 1.0 + abs(closed)
    return abs(sum(scores) - closed) <= 1e-10 * size && abs(joint - closed) <= 1e-10 * size

property "the scores of the built-in LogNormal family on a plate sum to the log-normal closed form" [numbers=float64] forall (t : Real in [1/4, 1, 7], mu : Real in [-1, 0, 3/2], sigma : Real in [1/2, 1, 2]) =
    expect plate_agrees(t, mu, sigma)
```
