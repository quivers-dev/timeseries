---
title: "Composing latency laws"
description: "Functors that delay any latency law, condition it on a selection window, or mix it with a lapse law."
---

A model of a decision process accounts for only part of a response time. Models of response times usually add to the decision process the time to perceive and to move, the experimenter's cutoffs, and trials on which the participant was not doing the task. This module gives three functors, each of which takes a [latency law](../chronometry.qvr.md#latency-laws) and returns another. The results can be composed further, and applying [`Recorded`](../chronometry.qvr.md#latency-laws) to a result gives a recorded law, which [`chronometry.events`](events.qvr.md) scores.

Let the base law have density $f$ and cumulative distribution function $F$.

- `Shifted` adds a nondecision delay $\delta \geq 0$, so that the density at $t$
  is $f(t - \delta)$.
- `Selected` conditions on a window $[a, b]$, so that the density is

  $$\frac{f(t)\,[a \leq t \leq b]}{F(b) - F(a)}.$$

  This is the law of the latencies that remain when those outside the window
  have been discarded.
- `Contaminated` mixes the base with a second law $g$ in proportion
  $\lambda$, so that the density is $(1 - \lambda) f(t) + \lambda\, g(t)$.

`Selected` differs from censoring. A trial known to have exceeded a deadline is scored as `AtLeast`, while a trial that was removed from the data because it exceeded the deadline is accounted for by conditioning the trials that remain.

Each functor extends the base parameters and the base validity check. `Shifted` requires a finite `delay` that is at least zero. `Selected` requires `start` $\geq 0$, `stop` $>$ `start` and a window to which the base law assigns positive probability, and `stop` may be $+\infty$. `Contaminated` requires valid parameters for both laws and a `fraction` in $[0, 1]$.

```qvr
import chronometry as C
import chronometry.events as E
import chronometry.laws as L
import observation as O
import std.data as D
import std.math as Math

export module Shifted(Base : C.LatencyLaw) : C.LatencyLaw
    export family Params : Type = {base : Base.Params, delay : Real}

    export define valid(p : Params) : Bool !{} =
        let base <- Base.valid(p.base)
        let finite <- Math.finite(p.delay)
        return base && finite && p.delay >= 0.0

    export define law(p : Params) : Sampleable[Real] !{} =
        let base <- Base.law(p.base)
        return Transformed(base=base, transforms=Affine(loc=p.delay, scale=1.0))

export module Selected(Base : C.LatencyLaw) : C.LatencyLaw
    export family Params : Type = {base : Base.Params, start : Real, stop : Real}

    export define valid(p : Params) : Bool !{} =
        let base <- Base.valid(p.base)
        if base && p.start >= 0.0 && p.stop > p.start then
            let law <- Base.law(p.base)
            let mass = weight_value(log_mass(Restrict(base=law, low=p.start, high=p.stop)))
            Math.finite(mass)
        else
            return false

    export define law(p : Params) : Sampleable[Real] !{} =
        let base <- Base.law(p.base)
        return Truncated(base=base, low=p.start, high=p.stop)

export module Contaminated(Base : C.LatencyLaw, Lapse : C.LatencyLaw) : C.LatencyLaw
    export family Params : Type = {base : Base.Params, lapse : Lapse.Params, fraction : Real}

    export define valid(p : Params) : Bool !{} =
        let base <- Base.valid(p.base)
        let lapse <- Lapse.valid(p.lapse)
        return base && lapse && p.fraction >= 0.0 && p.fraction <= 1.0

    export define law(p : Params) : Sampleable[Real] !{} =
        let base <- Base.law(p.base)
        let lapse <- Lapse.law(p.lapse)
        return Mixture(weights=[1.0 - p.fraction, p.fraction], components=[base, lapse])
```

## Tests

A log-normal law with $\mu = 0$ and $\sigma = 1$ has median 1. Delaying it by 0.5 moves the median to 1.5, and conditioning on latencies of at least 1 doubles the density at 2. The mixture puts weight 0.8 on this law and 0.2 on one with $\mu = \log 2$, and it is evaluated at 1.

The block below applies the three functors to the log-normal law and records each result with `C.Recorded`, since `chronometry.events.score` takes a recorded law. The test scores each recorded composition through `score` and compares the scores with these values to within $10^{-12}$. It also checks that a window whose stop precedes its start is reported as a problem, and that lapse fractions of $3/2$ and $-1/2$ give `InvalidParameters`.

```qvr
module LaterFamily = Shifted(L.LogNormalLaw)
module ObservedFamily = Selected(L.LogNormalLaw)
module WithLapsesFamily = Contaminated(L.LogNormalLaw, L.LogNormalLaw)
module Later = C.Recorded(LaterFamily)
module Observed = C.Recorded(ObservedFamily)
module WithLapses = C.Recorded(WithLapsesFamily)

define affine_selection_checks() : Bool !{} =
    let infinity <- Math.inf()
    let base : L.LogNormalLaw.Params = {mu = 0.0, sigma = 1.0}
    let later <- E.score(Later, {base = base, delay = 0.5}, C.AtMost(1.5))
    let selected <- E.score(Observed, {base = base, start = 1.0, stop = infinity}, C.Time(2.0))
    let empty <- E.score(Observed, {base = base, start = 2.0, stop = 1.0}, C.Time(2.0))
    let mixture <- E.score(WithLapses, {base = base, lapse = {mu = log(2.0), sigma = 1.0}, fraction = 0.2}, C.Time(1.0))
    let excess <- E.score(WithLapses, {base = base, lapse = {mu = log(2.0), sigma = 1.0}, fraction = 1.5}, C.Time(1.0))
    let deficit <- E.score(WithLapses, {base = base, lapse = {mu = log(2.0), sigma = 1.0}, fraction = -0.5}, C.Time(1.0))
    case (later, selected, empty, mixture, excess, deficit)
        (D.Ok(a), D.Ok(b), D.Err(_), D.Ok(c), D.Err(O.InvalidParameters), D.Err(O.InvalidParameters)) =>
            let z = log(2.0)
            let expected_selected = -0.9189385332046727 - 0.5 * z * z
            let expected_mixture = -0.9189385332046727 + log(0.8 + 0.2 * exp(-0.5 * z * z))
            return abs(a - log(0.5)) < 1e-12 && abs(b - expected_selected) < 1e-12 && abs(c - expected_mixture) < 1e-12
        _ =>
            return false

test "one event scorer accepts shifted, selected, and mixed laws" [numbers=float64] =
    expect affine_selection_checks()
```

The property in the next block applies `record_laws` of the [root module](../chronometry.qvr.md#the-law-of-a-recorded-latency) to the three recorded compositions at one setting of their parameters, at two times and two interval widths (4 assignments). At those points it checks that the `record` of each composition weighs an exact time by the log density of the composed law and a censored time by the log mass of the recorded event.

A time that precedes the delay cannot occur under a shifted law. The test in the same block scores `Time(0.2)` under `Shifted` with a delay of 0.5 and expects a log score of $-\infty$, which `score` returns inside `Ok`.

```qvr
define before_delay() : Bool !{} =
    let base : L.LogNormalLaw.Params = {mu = 0.0, sigma = 1.0}
    let early <- E.score(Later, {base = base, delay = 0.5}, C.Time(0.2))
    let infinity <- Math.inf()
    case early
        D.Ok(value) =>
            return value == -infinity
        D.Err(_) =>
            return false

define composed_records(time : Real, width : Real) : Bool !{} =
    let infinity <- Math.inf()
    let base : L.LogNormalLaw.Params = {mu = 0.0, sigma = 1.0}
    let lapse : L.LogNormalLaw.Params = {mu = 0.6931471805599453, sigma = 1.0}
    let upper = time + width
    let later <- C.record_laws(Later, {base = base, delay = 0.1}, time, upper)
    let observed <- C.record_laws(Observed, {base = base, start = 0.1, stop = infinity}, time, upper)
    let lapsing <- C.record_laws(WithLapses, {base = base, lapse = lapse, fraction = 0.2}, time, upper)
    return later && observed && lapsing

property "each composed law, recorded, weighs a time by the density or the mass its code names" [numbers=float64] forall (time : Real in [1/2, 2], width : Real in [1/10, 1]) =
    expect composed_records(time, width)

test "a time before the delay is impossible under a shifted law" [numbers=float64] =
    expect before_delay()
```
