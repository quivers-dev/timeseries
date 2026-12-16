# Composing latency laws

A response model can add a nondecision delay, condition on a recording window,
or admit a second process that produces some of the durations. These operations
apply to any `LatencyLaw` and return a law that the same event scorer can use.
A delay translates the density and both tail probabilities. Conditioning
intersects each recorded event with the allowed interval and divides its mass by
the probability of that interval. A contaminant model averages component
probabilities with weights set before observing the duration.

```qvr
import chronometry as C
import chronometry.events as E
import chronometry.laws as L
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

A log-normal duration with log center zero and unit log-scale has median one.
Conditioning on a duration of at least one doubles its density at two. Adding
half a second places the median at 1.5 seconds. In the last example, the two
components contribute their Gaussian densities at standardized log durations
zero and $-\log 2$, each with the same Jacobian at time one.

```qvr
module Later = Shifted(L.LogNormalLaw)
module Observed = Selected(L.LogNormalLaw)
module WithLapses = Contaminated(L.LogNormalLaw, L.LogNormalLaw)

define affine_selection_checks() : Bool !{} =
    let infinity <- Math.inf()
    let base : L.LogNormalLaw.Params = {mu = 0.0, sigma = 1.0}
    let later <- E.score(Later, {base = base, delay = 0.5}, C.AtMost(1.5))
    let selected <- E.score(Observed, {base = base, start = 1.0, stop = infinity}, C.Time(2.0))
    let empty <- E.score(Observed, {base = base, start = 2.0, stop = 1.0}, C.Time(2.0))
    let mixture <- E.score(WithLapses, {base = base, lapse = {mu = log(2.0), sigma = 1.0}, fraction = 0.2}, C.Time(1.0))
    case (later, selected, empty, mixture)
        (D.Ok(a), D.Ok(b), D.Err(_), D.Ok(c)) =>
            let z = log(2.0)
            let expected_selected = -0.9189385332046727 - 0.5 * z * z
            let expected_mixture = -0.9189385332046727 + log(0.8 + 0.2 * exp(-0.5 * z * z))
            return abs(a - log(0.5)) < 1e-12 && abs(b - expected_selected) < 1e-12 && abs(c - expected_mixture) < 1e-12
        _ =>
            return false

test "one event scorer accepts shifted, selected, and mixed laws" [numbers=float64] =
    expect affine_selection_checks()
```
