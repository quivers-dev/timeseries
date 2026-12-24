---
title: "Durations and latency laws"
description: "Defines records of exact, censored, and missing response latencies, their censoring codes, and the interface every latency law implements."
---

A trial whose response time was only partly recorded still contributes to a likelihood. An experiment does not always record when a response happened. A trial may end at a deadline before the participant responds, in which case the data show only that the latency exceeds the deadline. This module represents what was recorded about a duration, and it defines the interface that a distribution of latencies must implement to score such a record.

## Recorded durations

A `Duration` says what is known about a latency $T$. The table gives, for each constructor, the event that it records and the integer that `status` returns for it, which follows a common coding of censoring in which zero is an exact time, one is right censoring, minus one is left censoring and two is interval censoring.

| Record | What is known | Status |
|---|---|---|
| `Time(t)` | $T = t$ | $0$ |
| `AtLeast(t)` | $T > t$ (right-censored) | $1$ |
| `AtMost(t)` | $T \leq t$ (left-censored) | $-1$ |
| `Between(t, t')` | $t < T \leq t'$ (interval-censored) | $2$ |
| `Missing` | nothing | none |

`status` returns the code as an option, which is empty for `Missing`. The constructors themselves accept any reals. `positive` holds exactly when its argument is finite and greater than zero, and the scorers of this package use it to decide whether a recorded time is admissible.

## Latency laws

A `LatencyLaw` is a module with a type `Params` of parameters, a function `law` from parameters to a distribution on the real line, and a check `valid` that the parameters define that distribution. A scorer calls `valid` before `law`.

A `RecordedLatency` is a latency law together with the operation `record`, which scores one recorded time under the law. Its argument `code` is the censoring code of the table above, and `upper` is the closing bound of an interval record, which the other codes do not read. `record` has the score effect, so its result is read by handling that effect.

The functor `Recorded` gives every `LatencyLaw` its `record`. It keeps the parameters, `law` and `valid` of its argument, and its `record` runs a program that observes the time under `L.law(p)` with the censoring that the code selects. [`chronometry.laws`](chronometry/laws.qvr.md) gives five latency laws with their recordings, and [`chronometry.events`](chronometry/events.qvr.md) scores any duration under any recorded law.

The block below defines the family `Duration`, the two signatures, the functor and the functions `positive` and `status`.

```qvr
import std.data as D
import std.math as M
import std.weights as weights

export family Duration : Type
    constructor Time : Real -> Duration
    constructor AtLeast : Real -> Duration
    constructor AtMost : Real -> Duration
    constructor Between : Real * Real -> Duration
    constructor Missing : Duration

signature LatencyLaw
    family Params : Type
    define law(p : Params) : Sampleable[Real] !{}
    define valid(p : Params) : Bool !{}

export LatencyLaw

# A latency law with the program that records a time from it: the recorded
# time under the censoring its code names (0 exact, 1 right, -1 left, 2 an
# interval up to `upper`, which is read on interval records only).
signature RecordedLatency
    include LatencyLaw
    define record(p : Params, time : Real, upper : Real, code : Int) : Real !{score}

export RecordedLatency

object Trial : FinSet 1

# Every latency law, recorded by one program over its law.
export module Recorded(L : LatencyLaw) : RecordedLatency
    export family Params : Type = L.Params
    export define law(p : Params) : Sampleable[Real] !{} =
        L.law(p)
    export define valid(p : Params) : Bool !{} =
        L.valid(p)
    program clock(p : L.Params, time : Real, upper : Real, code : Int) : Trial -> Trial
        let law <- L.law(p)
        observe time <- law [cens=code, cens_upper=upper]
        return time
    export define record(p : Params, time : Real, upper : Real, code : Int) : Real !{score} =
        clock(p, time, upper, code)

export define positive(value : Real) : Bool !{} =
    let valid <- M.finite(value)
    return valid && value > 0.0

# The arguments with which a recorded duration is observed under a law: the
# time (the lower end of an interval), the upper end (read for intervals
# only, 0.0 otherwise) and the censoring code.
export record Censoring {time : Real, upper : Real, code : Int}

export define censoring(duration : Duration) : D.Option[Censoring] !{} =
    case duration
        Time(time) =>
            return D.Some({time = time, upper = 0.0, code = 0})
        AtLeast(time) =>
            return D.Some({time = time, upper = 0.0, code = 1})
        AtMost(time) =>
            return D.Some({time = time, upper = 0.0, code = -1})
        Between(low, high) =>
            return D.Some({time = low, upper = high, code = 2})
        Missing =>
            return D.None

# Whether a censoring can be scored: its time is positive and finite, and an
# interval's upper end is positive, finite and above its time.
export define admissible(recorded : Censoring) : Bool !{} =
    let time_ok <- positive(recorded.time)
    let upper_ok <- positive(recorded.upper)
    return time_ok && (recorded.code != 2 || (upper_ok && recorded.upper > recorded.time))

export define status(duration : Duration) : D.Option[Int] !{} =
    let recorded <- censoring(duration)
    case recorded
        D.Some(c) =>
            return D.Some(c.code)
        D.None =>
            return D.None
```

The test below checks the four codes and the empty option for a missing duration.

```qvr
define codes() : Bool !{} =
    let point <- status(Time(1.0))
    let right <- status(AtLeast(2.0))
    let left <- status(AtMost(2.0))
    let interval <- status(Between(1.0, 2.0))
    let missing <- status(Missing)
    case (point, right, left, interval, missing)
        (D.Some(a), D.Some(b), D.Some(c), D.Some(d), D.None) =>
            return a == 0 && b == 1 && c == -1 && d == 2
        _ =>
            return false

test "only recorded durations have censoring codes" =
    expect codes()

define arguments() : Bool !{} =
    let point <- censoring(Time(1.5))
    let right <- censoring(AtLeast(2.0))
    let left <- censoring(AtMost(0.25))
    let interval <- censoring(Between(1.0, 2.5))
    let missing <- censoring(Missing)
    case (point, right, left, interval, missing)
        (D.Some(a), D.Some(b), D.Some(c), D.Some(d), D.None) =>
            let exact = a.time == 1.5 && a.upper == 0.0 && a.code == 0
            let above = b.time == 2.0 && b.upper == 0.0 && b.code == 1
            let below = c.time == 0.25 && c.upper == 0.0 && c.code == -1
            let between = d.time == 1.0 && d.upper == 2.5 && d.code == 2
            return exact && above && below && between
        _ =>
            return false

test "each recorded duration has its time, upper end and code, and a missing one has none" =
    expect arguments()

define admitted(duration : Duration) : Bool !{} =
    let recorded <- censoring(duration)
    case recorded
        D.Some(c) =>
            admissible(c)
        D.None =>
            return false

define refusals() : Bool !{} =
    let infinity <- M.inf()
    let not_a_number <- M.nan()
    let point <- admitted(Time(1.5))
    let right <- admitted(AtLeast(2.0))
    let left <- admitted(AtMost(0.25))
    let interval <- admitted(Between(1.0, 2.5))
    let zero <- admitted(Time(0.0))
    let negative <- admitted(AtLeast(-1.0))
    let endless <- admitted(AtMost(infinity))
    let undefined <- admitted(Time(not_a_number))
    let reversed <- admitted(Between(2.5, 1.0))
    let empty <- admitted(Between(1.0, 1.0))
    let below_zero <- admitted(Between(-1.0, 2.0))
    let unbounded <- admitted(Between(1.0, infinity))
    let accepted = point && right && left && interval
    let refused = zero || negative || endless || undefined || reversed || empty || below_zero || unbounded
    return accepted && not refused

test "only positive finite times and intervals that close above their time are admissible" [numbers=float64] =
    expect refusals()

define recorded_case(kind : Int, low : Real, width : Real) : Duration !{} =
    if kind == 0 then
        return Time(low)
    else
        if kind == 1 then
            return AtLeast(low)
        else
            if kind == 2 then
                return AtMost(low)
            else
                if kind == 3 then
                    return Between(low, low + width)
                else
                    return Missing

define projected(kind : Int, low : Real, width : Real) : Bool !{} =
    let duration <- recorded_case(kind, low, width)
    let code <- status(duration)
    let recorded <- censoring(duration)
    case (code, recorded)
        (D.Some(a), D.Some(c)) =>
            let upper = select(kind == 3, low + width, 0.0)
            return a == c.code && c.time == low && c.upper == upper
        (D.None, D.None) =>
            return kind == 4
        _ =>
            return false

property "status is the code of censoring, which keeps the recorded bounds" [numbers=float64] forall (kind : Int in [0, 1, 2, 3, 4], low : Real in [-1, 0, 1/2, 3], width : Real in [-1, 0, 2]) =
    expect projected(kind, low, width)
```

## The law of a recorded latency

The `record` of a `RecordedLatency` must agree with its `law`. The weight of `record` is the log density of the law at an exact time, and it is the log mass of the law above, below or between the recorded bounds for the three censoring codes.

`record_laws` states this condition once against the signature. It reads the weight of `record` at each of the four codes through the private `recorded_run` and `recorded_weight`, and it compares the three censored weights with `log_mass` of the law restricted to the event. Each comparison allows $10^{-9}$ relative to one plus the magnitude of the value. The modules that apply `Recorded` run `record_laws` at every application.

```qvr
define recorded_run(module R : RecordedLatency, p : R.Params, time : Real, upper : Real, code : Int) : Real * LogWeight !{} =
    handle score with weights.weigh in
        R.record(p, time, upper, code)

define recorded_weight(module R : RecordedLatency, p : R.Params, time : Real, upper : Real, code : Int) : Real !{} =
    let run <- recorded_run(R, p, time, upper, code)
    return weight_value(run[1])

export define record_laws(module R : RecordedLatency, p : R.Params, time : Real, upper : Real) : Bool !{} =
    let law <- R.law(p)
    let infinity <- M.inf()
    let exact <- recorded_weight(R, p, time, upper, 0)
    let right <- recorded_weight(R, p, time, upper, 1)
    let left <- recorded_weight(R, p, time, upper, -1)
    let interval <- recorded_weight(R, p, time, upper, 2)
    let density = weight_value(log_prob(law, time))
    let above = weight_value(log_mass(Restrict(base=law, low=time, high=infinity)))
    let below = weight_value(log_mass(Restrict(base=law, low=0.0 - infinity, high=time)))
    let between = weight_value(log_mass(Restrict(base=law, low=time, high=upper)))
    let exact_ok = abs(exact - density) <= 1e-9 * (1.0 + abs(density))
    let right_ok = abs(right - above) <= 1e-9 * (1.0 + abs(above))
    let left_ok = abs(left - below) <= 1e-9 * (1.0 + abs(below))
    let interval_ok = abs(interval - between) <= 1e-9 * (1.0 + abs(between))
    return exact_ok && right_ok && left_ok && interval_ok
```

The test below checks that `record_laws` refuses a recording that scores one censoring code as another. The module `Misrecorded` is a standard log-normal law whose `record` scores the code given by its parameter `flaw` as a different code: an exact time as a right-censored one, and any censored time as an exact one. At the time $0.7$ and upper bound $1.2$, `record_laws` holds when `flaw` is 3, which is no code, and fails when `flaw` is each of the four codes.

```qvr
module Misrecorded : RecordedLatency
    record Parameters {flaw : Int}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return LogNormal(loc=0.0, scale=1.0)
    export define valid(p : Params) : Bool !{} =
        return true
    program clock(p : Parameters, time : Real, upper : Real, code : Int) : Trial -> Trial
        let latency <- law(p)
        let swapped = select(code == 0, 1, 0)
        let scored = select(code == p.flaw, swapped, code)
        observe time <- latency [cens=scored, cens_upper=upper]
        return time
    export define record(p : Params, time : Real, upper : Real, code : Int) : Real !{score} =
        clock(p, time, upper, code)

define misrecording_refused() : Bool !{} =
    let sound <- record_laws(Misrecorded, {flaw = 3}, 0.7, 1.2)
    let exact <- record_laws(Misrecorded, {flaw = 0}, 0.7, 1.2)
    let right <- record_laws(Misrecorded, {flaw = 1}, 0.7, 1.2)
    let left <- record_laws(Misrecorded, {flaw = -1}, 0.7, 1.2)
    let interval <- record_laws(Misrecorded, {flaw = 2}, 0.7, 1.2)
    return sound && not (exact || right || left || interval)

test "the recording law refuses a recording that scores one censoring code as another" [numbers=float64] =
    expect misrecording_refused()
```
