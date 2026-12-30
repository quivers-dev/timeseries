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

`censoring` returns the arguments with which a recorded duration is observed under a law, as a `Censoring` record with the fields `time`, `upper` and `code`, and it returns the empty option for `Missing`. The field `time` is the recorded time, or the lower bound of a `Between` record, and `upper` is the upper bound of a `Between` record and zero for every other record. `status` returns the `code` of this record.

`admissible` holds of a `Censoring` when its `time` is positive and finite and, if its code is that of an interval, its `upper` is positive, finite and greater than its `time`. [`chronometry.events`](chronometry/events.qvr.md) refuses a record that is not admissible.

## Latency laws

A `LatencyLaw` is a module with a type `Params` of parameters, a function `law` from parameters to a distribution on the real line, and a check `valid` that the parameters define that distribution. A scorer calls `valid` before `law`.

A `RecordedLatency` is a latency law with one further operation, `record(p, time, upper, code)`, which observes a recorded time under the law. Its argument `code` is a censoring code of the table above, and `upper` is the upper bound of an interval record, which the other codes do not read. `record` returns the time and has the effect `score`, and so a caller obtains the weight of the observation by handling that effect.

The functor `Recorded` gives every `LatencyLaw` its `record`. It keeps the parameters, the `law` and the `valid` of its argument, and its `record` runs a private program of type `Trial -> Real 1`, which observes the time under `L.law(p)` with the censoring that the code selects. [`chronometry.laws`](chronometry/laws.qvr.md) gives five latency laws with their recordings, and [`chronometry.events`](chronometry/events.qvr.md) scores any duration under any recorded law.

The block below defines the family `Duration`, the two signatures, the functor `Recorded`, the record `Censoring` and the functions `positive`, `censoring`, `admissible` and `status`.

```qvr
import std.data as D
import std.math as M
import std.weights as weights

export family Duration : Type
    constructor Time : Real -> Duration
    constructor AtLeast : Real -> Duration
    constructor AtMost : Real -> Duration
    constructor Between : Real, Real -> Duration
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
    program clock(p : L.Params, time : Real, upper : Real, code : Int) : Trial -> Real 1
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

The first test below checks the four codes and the empty option for a missing duration, and the second checks the `time`, the `upper` and the `code` that `censoring` returns for one duration of each kind. The third checks `admissible` in `float64`. It must hold of one record of each of the four kinds, and it must fail for a time of zero, a negative time, an infinite time, a time that is not a number, an interval whose bounds are reversed, an empty interval, an interval that starts below zero and an interval whose upper bound is infinite.

The property then checks, for five kinds of record, four lower times and three widths (60 assignments), that `status` returns the `code` of `censoring` and that `censoring` keeps the recorded bounds, with an `upper` of zero outside interval records.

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

The `record` of a `RecordedLatency` must agree with its `law`. Its weight must be the log density of the law at an exact time and, under the three censoring codes, the log mass that the law gives to the times above the recorded time, to the times at or below it, or to the times between the two recorded bounds. The signature gives only the types of `law` and `record`, and so the type checker does not establish this agreement.

`record_laws(R, p, time, upper)` states the condition once, for any module `R` that implements the signature. It reads the weight of `R.record` under each of the four codes through the private `recorded_run` and `recorded_weight`. It then compares the exact weight with `log_prob` of `R.law(p)` at `time`, and each censored weight with `log_mass` of that law restricted to the event.

Each comparison allows $10^{-9}$ relative to one plus the magnitude of the reference, and `record_laws` holds when all four comparisons pass. [`chronometry.laws`](chronometry/laws.qvr.md) and [`chronometry.composition`](chronometry/composition.qvr.md) run it on every law that they record.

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

The test below checks that `record_laws` fails for a recording that scores one censoring code as another. The module `Misrecorded` is a standard log-normal law whose `record` scores the code equal to its parameter `flaw` under a different code, so that it treats an exact time as a right-censored one and a censored time as an exact one. At the time $0.7$ with the upper bound $1.2$, `record_laws` must hold when `flaw` is 3, which is no code, and it must fail when `flaw` is each of the four codes.

```qvr
module Misrecorded : RecordedLatency
    record Parameters {flaw : Int}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return LogNormal(loc=0.0, scale=1.0)
    export define valid(p : Params) : Bool !{} =
        return true
    program clock(p : Parameters, time : Real, upper : Real, code : Int) : Trial -> Real 1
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
