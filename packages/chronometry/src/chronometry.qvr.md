---
title: "Durations and latency laws"
description: "Defines records of exact, censored, and missing response latencies, their censoring codes, and the interface every latency law implements."
---

An experiment does not always record when a response happened. A trial may end
at a deadline before the participant responds, in which case we know only that
the latency exceeds the deadline. This module represents what was recorded
about a duration, and it defines the interface that a distribution of latencies
must meet to score such a record.

## Recorded durations

A `Duration` says what is known about a latency $T$. Its censoring status is
the integer code that many analysis packages use.

| Record | What is known | Status |
|---|---|---|
| `Time(t)` | $T = t$ | $0$ |
| `AtLeast(t)` | $T > t$ (right-censored) | $1$ |
| `AtMost(t)` | $T \leq t$ (left-censored) | $-1$ |
| `Between(t, t')` | $t < T \leq t'$ (interval-censored) | $2$ |
| `Missing` | nothing | none |

## Latency laws

A `LatencyLaw` is a module with a type of parameters, a function from
parameters to a distribution on the real line, and a check that the parameters
are valid. [`chronometry.laws`](chronometry/laws.qvr.md) gives five of them, and
[`chronometry.events`](chronometry/events.qvr.md) scores any duration under any
law.

```qvr
import std.data as D
import std.math as M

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

export define positive(value : Real) : Bool !{} =
    let valid <- M.finite(value)
    return valid && value > 0.0

export define status(duration : Duration) : D.Option[Int] !{} =
    case duration
        Time(_) =>
            return D.Some(0)
        AtLeast(_) =>
            return D.Some(1)
        AtMost(_) =>
            return D.Some(-1)
        Between(_, _) =>
            return D.Some(2)
        Missing =>
            return D.None
```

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
```
