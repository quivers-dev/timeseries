# Durations and latency laws

A recording can specify one time, a lower or upper threshold, an interval,
or no duration. The corresponding `Duration` values tell a likelihood which
event was observed. A `LatencyLaw` defines a construction and a parameter
check, so the same event score can act on every sampling law that matches
the signature.

The censoring status is $0$ for an exact time, $1$ for a lower bound, $-1$
for an upper bound, and $2$ for an interval. A missing duration has no
censoring status.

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
