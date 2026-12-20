---
title: "Clock domains and runs"
description: "Typed metric and ordinal clocks, each tied to one run, so that readings from different time bases cannot be mixed."
---

An experiment usually involves several clocks. The display records when each word appeared, the amplifier records samples, and the scanner records volumes, and a reading of one of these clocks means nothing on another until the two have been related. This module gives each clock a type and a run, so that times from different clocks, or from different uses of the same clock, cannot be combined by accident.

A *clock domain* is the type of a time base, such as the presentation computer or the amplifier. A *run* is one use of that base, with its own origin: an amplifier can have the same domain in every session, though its zero falls at a different moment in each. Clocks are of two kinds:

- A *metric* clock measures durations. It records its unit $u > 0$ in seconds, so that a reading $t$ lies $u\,t$ seconds after the clock's origin, and two readings $t$ and $t'$ are $u\,(t' - t)$ seconds apart.
- An *ordinal* clock gives only an order. Its readings are integer ticks, such as word positions, and the difference between two ticks is not a duration.

[`clocks.maps`](clocks/maps.qvr.md) relates metric clocks to one another, and [`clocks.grids`](clocks/grids.qvr.md) places the ticks of an ordinal clock on a metric one.

## Clocks and ticks

To define a domain, declare a family with one constructor that takes no arguments, as the test at the end of this module does for an acquisition clock and a presentation clock. The domain is then a type argument of `Clock` and `Tick`, so a tick of one domain is rejected where a tick of another is expected.

```qvr
import std.data as D
import std.math as Math

export index Scale = Metric | Ordinal

export record Run {session : String, run : String}

export family Clock[C : Type](k : Scale) : Type
    constructor MetricClock : C * Run * String * Real -> Clock[C](Metric)
    constructor OrdinalClock : C * Run * String -> Clock[C](Ordinal)

export family Tick[V : Type] : Type deriving (Eq)
    constructor Tick : Int -> Tick[V]
```

## Problems

The operations of this package return a `Result` whose error is one of the problems below. `WrongRun`, for instance, is the result of relating clocks from two runs, and `UnknownTick` that of looking up a tick without a recorded time.

```qvr
export family Problem : Type deriving (Eq)
    constructor InvalidTime : Problem
    constructor WrongRun : Problem
    constructor InvalidClockMap : Problem
    constructor UnitMismatch : Problem
    constructor NonIncreasingKnots : Problem
    constructor TooFewPairs : Problem
    constructor OffGrid : Problem
    constructor NotSubclock : Problem
    constructor UnknownTick : Problem
```

## Constructing and reading clocks

`metric` checks that a unit is finite and positive before building a clock. The remaining functions read a clock's fields.

```qvr
export define finite(x : Real) : Bool !{} =
    let inf <- Math.inf()
    return -inf < x && x < inf

export define metric[C : Type](tag : C, run : Run, name : String, seconds : Real) : D.Result[Problem, Clock[C](Metric)] !{} =
    let valid <- finite(seconds)
    if valid && seconds > 0.0 then
        return D.Ok(MetricClock(tag, run, name, seconds))
    else
        return D.Err(InvalidTime)

export define run_of[C : Type, k : Scale](clock : Clock[C](k)) : Run !{} =
    case clock
        MetricClock(_, run, _, _) =>
            return run
        OrdinalClock(_, run, _) =>
            return run

export define name_of[C : Type, k : Scale](clock : Clock[C](k)) : String !{} =
    case clock
        MetricClock(_, _, name, _) =>
            return name
        OrdinalClock(_, _, name) =>
            return name

export define seconds_per_unit[C : Type](clock : Clock[C](Metric)) : Real !{} =
    case clock
        MetricClock(_, _, _, seconds) =>
            return seconds

export define tick_index[V : Type](tick : Tick[V]) : Int !{} =
    case tick
        Tick(index) =>
            return index
```

## Comparing clocks

Two clocks of any domains belong to the same run when their session and run identifiers agree. Two metric clocks of one domain have interchangeable readings when their units agree as well, which `same_metric` checks.

```qvr
export define same_run[C : Type, E : Type, k : Scale, l : Scale](a : Clock[C](k), b : Clock[E](l)) : Bool !{} =
    let first <- run_of[C, k](a)
    let second <- run_of[E, l](b)
    return first.session == second.session && first.run == second.run

export define same_metric[C : Type](a : Clock[C](Metric), b : Clock[C](Metric)) : Bool !{} =
    let run <- same_run[C, C, Metric, Metric](a, b)
    let first <- seconds_per_unit[C](a)
    let second <- seconds_per_unit[C](b)
    return run && first == second
```

## Example

The test builds an acquisition clock and an ordinal presentation clock in one run. The two clocks are in the same run, a clock with a unit of $-1$ is refused, and the acquisition clock does not match the same device in another run.

```qvr
family Acquisition : Type
    constructor Acquisition : Acquisition

family Presentation : Type
    constructor Presentation : Presentation

define clock_checks() : Bool !{} =
    let run : Run = {session = "session", run = "run-1"}
    let other : Run = {session = "session", run = "run-2"}
    let good <- metric[Acquisition](Acquisition, run, "receiver", 1.0)
    let invalid <- metric[Acquisition](Acquisition, run, "receiver", -1.0)
    case (good, invalid)
        (D.Ok(clock), D.Err(InvalidTime)) =>
            let elsewhere = MetricClock(Acquisition, other, "receiver", 1.0)
            let presentation = OrdinalClock(Presentation, run, "presentation")
            let matches <- same_run[Acquisition, Presentation, Metric, Ordinal](clock, presentation)
            let crosses <- same_metric[Acquisition](clock, elsewhere)
            let name <- name_of[Acquisition, Metric](clock)
            return matches && not crosses && name == "receiver"
        _ =>
            return false

test "clock units and run identity are checked" [numbers=float64] =
    expect clock_checks()
```

## Package references

- Siegel, A. F. (1982). Robust regression using repeated medians. *Biometrika*, 69(1), 242–244. [doi:10.1093/biomet/69.1.242](https://doi.org/10.1093/biomet/69.1.242)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).

### Specifications

- *Extensible Data Format (XDF)*. Defines collection times and signed offsets in `ClockOffset` chunks, with the offset added to the stream's timestamps. [XDF format specification](https://github.com/sccn/xdf/wiki/Specifications#clockoffset-chunk)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).
- *Layers acquisition lexicon*. Defines an offset in nanoseconds and a drift in parts per billion for each stream, relative to the session's clock. [Layers acquisition stream](https://docs.layers.pub/lexicons/acquisition/#stream)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).
