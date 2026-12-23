---
title: "Clock domains and runs"
description: "Typed metric and ordinal clocks, each tied to one run, so that readings from different time bases cannot be mixed."
---

Two timestamps can be compared only when their clocks have been related. An experiment usually involves several clocks: the display computer records when each word appeared, the amplifier counts samples, and the scanner counts volumes. A reading taken on one of these clocks says nothing about a reading on another until a map between the two is known, and the same holds for two sessions of one device, whose origins differ.

This module gives each clock a type and a run, so that a program cannot combine such readings by accident. A clock domain is the type of a time base, such as the presentation computer or the amplifier. A run is one use of that base, with its own origin. An amplifier can thus have the same domain in every session, though its zero falls at a different moment in each.

Clocks are of two kinds. A metric clock measures durations: it records its unit $u > 0$ in seconds, so that a reading $t$ lies $u\,t$ seconds after the clock's origin and two readings $t$ and $t'$ are $u\,(t' - t)$ seconds apart. An ordinal clock gives only an order. Its readings are integer ticks, such as word positions, and the difference between two ticks is not a duration.

[`clocks.maps`](clocks/maps.qvr.md) relates metric clocks to one another, and [`clocks.grids`](clocks/grids.qvr.md) places the ticks of an ordinal clock on a metric one.

## Clocks and ticks

To define a domain, declare a family with one constructor that takes no arguments, as the test at the end of this module does for an acquisition clock and a presentation clock. The domain is then a type argument of `Clock` and `Tick`, and so the type checker rejects a tick of one domain where a tick of another is expected. The run, by contrast, is a value: a `Run` is a pair of session and run identifiers, and agreement between runs is checked when a program executes.

The definitions below declare the two scales, the run record, the clock family indexed by its scale, and the tick family. A `MetricClock` holds its domain tag, its run, a name, and its unit in seconds, and an `OrdinalClock` holds the first three of these.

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

Both constructors are exported, so a program can match on a clock or build one directly. A `MetricClock` built directly has an unchecked unit, and the operations that depend on the unit check it again where they need it.

## Problems

Every checked operation of the package returns a `Result` whose error is one of the constructors of `Problem`, declared below.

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

The modules that return these errors assign them as follows.

| Problem | Returned when |
|---|---|
| `InvalidTime` | a unit, time, duration, or fitted coefficient is not finite, a unit or duration is not positive, or a table of ticks and times does not increase |
| `WrongRun` | two clocks that an operation relates belong to different runs |
| `InvalidClockMap` | a unit, offset, or knot of a map is not finite, a slope is not finite and positive, or a drift tolerance is negative or not finite |
| `UnitMismatch` | a slope lies outside the drift tolerance, or the maps being composed disagree on the unit of the intermediate clock |
| `NonIncreasingKnots` | the knots of a piecewise map do not increase strictly in both coordinates, or there are fewer than two of them |
| `TooFewPairs` | a fit has fewer than two pairs, or all of its source readings are equal |
| `OffGrid` | a grid has an invalid origin, unit, or rate, or a time has no nearest position on the grid |
| `NotSubclock` | one grid is not a subgrid of another |
| `UnknownTick` | a placement has no time for a tick |

## Constructing and reading clocks

`finite` holds of a real number that is neither infinite nor NaN, that is, of the numbers $x$ with $x - x = 0$. It calls the `finite` of `std.math` and evaluates no infinite value, so a test under exact arithmetic can call it. `metric` builds a metric clock when the unit is finite and positive and returns `InvalidTime` otherwise. The remaining functions read the fields of a clock or a tick, and none of them can fail.

```qvr
export define finite(x : Real) : Bool !{} =
    Math.finite(x)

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

`same_run` holds of two clocks, of any domains and scales, whose session and run identifiers are equal as strings. `same_metric` holds of two metric clocks of one domain that share a run and have equal units, in which case a reading of one is a reading of the other. The comparison of units is exact, so two units that differ by rounding are different units.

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

The first test builds a metric acquisition clock and an ordinal presentation clock in one run. It checks that `metric` accepts a unit of $1$ and refuses a unit of $-1$ with `InvalidTime`, that the two clocks are in the same run, and that `name_of` returns the name the clock was given.

The same test compares the acquisition clock with three metric clocks of its domain through `same_metric`. The comparison fails for a clock of the same device in another run and for a clock of its own run whose unit is a millisecond, and it holds for the clock itself. The second test requires `metric` to refuse a unit of zero, an infinite unit, and a NaN unit with `InvalidTime`.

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
            let millis = MetricClock(Acquisition, run, "receiver", 0.001)
            let rescaled <- same_metric[Acquisition](clock, millis)
            let itself <- same_metric[Acquisition](clock, clock)
            let name <- name_of[Acquisition, Metric](clock)
            return matches && not crosses && not rescaled && itself && name == "receiver"
        _ =>
            return false

test "clock units and run identity are checked" [numbers=float64] =
    expect clock_checks()

define degenerate_units() : Bool !{} =
    let run : Run = {session = "session", run = "run-1"}
    let infinite <- Math.inf()
    let missing <- Math.nan()
    let zero <- metric[Acquisition](Acquisition, run, "receiver", 0.0)
    let unbounded <- metric[Acquisition](Acquisition, run, "receiver", infinite)
    let undefined <- metric[Acquisition](Acquisition, run, "receiver", missing)
    case (zero, unbounded, undefined)
        (D.Err(InvalidTime), D.Err(InvalidTime), D.Err(InvalidTime)) =>
            return true
        _ =>
            return false

test "a zero, infinite, or undefined unit is refused" [numbers=float64] =
    expect degenerate_units()
```

## Package references

- Siegel, A. F. (1982). Robust regression using repeated medians. *Biometrika*, 69(1), 242–244. [doi:10.1093/biomet/69.1.242](https://doi.org/10.1093/biomet/69.1.242)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).

### Specifications

- *Extensible Data Format (XDF)*. Defines collection times and signed offsets in `ClockOffset` chunks, with the offset added to the stream's timestamps. [XDF format specification](https://github.com/sccn/xdf/wiki/Specifications#clockoffset-chunk)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).
- *Layers acquisition lexicon*. Defines an offset in nanoseconds and a drift in parts per billion for each stream, relative to the session's clock. [Layers acquisition stream](https://docs.layers.pub/lexicons/acquisition/#stream)
  Cited in [`clocks.sync`](clocks/sync.qvr.md).
