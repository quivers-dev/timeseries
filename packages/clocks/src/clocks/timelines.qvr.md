---
title: "Timelines"
description: "Types of times ordered as a total preorder, a functor counting failures of that law, and the times of one metric clock and the ticks of one ordinal clock as instances."
---

A program that only orders times, such as one that cuts a history at a time or checks that inputs arrive in order, needs less than a clock: it needs a type of times and a way to say whether one time is at or before another. This module states that requirement as the signature `Timeline` and shows that the times of one clock of this package, in one run, meet it.

## Timelines and their law

A `Timeline` has a type of times and an operation `before`. Every instance must order its times as a [total preorder](https://en.wikipedia.org/wiki/Total_preorder), that is, `before` must be reflexive, total, and transitive. Two times may be at the same moment without being equal, so the order need not be antisymmetric. `Order(K)` counts the failures of the law at three times $s$, $t$, and $u$: reflexivity at $s$, totality at $s$ and $t$, and transitivity through $s$, $t$, and $u$. A total preorder has no failure at any three times.

```qvr
import clocks as C
import std.data as D
import std.math as Math

#! A type of times and whether one time is at or before another. Every
#! instance must order its times as a total preorder: `before` is
#! reflexive, total and transitive. `Order(K)` counts the failures of the law.
export signature Timeline
    family Time : Type
    define before(s : Time, t : Time) : Bool !{}

#! The failures of the order law of a timeline at three times: reflexivity at
#! s, totality at s and t, and transitivity through s, t and u.
export module Order(K : Timeline)
    export define failures(s : K.Time, t : K.Time, u : K.Time) : Int !{} =
        let same <- K.before(s, s)
        let forward <- K.before(s, t)
        let backward <- K.before(t, s)
        let onward <- K.before(t, u)
        let through <- K.before(s, u)
        let reflexive = select(same, 0, 1)
        let total = select(forward || backward, 0, 1)
        let transitive = select(forward && onward && not through, 1, 0)
        return reflexive + total + transitive
```

## The times of one clock

Readings of two clocks, or of one device in two runs, are not comparable, as the [root module](../clocks.qvr.md) explains. A timeline built from a clock therefore fixes the clock and its run. `MetricRun` and `OrdinalRun` are the signatures of a module that names one metric or one ordinal clock, and `MetricTimes(R)` and `OrdinalTicks(R)` give the times of that clock as a timeline. Each result is sealed, so that its type of times is abstract: a time can be made only by the result's `at`, which places it on the clock of `R`, and the type checker refuses a time of one result where a time of another is expected. Times on different clocks or runs thus cannot be compared, and `before` needs no case for them.

A metric time is a reading of the clock of `R`. `at` returns `InvalidTime` when the clock's unit is not finite and positive or when the reading is not finite, since an infinite or undefined reading would make `before` fail the law. `before` compares readings, `reading` returns the reading, and `seconds(s, t)` gives $u\,(t - s)$ for the clock's unit $u$. An ordinal time is a tick of the clock of `R`, `at` accepts every tick, and `before` compares the tick indices.

```qvr
#! One metric clock of one run.
export signature MetricRun
    family Domain : Type
    define clock() : C.Clock[Domain](C.Metric) !{}

#! The times of one metric clock: a timeline whose times are made by `at`.
export signature MetricTimeline
    include Timeline
    define at(reading : Real) : D.Result[C.Problem, Time] !{}
    define reading(t : Time) : Real !{}
    define seconds(s : Time, t : Time) : Real !{}

export module MetricTimes(R : MetricRun) :> MetricTimeline
    export family Time : Type
        constructor At : Real -> Time

    export define at(reading : Real) : D.Result[C.Problem, Time] !{} =
        let clock <- R.clock()
        let scale <- C.seconds_per_unit[R.Domain](clock)
        let scale_finite <- C.finite(scale)
        let finite <- C.finite(reading)
        if scale_finite && scale > 0.0 && finite then
            return D.Ok(At(reading))
        else
            return D.Err(C.InvalidTime)

    export define reading(t : Time) : Real !{} =
        case t
            At(value) =>
                return value

    export define before(s : Time, t : Time) : Bool !{} =
        let a <- reading(s)
        let b <- reading(t)
        return a <= b

    export define seconds(s : Time, t : Time) : Real !{} =
        let clock <- R.clock()
        let scale <- C.seconds_per_unit[R.Domain](clock)
        let a <- reading(s)
        let b <- reading(t)
        return scale * (b - a)

#! One ordinal clock of one run.
export signature OrdinalRun
    family Domain : Type
    define clock() : C.Clock[Domain](C.Ordinal) !{}

#! The ticks of one ordinal clock: a timeline whose times are made by `at`.
export signature OrdinalTimeline
    include Timeline
    family Domain : Type
    define at(tick : C.Tick[Domain]) : Time !{}
    define tick(t : Time) : C.Tick[Domain] !{}

export module OrdinalTicks(R : OrdinalRun) :> OrdinalTimeline with family Domain = R.Domain
    export family Domain : Type = R.Domain
    export family Time : Type
        constructor On : C.Tick[R.Domain] -> Time

    export define at(tick : C.Tick[R.Domain]) : Time !{} =
        return On(tick)

    export define tick(t : Time) : C.Tick[R.Domain] !{} =
        case t
            On(value) =>
                return value

    export define before(s : Time, t : Time) : Bool !{} =
        let a <- tick(s)
        let b <- tick(t)
        let i <- C.tick_index[R.Domain](a)
        let j <- C.tick_index[R.Domain](b)
        return i <= j
```

## Examples

The block below takes a presentation clock in seconds, a receiver clock in milliseconds, and an ordinal clock of word positions, all in one run, and a clock whose unit is zero. The first two properties check that `Order` finds no failure for the times of the presentation clock at every triple of four readings and for the word positions at every triple of four ticks (64 assignments each). The first test checks that times of one clock are ordered by their readings and that `seconds` scales the difference of readings by the unit, and the second that `at` refuses an infinite and an undefined reading, and every reading of the clock whose unit is zero, with `InvalidTime`. The third test checks the order of ticks.

```qvr
family Presentation : Type
    constructor Presentation : Presentation

family Receiver : Type
    constructor Receiver : Receiver

family Word : Type
    constructor Word : Word

define session() : C.Run !{} =
    let run : C.Run = {session = "session", run = "run-1"}
    return run

module Shown : MetricRun
    export family Domain : Type = Presentation
    export define clock() : C.Clock[Presentation](C.Metric) !{} =
        let run <- session()
        return C.MetricClock(Presentation, run, "presentation", 1.0)

module Received : MetricRun
    export family Domain : Type = Receiver
    export define clock() : C.Clock[Receiver](C.Metric) !{} =
        let run <- session()
        return C.MetricClock(Receiver, run, "receiver", 0.001)

module Stopped : MetricRun
    export family Domain : Type = Receiver
    export define clock() : C.Clock[Receiver](C.Metric) !{} =
        let run <- session()
        return C.MetricClock(Receiver, run, "stopped", 0.0)

module Words : OrdinalRun
    export family Domain : Type = Word
    export define clock() : C.Clock[Word](C.Ordinal) !{} =
        let run <- session()
        return C.OrdinalClock(Word, run, "words")

module Seconds = MetricTimes(Shown)
module Milliseconds = MetricTimes(Received)
module Unclocked = MetricTimes(Stopped)
module Positions = OrdinalTicks(Words)

module SecondsOrder = Order(Seconds)
module PositionOrder = Order(Positions)

# The failures of the law at three readings of the presentation clock, or -1
# when the clock refuses one of them.
define metric_failures(s : Real, t : Real, u : Real) : Int !{} =
    let a <- Seconds.at(s)
    let b <- Seconds.at(t)
    let c <- Seconds.at(u)
    case (a, b, c)
        (D.Ok(x), D.Ok(y), D.Ok(z)) =>
            SecondsOrder.failures(x, y, z)
        _ =>
            let refused = -1
            return refused

define ordinal_failures(i : Int, j : Int, k : Int) : Int !{} =
    let a <- Positions.at(C.Tick[Word](i))
    let b <- Positions.at(C.Tick[Word](j))
    let c <- Positions.at(C.Tick[Word](k))
    PositionOrder.failures(a, b, c)

property "the times of one metric clock form a total preorder" forall (s : Real in [-1, 0, 1/2, 3], t : Real in [-1, 0, 1/2, 3], u : Real in [-1, 0, 1/2, 3]) =
    expect metric_failures(s, t, u) == 0 exactly

property "the ticks of one ordinal clock form a total preorder" forall (i : Int in [-1, 0, 2, 5], j : Int in [-1, 0, 2, 5], k : Int in [-1, 0, 2, 5]) =
    expect ordinal_failures(i, j, k) == 0 exactly

# Half a second and two seconds on the presentation clock, and 500 and 2000
# milliseconds on the receiver clock.
define metric_order() : Bool !{} =
    let early <- Seconds.at(0.5)
    let late <- Seconds.at(2.0)
    let first <- Milliseconds.at(500.0)
    let second <- Milliseconds.at(2000.0)
    case (early, late, first, second)
        (D.Ok(s), D.Ok(t), D.Ok(m), D.Ok(n)) =>
            let forward <- Seconds.before(s, t)
            let backward <- Seconds.before(t, s)
            let same <- Seconds.before(t, t)
            let elapsed <- Seconds.seconds(s, t)
            let received <- Milliseconds.seconds(m, n)
            let back <- Milliseconds.seconds(n, m)
            return forward && not backward && same && elapsed == 1.5 && received == 1.5 && back == -1.5
        _ =>
            return false

define refusals() : Bool !{} =
    let infinite <- Math.inf()
    let missing <- Math.nan()
    let unbounded <- Seconds.at(infinite)
    let undefined <- Seconds.at(missing)
    let stopped <- Unclocked.at(1.0)
    case (unbounded, undefined, stopped)
        (D.Err(C.InvalidTime), D.Err(C.InvalidTime), D.Err(C.InvalidTime)) =>
            return true
        _ =>
            return false

define ordinal_order() : Bool !{} =
    let third <- Positions.at(C.Tick[Word](2))
    let sixth <- Positions.at(C.Tick[Word](5))
    let forward <- Positions.before(third, sixth)
    let backward <- Positions.before(sixth, third)
    let back <- Positions.tick(sixth)
    let index <- C.tick_index[Word](back)
    return forward && not backward && index == 5

test "times of one metric clock are ordered by their readings and scaled by its unit" =
    expect metric_order()

test "an infinite or undefined reading, and a clock whose unit is zero, give no time" [numbers=float64] =
    expect refusals()

test "ticks of one ordinal clock are ordered by their indices" =
    expect ordinal_order()
```

A time of `Seconds` passed where a time of `Milliseconds` is expected is refused when the module is checked, as is a time built with `At` outside `MetricTimes`, since the sealed result hides the constructor.
