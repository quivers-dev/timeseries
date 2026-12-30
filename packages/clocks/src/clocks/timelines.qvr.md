---
title: "Timelines"
description: "Types of times ordered as a total preorder, with or without a time that never comes, functors that count the failures of those laws, and the times of one metric clock and the ticks of one ordinal clock as instances."
---

A program that only orders times, such as one that cuts a history at a time or checks that inputs arrive in order, does not need a clock. It needs a type of times and a way to say whether one time is at or before another. This module states that requirement as the signature `Timeline` and shows that the times of one clock of this package, in one run, meet it.

Some programs also need a time for an event that does not occur, which must be at or after every other time. The signature `ExtendedTimeline` adds that time to a timeline, and the times of one metric clock meet it as well once the reading $+\infty$ is admitted.

## Timelines and their laws

A `Timeline` has a type of times, `Time`, and an operation `before(s, t)`, which holds when $s$ is at or before $t$. Every instance must order its times as a [total preorder](https://en.wikipedia.org/wiki/Total_preorder), that is, `before` must be reflexive, total, and transitive. Two times may be at the same moment without being equal, so the order need not be antisymmetric.

The type checker establishes that an instance has the two members and does not establish the law. `Order(K)` counts the failures of the law at three times $s$, $t$, and $u$: reflexivity at $s$, totality at $s$ and $t$, and transitivity through $s$, $t$, and $u$. A total preorder has no failure at any three times, and so a property that finds a count of zero supports the law at the times that it lists.

An `ExtendedTimeline` is a timeline with a top: `never()` is a time at or after every time, the time of an event that does not occur. `Top(K)` counts the failures of that law at a time $t$. It counts one when $t$ is not at or before `never()`, one when `never()` is not at or before itself, and one when `never()` is at or before $t$ though $t$ is not at or before `never()`. The members of both signatures and both counts have the empty effect row.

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

#! A timeline with a top: `never()` is a time at or after every time, the
#! time of an event that does not occur. `Top(K)` counts the failures of that
#! law at a time.
export signature ExtendedTimeline
    include Timeline
    define never() : Time !{}

#! The failures of the top law at t: t at or before never, and never at or
#! before t only when t is at never.
export module Top(K : ExtendedTimeline)
    export define failures(t : K.Time) : Int !{} =
        let top <- K.never()
        let below <- K.before(t, top)
        let above <- K.before(top, t)
        let back <- K.before(top, top)
        return select(below, 0, 1) + select(back, 0, 1) + select(above && not below, 1, 0)
```

## The times of one clock

Readings of two clocks, or of one device in two runs, are not comparable, as the [root module](../clocks.qvr.md) explains. A timeline built from a clock thus fixes the clock and its run. `MetricRun` and `OrdinalRun` are the signatures of a module that gives one metric or one ordinal clock, and `MetricTimes(R)`, `ExtendedMetricTimes(R)`, and `OrdinalTicks(R)` give the times of that clock as a timeline.

Each result is sealed by its signature, `MetricTimeline`, `ExtendedMetricTimeline`, or `OrdinalTimeline`, so that its type of times is abstract. A time can be made only by the result's `at` or `at_all`, which place it on the clock of `R`, or by `never()`, and the type checker refuses a time made for one clock where a time of another is expected. Times on different clocks or runs thus cannot be compared, and `before` needs no case for them. Two applications of one of these functors to the same module `R` have the same type of times.

A metric time is a reading of the clock of `R`. `at` returns `InvalidTime` when the clock's unit is not finite and positive or when the reading is not finite. An undefined reading is not at or before itself, and so it would make `before` fail the law, and the time elapsed between two equal infinite readings is undefined. `before` compares readings, `reading` returns the reading, and `seconds(s, t)` gives $u\,(t - s)$ for the clock's unit $u$.

`at_all` makes the times of a tensor of readings in one call. It returns `InvalidTime` when the unit is not finite and positive or when any reading is not finite, and it otherwise holds the time of each reading at the position of that reading. `earliest` returns the position of the least time of a tensor, which is the first such position when several times are equal, and it returns `D.None` for an empty tensor.

`ExtendedMetricTimes(R)` has the same operations and the time `never()`, whose reading is $+\infty$. Its `at` and `at_all` accept a finite reading and $+\infty$, and they return `InvalidTime` for NaN, for $-\infty$, and for every reading when the unit of the clock is not finite and positive. Its `seconds` returns a `Result`. The value is $u\,(t - s)$ between two finite times, $+\infty$ from a finite time to `never()`, and $-\infty$ from `never()` to a finite time, and the difference of `never()` and `never()`, which is not defined, is `InvalidTime`.

An ordinal time is a tick of the clock of `R`. `at` accepts every tick, `tick` returns the tick of a time, and `before` compares the tick indices. `OrdinalTimeline` has the domain of the clock as its family `Domain`, which the ascription of `OrdinalTicks` equates with `R.Domain`. Every operation of the three results has the empty effect row.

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
    define at_all[n : Nat](readings : Real[Fin n]) : D.Result[C.Problem, Time[Fin n]] !{}
    define earliest[n : Nat](times : Time[Fin n]) : D.Option[Int] !{}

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

    export define at_all[n : Nat](readings : Real[Fin n]) : D.Result[C.Problem, Time[Fin n]] !{} =
        let clock <- R.clock()
        let scale <- C.seconds_per_unit[R.Domain](clock)
        let scale_finite <- C.finite(scale)
        let finite <- traverse(readings, r -> C.finite(r))
        let refused = sum(select(finite, 0, 1))
        if scale_finite && scale > 0.0 && refused == 0 then
            return D.Ok(for i : Fin n. At(readings[i]))
        else
            return D.Err(C.InvalidTime)

    export define earliest[n : Nat](times : Time[Fin n]) : D.Option[Int] !{} =
        let values <- traverse(times, t -> reading(t))
        if length(times) == 0 then
            return D.None
        else
            return D.Some(int(argmin(values)))

#! The times of one metric clock and a time that never comes: a metric
#! timeline whose `at` also accepts the reading +inf, which is `never()`.
#! `seconds` is u (t - s) for the unit u, +inf to never and -inf from never,
#! and it refuses the difference of never and never, which is not defined.
export signature ExtendedMetricTimeline
    include ExtendedTimeline
    define at(reading : Real) : D.Result[C.Problem, Time] !{}
    define reading(t : Time) : Real !{}
    define seconds(s : Time, t : Time) : D.Result[C.Problem, Real] !{}
    define at_all[n : Nat](readings : Real[Fin n]) : D.Result[C.Problem, Time[Fin n]] !{}
    define earliest[n : Nat](times : Time[Fin n]) : D.Option[Int] !{}

# A reading that ExtendedMetricTimes accepts: finite or +inf.
define extended_reading(reading : Real) : Bool !{} =
    let finite <- C.finite(reading)
    let infinity <- Math.inf()
    return finite || reading == infinity

export module ExtendedMetricTimes(R : MetricRun) :> ExtendedMetricTimeline
    export family Time : Type
        constructor At : Real -> Time

    define unit_valid() : Bool !{} =
        let clock <- R.clock()
        let scale <- C.seconds_per_unit[R.Domain](clock)
        let scale_finite <- C.finite(scale)
        return scale_finite && scale > 0.0

    export define at(reading : Real) : D.Result[C.Problem, Time] !{} =
        let clocked <- unit_valid()
        let admitted <- extended_reading(reading)
        if clocked && admitted then
            return D.Ok(At(reading))
        else
            return D.Err(C.InvalidTime)

    export define never() : Time !{} =
        let infinity <- Math.inf()
        return At(infinity)

    export define reading(t : Time) : Real !{} =
        case t
            At(value) =>
                return value

    export define before(s : Time, t : Time) : Bool !{} =
        let a <- reading(s)
        let b <- reading(t)
        return a <= b

    export define seconds(s : Time, t : Time) : D.Result[C.Problem, Real] !{} =
        let clock <- R.clock()
        let scale <- C.seconds_per_unit[R.Domain](clock)
        let a <- reading(s)
        let b <- reading(t)
        let infinity <- Math.inf()
        if a == infinity && b == infinity then
            return D.Err(C.InvalidTime)
        else
            return D.Ok(scale * (b - a))

    export define at_all[n : Nat](readings : Real[Fin n]) : D.Result[C.Problem, Time[Fin n]] !{} =
        let clocked <- unit_valid()
        let admitted <- traverse(readings, r -> extended_reading(r))
        let refused = sum(select(admitted, 0, 1))
        if clocked && refused == 0 then
            return D.Ok(for i : Fin n. At(readings[i]))
        else
            return D.Err(C.InvalidTime)

    export define earliest[n : Nat](times : Time[Fin n]) : D.Option[Int] !{} =
        let values <- traverse(times, t -> reading(t))
        if length(times) == 0 then
            return D.None
        else
            return D.Some(int(argmin(values)))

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

The block below takes a presentation clock in seconds, a receiver clock in milliseconds, and an ordinal clock of word positions, all in one run, and a clock whose unit is zero. It applies the functors of this module to the modules that give these clocks.

The first two properties check that `Order` finds no failure for the times of the presentation clock at every triple of four readings and for the word positions at every triple of four ticks (64 assignments each). The first test checks that times of one clock are ordered by their readings and that `seconds` scales the difference of readings by the unit: the readings $0.5$ and $2$ of the presentation clock are $1.5$ seconds apart, as are the readings $500$ and $2000$ of the receiver clock. The second test checks that `at` refuses an infinite and an undefined reading, and every reading of the clock whose unit is zero, with `InvalidTime`. The third test checks the order of ticks.

The next two properties concern the times of the presentation clock with `never()`. The first checks that `Order` finds no failure at every triple of the readings $-1$, $0$, $1/2$, $3$, and $+\infty$ (125 assignments), and the second that `Top` finds no failure at each of these five times and at `never()`. The fourth test applies `Top` to a timeline over the real numbers whose claimed top is the time $1$. It requires two failures at the time $2$, which is not at or before the claimed top though the claimed top is at or before it, and none at $1/2$ or at $1$.

The fifth test checks that `at` of $+\infty$ gives a time that is at `never()` in both directions and whose reading is $+\infty$. It also checks that NaN, $-\infty$, and both a finite reading and $+\infty$ on the clock whose unit is zero are refused with `InvalidTime`. The sixth test checks the four cases of the extended `seconds`: $1.5$ between the readings $0.5$ and $2$, $+\infty$ to `never()`, $-\infty$ from it, and `InvalidTime` between `never()` and itself.

The seventh, eighth, and ninth tests concern tensors of times. For the readings $2$, $0.5$, $0.5$, and $3$, `earliest` returns position 1, the first of the two least times, and the time that `at_all` holds at position 3 is at the time that `at` makes from the reading $3$. A tensor with an infinite or an undefined reading, and a tensor on the clock whose unit is zero, are refused with `InvalidTime`, and an empty tensor has times and no earliest one.

With `never()`, the tensor of $+\infty$, $2$, and $+\infty$ has its earliest time at position 1, and a tensor of two times at `never()` has it at position 0. A tensor with NaN or $-\infty$ is refused, as is one on the clock whose unit is zero.

The last test applies `MetricTimes` a second time to the module of the presentation clock and checks that the two results have one type of times. Each result compares and measures the times that the other makes, `earliest` of one takes a tensor that holds a time of each, and `Order` finds no failure at them.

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

module SecondsAgain = MetricTimes(Shown)
module Extended = ExtendedMetricTimes(Shown)
module ExtendedUnclocked = ExtendedMetricTimes(Stopped)
module ExtendedOrder = Order(Extended)
module ExtendedTop = Top(Extended)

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

# The reading at a code: -1, 0, 1/2 and 3 for 0 to 3, and +inf for 4.
define extended_reading_at(code : Int) : Real !{} =
    let infinity <- Math.inf()
    let readings = [-1.0, 0.0, 0.5, 3.0]
    if code == 4 then
        return infinity
    else
        return readings[code]

# The failures of the order law at three extended times, or -1 when one is
# refused.
define extended_failures(i : Int, j : Int, k : Int) : Int !{} =
    let r <- extended_reading_at(i)
    let s <- extended_reading_at(j)
    let u <- extended_reading_at(k)
    let a <- Extended.at(r)
    let b <- Extended.at(s)
    let c <- Extended.at(u)
    case (a, b, c)
        (D.Ok(x), D.Ok(y), D.Ok(z)) =>
            ExtendedOrder.failures(x, y, z)
        _ =>
            let refused = -1
            return refused

define extended_lawful(i : Int, j : Int, k : Int) : Bool !{} =
    let count <- extended_failures(i, j, k)
    return count == 0

define topped(i : Int) : Bool !{} =
    let r <- extended_reading_at(i)
    let a <- Extended.at(r)
    let top <- Extended.never()
    let at_top <- ExtendedTop.failures(top)
    case a
        D.Ok(x) =>
            let count <- ExtendedTop.failures(x)
            return count == 0 && at_top == 0
        D.Err(_) =>
            return false

property "the times of one clock with never form a total preorder" [numbers=float64] forall (i : Int in [0, 1, 2, 3, 4], j : Int in [0, 1, 2, 3, 4], k : Int in [0, 1, 2, 3, 4]) =
    expect extended_lawful(i, j, k)

property "never is at or after every time of the clock" [numbers=float64] forall (i : Int in [0, 1, 2, 3, 4]) =
    expect topped(i)

# A timeline whose claimed top, the time 1, is not after the time 2: Top
# counts two failures at 2 (2 is not before it, and it is before 2) and none
# at 1/2 or at 1.
module FalseTop : ExtendedTimeline
    export family Time : Type = Real
    export define before(s : Time, t : Time) : Bool !{} =
        return s <= t
    export define never() : Time !{} =
        return 1.0

module FalseTopLaw = Top(FalseTop)

define false_top_refused() : Bool !{} =
    let above <- FalseTopLaw.failures(2.0)
    let below <- FalseTopLaw.failures(0.5)
    let at <- FalseTopLaw.failures(1.0)
    return above == 2 && below == 0 && at == 0

test "the top law counts the failures of a claimed top that a time passes" =
    expect false_top_refused()

# +inf is never; NaN, -inf and every reading of a clock whose unit is zero
# give no time.
define extended_refusals() : Bool !{} =
    let infinity <- Math.inf()
    let missing <- Math.nan()
    let endless <- Extended.at(infinity)
    let undefined <- Extended.at(missing)
    let backward <- Extended.at(0.0 - infinity)
    let stopped <- ExtendedUnclocked.at(1.0)
    let stopped_never <- ExtendedUnclocked.at(infinity)
    case (endless, undefined, backward, stopped, stopped_never)
        (D.Ok(e), D.Err(C.InvalidTime), D.Err(C.InvalidTime), D.Err(C.InvalidTime), D.Err(C.InvalidTime)) =>
            let top <- Extended.never()
            let up <- Extended.before(e, top)
            let down <- Extended.before(top, e)
            let read <- Extended.reading(e)
            return up && down && read == infinity
        _ =>
            return false

test "+inf is never, and NaN, -inf and a clock whose unit is zero give no time" [numbers=float64] =
    expect extended_refusals()

# Half a second and two seconds, and never: the elapsed time between two
# times, to never, from never, and the refused difference of never and never.
define extended_seconds() : Bool !{} =
    let infinity <- Math.inf()
    let early <- Extended.at(0.5)
    let late <- Extended.at(2.0)
    let top <- Extended.never()
    case (early, late)
        (D.Ok(s), D.Ok(t)) =>
            let between <- Extended.seconds(s, t)
            let onward <- Extended.seconds(s, top)
            let backward <- Extended.seconds(top, t)
            let absent <- Extended.seconds(top, top)
            case (between, onward, backward, absent)
                (D.Ok(a), D.Ok(b), D.Ok(c), D.Err(C.InvalidTime)) =>
                    return a == 1.5 && b == infinity && c == 0.0 - infinity
                _ =>
                    return false
        _ =>
            return false

test "the elapsed time to never is +inf, from never -inf, and between never and never refused" [numbers=float64] =
    expect extended_seconds()

# Times over a plate: at_all agrees with at at each reading, refuses a tensor
# with one non-finite reading, and earliest finds the first least time.
define plated_times() : Bool !{} =
    let infinity <- Math.inf()
    let missing <- Math.nan()
    let times <- Seconds.at_all[4]([2.0, 0.5, 0.5, 3.0])
    let endless <- Seconds.at_all[2]([0.5, infinity])
    let undefined <- Seconds.at_all[2]([missing, 0.5])
    let stopped <- Unclocked.at_all[1]([1.0])
    case (times, endless, undefined, stopped)
        (D.Ok(ts), D.Err(C.InvalidTime), D.Err(C.InvalidTime), D.Err(C.InvalidTime)) =>
            let first <- Seconds.earliest[4](ts)
            let late <- Seconds.at(3.0)
            let read <- Seconds.reading(ts[3])
            case (first, late)
                (D.Some(position), D.Ok(three)) =>
                    let same <- Seconds.before(ts[3], three)
                    let back <- Seconds.before(three, ts[3])
                    return position == 1 && same && back && read == 3.0
                _ =>
                    return false
        _ =>
            return false

test "times over a plate agree with at, refuse a non-finite reading, and the earliest is the first least" [numbers=float64] =
    expect plated_times()

# An empty plate has times and no earliest.
define empty_plate() : Bool !{} =
    let readings : Real[Fin 0] = for i : Fin 0. 0.0
    let times <- Seconds.at_all[0](readings)
    let extended <- Extended.at_all[0](readings)
    case (times, extended)
        (D.Ok(ts), D.Ok(es)) =>
            let first <- Seconds.earliest[0](ts)
            let top <- Extended.earliest[0](es)
            case (first, top)
                (D.None, D.None) =>
                    return true
                _ =>
                    return false
        _ =>
            return false

test "an empty plate has times and no earliest" [numbers=float64] =
    expect empty_plate()

# Extended times over a plate: never loses to every time, a plate of nevers
# has its first position earliest, and NaN or -inf refuses the plate.
define plated_extended() : Bool !{} =
    let infinity <- Math.inf()
    let missing <- Math.nan()
    let deadlines <- Extended.at_all[3]([infinity, 2.0, infinity])
    let idle <- Extended.at_all[2]([infinity, infinity])
    let undefined <- Extended.at_all[2]([0.5, missing])
    let backward <- Extended.at_all[2]([0.0 - infinity, 0.5])
    let stopped <- ExtendedUnclocked.at_all[1]([1.0])
    case (deadlines, idle, undefined, backward, stopped)
        (D.Ok(ds), D.Ok(is), D.Err(C.InvalidTime), D.Err(C.InvalidTime), D.Err(C.InvalidTime)) =>
            let first <- Extended.earliest[3](ds)
            let none_due <- Extended.earliest[2](is)
            let top <- Extended.never()
            let idle_top <- Extended.before(top, is[1])
            case (first, none_due)
                (D.Some(a), D.Some(b)) =>
                    return a == 1 && b == 0 && idle_top
                _ =>
                    return false
        _ =>
            return false

test "never loses every earliest, a plate of nevers has its first position earliest, and NaN or -inf refuses the plate" [numbers=float64] =
    expect plated_extended()

# Two applications of MetricTimes to one run module have one type of times:
# the times of SecondsAgain are those of Seconds, so each module compares,
# measures and places the other's times.
define shared_times() : Bool !{} =
    let early <- Seconds.at(0.5)
    let late <- SecondsAgain.at(2.0)
    case (early, late)
        (D.Ok(s), D.Ok(t)) =>
            let forward <- SecondsAgain.before(s, t)
            let backward <- Seconds.before(t, s)
            let elapsed <- SecondsAgain.seconds(s, t)
            let mixed : Seconds.Time[Fin 2] = [t, s]
            let first <- SecondsAgain.earliest[2](mixed)
            let count <- SecondsOrder.failures(s, t, s)
            case first
                D.Some(position) =>
                    return forward && not backward && elapsed == 1.5 && position == 1 && count == 0
                D.None =>
                    return false
        _ =>
            return false

test "two applications of MetricTimes to one run module have one type of times" [numbers=float64] =
    expect shared_times()
```

The type checker makes two further refusals, which no test in a module can state because a module that contains either does not check. A time of `Seconds` passed where a time of `Milliseconds` is expected is refused when the module is checked, as is a time built with `At` outside `MetricTimes`, since the sealed result hides the constructor. The host check `checks/test_refusals.py` adds each of these two uses to a module that declares both clocks, and it requires the type checker to refuse each.
