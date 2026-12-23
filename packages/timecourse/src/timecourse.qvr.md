---
title: "Streams on typed clocks"
description: "Timed streams whose type records point, interval, or sampled support, with evidence cuts that keep predictors from anticipating their input."
---

A list of times and values does not say how it should be read between its entries. Word onsets, fixations and the samples of an amplifier can all be stored as such a list, but a list of onsets says that nothing occurred between two entries, a list of fixations says that a state persisted, and a list of samples says nothing about the intervening time. This module defines a *stream*, a list of timed values on one [metric clock](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/src/clocks.qvr.md), whose type records which of these readings is intended. For values derived from linguistic input, a stream also records how much of that input each value depends on, so that a program can check that no predictor is placed before the evidence from which it was computed.

## What an entry asserts

A stream has one of three kinds of support, and each kind has its own form of entry. The table below gives the entry constructor for each support and the claim that such an entry makes about the time axis.

| Support | Entry | What the entry asserts |
|---|---|---|
| `Point` | `Event(t, v)` | an event at $t$; for real $v$, the measure $v\,\delta_t$, where $\delta_t$ is the [Dirac measure](https://en.wikipedia.org/wiki/Dirac_measure) at $t$ |
| `Interval` | `Held(t, t', v)` | the value $v$ throughout $[t, t')$ |
| `Sampled` | `Sample(t, v)` | a signal whose value at $t$ is $v$, with nothing said about other times |

Only an interval stream assigns a value to every moment that it covers. A function that needs such a value can thus require `Interval` support in its type, and a sampled stream must first be converted by a stated rule, such as the two in [`timecourse.reconstruction`](timecourse/reconstruction.qvr.md). The type checker enforces this separation, since the support is an index of the entry type and each constructor produces entries of exactly one support.

A stream may also declare its *extent* $[a, b)$, the half-open part of the axis over which it was observed. The extent distinguishes the absence of an event from the absence of an observation. An empty point stream with a declared extent says that no event occurred in $[a, b)$, while one with an undeclared extent says nothing.

## Evidence and availability

A value computed from language input has two times: the time at which it is placed on the clock and the amount of input from which it was computed. A parser's probability for the third word of a sentence, for instance, depends on three words, and so it cannot explain a response recorded before the third word appeared.

A `Mark` thus has an occurrence identifier, a value and an *availability* $k$. The availability is a tick of an ordinal clock, such as word position, which we refer to as the evidence clock. Two operations use it. The first, which we refer to as the *evidence cut* at $k$, keeps the entries that were available by $k$:

$$\mathsf{through}(S, k) = \{e \in S : \mathsf{available}(e) \leq k\}.$$

Cuts are nested, in that $\mathsf{through}(\mathsf{through}(S, k), k') = \mathsf{through}(S, \min(k, k'))$. This identity follows from the definition, because both cuts filter on the same integer.

The second operation compares the position of each mark with the position of its evidence. Given a [placement](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/src/clocks/grids.qvr.md#placements) $\pi$ of evidence ticks on the metric clock and a tolerance $\epsilon \geq 0$, an entry $e$ that starts at $t$ is *admissible* when

$$t \geq \pi(\mathsf{available}(e)) - \epsilon.$$

An entry that fails this condition lies earlier on the metric clock than the evidence on which it depends.

## Definitions

The declarations below fix these objects. `Timed[P](s)` is an entry with payload type `P` and support `s`, and `Stream[P, C0, s]` pairs a metric clock of domain `C0` with an extent and a list of entries. Since the clock domain is a type parameter, the type checker rejects a program that passes a stream on one clock to an operation that expects a stream on another. The constructors perform no checks of their own, so that a stream can be built one entry at a time, and `validate` below is the operation that establishes the conditions on times.

`Problem` lists the ways in which an operation of this package can refuse its input. `InvalidTime`, `InvalidInterval` and `OutsideExtent` are reported by `validate`, `Anticipates` by `admissible`, and `TimeProblem` wraps a problem reported by `clocks`. `MissingAnchor` and `InvalidAllocation` belong to [`timecourse.alignment`](timecourse/alignment.qvr.md), `NonIncreasingSamples` and `UndeclaredExtent` to [`timecourse.reconstruction`](timecourse/reconstruction.qvr.md), and `OutsideSeries` to the operations on [sampled series](timecourse/series.qvr.md) and [epochs](timecourse/epochs.qvr.md).

```qvr
import clocks as C
import clocks.grids as G
import std.data as D

export index Support = Point | Interval | Sampled

export family Timed[P : Type](s : Support) : Type
    constructor Event : Real * P -> Timed[P](Point)
    constructor Held : Real * Real * P -> Timed[P](Interval)
    constructor Sample : Real * P -> Timed[P](Sampled)

export family Extent : Type
    constructor Declared : Real * Real -> Extent
    constructor Undeclared : Extent

export family Stream[P : Type, C0 : Type, s : Support] : Type
    constructor Stream : C.Clock[C0](C.Metric) * Extent * D.List[Timed[P](s)] -> Stream[P, C0, s]

export family Mark[A : Type, V : Type] : Type = {occurrence : String, available : C.Tick[V], value : A}

export family Problem : Type deriving (Eq)
    constructor TimeProblem : C.Problem -> Problem
    constructor InvalidTime : Problem
    constructor InvalidInterval : Problem
    constructor NonIncreasingSamples : Problem
    constructor OutsideExtent : Problem
    constructor UndeclaredExtent : Problem
    constructor MissingAnchor : String -> Problem
    constructor InvalidAllocation : String -> Problem
    constructor Anticipates : String -> Problem
    constructor OutsideSeries : Problem
```

## Reading a stream

The five accessors below are total and have no effects. `clock_of`, `extent_of` and `entries_of` return the three components of a stream. `start_of` returns the time of an event or a sample and the first endpoint of a held interval, and `payload_of` returns the value of an entry of any support.

```qvr
export define clock_of[P : Type, C0 : Type, s : Support](stream : Stream[P, C0, s]) : C.Clock[C0](C.Metric) !{} =
    case stream
        Stream(clock, _, _) =>
            return clock

export define extent_of[P : Type, C0 : Type, s : Support](stream : Stream[P, C0, s]) : Extent !{} =
    case stream
        Stream(_, extent, _) =>
            return extent

export define entries_of[P : Type, C0 : Type, s : Support](stream : Stream[P, C0, s]) : D.List[Timed[P](s)] !{} =
    case stream
        Stream(_, _, entries) =>
            return entries

export define start_of[P : Type, s : Support](entry : Timed[P](s)) : Real !{} =
    case entry
        Event(time, _) =>
            return time
        Sample(time, _) =>
            return time
        Held(start, _, _) =>
            return start

export define payload_of[P : Type, s : Support](entry : Timed[P](s)) : P !{} =
    case entry
        Event(_, payload) =>
            return payload
        Sample(_, payload) =>
            return payload
        Held(_, _, payload) =>
            return payload
```

## Validation

`validate` returns its stream unchanged when three conditions hold, and it otherwise returns the first problem in the following order. First, the clock's unit must be a finite, positive number of seconds (`TimeProblem(C.InvalidTime)`). Second, a declared extent must have finite endpoints with $a < b$ (`InvalidInterval`). Finally, every entry, taken in list order, must be well formed and must lie inside a declared extent.

An event or a sample is well formed when its time is finite (`InvalidTime`), and it lies inside the extent when $a \leq t < b$ (`OutsideExtent`). A held interval is well formed when its endpoints are finite with $t < t'$ (`InvalidInterval`), and it lies inside the extent when $a \leq t$ and $t' \leq b$. A held interval may thus end exactly at the closing bound of the extent, where no event or sample may lie.

`validate` does not compare entries with one another, and so it accepts samples whose times fail to increase and held intervals that overlap. The operations that need an order check it themselves, as `hold` and `interpolate` do in [`timecourse.reconstruction`](timecourse/reconstruction.qvr.md). `first_issue` is the fold over the entries that keeps the first problem, and it is exported because `offsets` in [`timecourse.conversion`](timecourse/conversion.qvr.md) uses it.

```qvr
define interval_issue(start : Real, stop : Real) : D.Option[Problem] !{} =
    let first <- C.finite(start)
    let last <- C.finite(stop)
    if first && last && start < stop then
        return D.None
    else
        return D.Some(InvalidInterval)

define point_issue(at : Real, extent : Extent) : D.Option[Problem] !{} =
    let finite <- C.finite(at)
    if not finite then
        return D.Some(InvalidTime)
    else
        case extent
            Undeclared =>
                return D.None
            Declared(start, stop) =>
                if start <= at && at < stop then
                    return D.None
                else
                    return D.Some(OutsideExtent)

define entry_issue[P : Type, s : Support](entry : Timed[P](s), extent : Extent) : D.Option[Problem] !{} =
    case entry
        Event(at, _) =>
            point_issue(at, extent)
        Sample(at, _) =>
            point_issue(at, extent)
        Held(start, stop, _) =>
            let issue <- interval_issue(start, stop)
            case (issue, extent)
                (D.Some(_), _) =>
                    return issue
                (D.None, Undeclared) =>
                    return D.None
                (D.None, Declared(a, b)) =>
                    if a <= start && stop <= b then
                        return D.None
                    else
                        return D.Some(OutsideExtent)

export define first_issue[P : Type, s : Support](entries : D.List[Timed[P](s)], extent : Extent) : D.Option[Problem] !{} =
    let none : D.Option[Problem] = D.None
    D.fold_left[Timed[P](s), D.Option[Problem]](step, none, entries)
where
    define step(found : D.Option[Problem], entry : Timed[P](s)) : D.Option[Problem] !{} =
        case found
            D.Some(_) =>
                return found
            D.None =>
                entry_issue[P, s](entry, extent)

define extent_issue(extent : Extent) : D.Option[Problem] !{} =
    case extent
        Undeclared =>
            return D.None
        Declared(start, stop) =>
            interval_issue(start, stop)

export define validate[P : Type, C0 : Type, s : Support](source : Stream[P, C0, s]) : D.Result[Problem, Stream[P, C0, s]] !{} =
    case source
        Stream(clock, extent, entries) =>
            let seconds <- C.seconds_per_unit[C0](clock)
            let positive <- C.finite(seconds)
            let outer <- extent_issue(extent)
            if not positive || seconds <= 0.0 then
                return D.Err(TimeProblem(C.InvalidTime))
            else
                case outer
                    D.Some(problem) =>
                        return D.Err(problem)
                    D.None =>
                        let issue <- first_issue[P, s](entries, extent)
                        case issue
                            D.None =>
                                return D.Ok(source)
                            D.Some(problem) =>
                                return D.Err(problem)
```

## Changing values and clocks

`map_payload` applies a function to the payload of every entry, and `map_values` applies one to the value inside every mark. Neither can fail, and neither changes the clock, the extent, the times or the order of the entries. `map_values` also leaves each occurrence and availability as it was, so that it commutes with an evidence cut by construction.

[`timecourse.conversion`](timecourse/conversion.qvr.md) moves streams between clocks, derives point streams from interval streams and merges streams.

```qvr
export define map_payload[P : Type, Q : Type, C0 : Type, s : Support](f : P -> Q !{}, source : Stream[P, C0, s]) : Stream[Q, C0, s] !{} =
    case source
        Stream(clock, extent, entries) =>
            let changed <- D.List.map[Timed[P](s), Timed[Q](s)](change, entries)
            return Stream(clock, extent, changed)
where
    define change(entry : Timed[P](s)) : Timed[Q](s) !{} =
        case entry
            Event(time, payload) =>
                let mapped <- f(payload)
                return Event(time, mapped)
            Sample(time, payload) =>
                let mapped <- f(payload)
                return Sample(time, mapped)
            Held(start, stop, payload) =>
                let mapped <- f(payload)
                return Held(start, stop, mapped)

export define map_values[A : Type, B : Type, V : Type, C0 : Type, s : Support](f : A -> B !{}, source : Stream[Mark[A, V], C0, s]) : Stream[Mark[B, V], C0, s] !{} =
    map_payload[Mark[A, V], Mark[B, V], C0, s](change, source)
where
    define change(payload : Mark[A, V]) : Mark[B, V] !{} =
        let value <- f(payload.value)
        return {occurrence = payload.occurrence, available = payload.available, value = value}
```

## Cuts and admissibility

`through` computes the evidence cut by comparing tick indices with $\leq$. It cannot fail, and it keeps the clock, the extent and the order of the surviving entries. The extent is kept because a cut changes which values were available and leaves the observed part of the axis as it was.

`admissible` returns its stream unchanged when every entry meets the condition above, which it evaluates as $t + \epsilon \geq \pi(k)$, with $t$ the start of a held interval. It otherwise returns the first of the following refusals:

1. `TimeProblem(C.WrongRun)` when the stream's clock and the placement's clock belong to different runs, and `TimeProblem(C.UnitMismatch)` when their units differ;
2. `InvalidTime` when the tolerance is negative or not finite;
3. the problem that `validate` reports for the stream; and
4. for the first entry, in list order, that fails, either `TimeProblem(p)` when the placement cannot place the availability of its mark, with `p` the problem from `clocks`, or `Anticipates(o)` when the entry precedes its evidence, with `o` the occurrence of its mark.

```qvr
export define through[A : Type, V : Type, C0 : Type, s : Support](source : Stream[Mark[A, V], C0, s], cut : C.Tick[V]) : Stream[Mark[A, V], C0, s] !{} =
    case source
        Stream(clock, extent, entries) =>
            let visible <- D.filter[Timed[Mark[A, V]](s)](keep, entries)
            return Stream(clock, extent, visible)
where
    define keep(entry : Timed[Mark[A, V]](s)) : Bool !{} =
        let mark <- payload_of[Mark[A, V], s](entry)
        let observed <- C.tick_index[V](mark.available)
        let limit <- C.tick_index[V](cut)
        return observed <= limit

export define admissible[A : Type, V : Type, C0 : Type, s : Support](source : Stream[Mark[A, V], C0, s], placement : G.Placement[V, C0], tolerance : Real) : D.Result[Problem, Stream[Mark[A, V], C0, s]] !{} =
    let clock <- clock_of[Mark[A, V], C0, s](source)
    let reference <- G.placement_clock[V, C0](placement)
    let same <- C.same_run[C0, C0, C.Metric, C.Metric](clock, reference)
    let matches <- C.same_metric[C0](clock, reference)
    let finite <- C.finite(tolerance)
    if not same then
        return D.Err(TimeProblem(C.WrongRun))
    else
        if not matches then
            return D.Err(TimeProblem(C.UnitMismatch))
        else
            if not finite || tolerance < 0.0 then
                return D.Err(InvalidTime)
            else
                let valid <- validate[Mark[A, V], C0, s](source)
                case valid
                    D.Err(problem) =>
                        return D.Err(problem)
                    D.Ok(Stream(_, _, entries)) =>
                        let start : D.Result[Problem, Bool] = D.Ok(true)
                        let checked <- D.fold_left[Timed[Mark[A, V]](s), D.Result[Problem, Bool]](check, start, entries)
                        case checked
                            D.Err(problem) =>
                                return D.Err(problem)
                            D.Ok(_) =>
                                return D.Ok(source)
where
    define check(state : D.Result[Problem, Bool], entry : Timed[Mark[A, V]](s)) : D.Result[Problem, Bool] !{} =
        case state
            D.Err(_) =>
                return state
            D.Ok(_) =>
                let mark <- payload_of[Mark[A, V], s](entry)
                let time <- start_of[Mark[A, V], s](entry)
                let available <- G.placed[V, C0](placement, mark.available)
                case available
                    D.Err(problem) =>
                        return D.Err(TimeProblem(problem))
                    D.Ok(when) =>
                        if time + tolerance >= when then
                            return D.Ok(true)
                        else
                            return D.Err(Anticipates(mark.occurrence))
```

## Examples

The first test below builds a point stream of three words with availabilities 1, 2 and 3 at times 0.3, 0.5 and 0.9, and a placement that puts the three ticks at 0.3, 0.6 and 0.9. Cutting the stream at tick 2 keeps the first two marks, and cutting the result at tick 1 keeps the first, which is the nesting identity at $k = 2$ and $k' = 1$.

With a tolerance of zero, `admissible` accepts the stream that holds only the first mark, whose time equals the time of its evidence. It refuses the stream cut at tick 2 with `Anticipates("w2")`, since the second mark lies at 0.5 and its evidence arrives at 0.6. The test also checks that `validate` refuses an event at the closing bound of its extent with `OutsideExtent`.

The second test varies the tolerance and the placements on a stream of the first two marks. The stream is accepted with a tolerance of 0.15 and refused with one of 0.05 as `Anticipates("w2")`, and a tolerance of $-0.1$ is refused with `InvalidTime`. A placement in another run is refused with `TimeProblem(C.WrongRun)`, one whose clock counts milliseconds with `TimeProblem(C.UnitMismatch)`, and a mark whose tick the placement omits with `TimeProblem(C.UnknownTick)`.

The same test judges a held entry by its start: an interval stream that holds the second mark over $[0.5, 0.8)$ is refused with `Anticipates("w2")`. No test passes a sampled stream to `through` or `admissible`.

```qvr
family Recording : Type
    constructor Recording : Recording
family Parsed : Type
    constructor Parsed : Parsed

define evidence_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let ordinal = C.OrdinalClock(Parsed, run, "words")
    let a : Mark[Int, Parsed] = {occurrence = "w1", available = C.Tick[Parsed](1), value = 1}
    let b : Mark[Int, Parsed] = {occurrence = "w2", available = C.Tick[Parsed](2), value = 2}
    let c : Mark[Int, Parsed] = {occurrence = "w3", available = C.Tick[Parsed](3), value = 3}
    let source = Stream(recording, Declared(0.0, 1.0), D.Cons(Event(0.3, a), D.Cons(Event(0.5, b), D.Cons(Event(0.9, c), D.Nil))))
    let outside = Stream(recording, Declared(0.0, 0.5), D.Cons(Event(0.5, b), D.Nil))
    let visible <- through[Int, Parsed, Recording, Point](source, C.Tick[Parsed](2))
    let first <- through[Int, Parsed, Recording, Point](visible, C.Tick[Parsed](1))
    let plan <- G.placement[Parsed, Recording, 3](ordinal, recording, [1, 2, 3], [0.3, 0.6, 0.9])
    let validity <- validate[Mark[Int, Parsed], Recording, Point](outside)
    case (visible, first, plan, validity)
        (Stream(_, _, D.Cons(Event(_, m1), D.Cons(Event(_, m2), D.Nil))), Stream(_, _, D.Cons(Event(_, m3), D.Nil)), D.Ok(ticks), D.Err(OutsideExtent)) =>
            let valid <- admissible[Int, Parsed, Recording, Point](visible, ticks, 0.0)
            let accepted <- admissible[Int, Parsed, Recording, Point](first, ticks, 0.0)
            case (valid, accepted)
                (D.Err(Anticipates("w2")), D.Ok(_)) =>
                    return m1.value == 1 && m2.value == 2 && m3.value == 1
                _ =>
                    return false
        _ =>
            return false

test "evidence cuts and admissibility use ordinal placements" [numbers=float64] =
    expect evidence_tests()

define admissibility_refusals() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let other_run : C.Run = {session = "s", run = "2"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let elsewhere = C.MetricClock(Recording, other_run, "recording", 1.0)
    let milliseconds = C.MetricClock(Recording, run, "recording", 0.001)
    let ordinal = C.OrdinalClock(Parsed, run, "words")
    let foreign_words = C.OrdinalClock(Parsed, other_run, "words")
    let a : Mark[Int, Parsed] = {occurrence = "w1", available = C.Tick[Parsed](1), value = 1}
    let b : Mark[Int, Parsed] = {occurrence = "w2", available = C.Tick[Parsed](2), value = 2}
    let late : Mark[Int, Parsed] = {occurrence = "w4", available = C.Tick[Parsed](4), value = 4}
    let points = Stream(recording, Declared(0.0, 1.0), D.Cons(Event(0.3, a), D.Cons(Event(0.5, b), D.Nil)))
    let held = Stream(recording, Declared(0.0, 1.0), D.Cons(Held(0.3, 0.5, a), D.Cons(Held(0.5, 0.8, b), D.Nil)))
    let unplaced = Stream(recording, Declared(0.0, 1.0), D.Cons(Event(0.95, late), D.Nil))
    let plan <- G.placement[Parsed, Recording, 3](ordinal, recording, [1, 2, 3], [0.3, 0.6, 0.9])
    let distant <- G.placement[Parsed, Recording, 3](foreign_words, elsewhere, [1, 2, 3], [0.3, 0.6, 0.9])
    let scaled <- G.placement[Parsed, Recording, 3](ordinal, milliseconds, [1, 2, 3], [300.0, 600.0, 900.0])
    case (plan, distant, scaled)
        (D.Ok(ticks), D.Ok(other), D.Ok(thousandths)) =>
            let lenient <- admissible[Int, Parsed, Recording, Point](points, ticks, 0.15)
            let strict <- admissible[Int, Parsed, Recording, Point](points, ticks, 0.05)
            let negative <- admissible[Int, Parsed, Recording, Point](points, ticks, -0.1)
            let crossed <- admissible[Int, Parsed, Recording, Point](points, other, 0.0)
            let rescaled <- admissible[Int, Parsed, Recording, Point](points, thousandths, 0.0)
            let starts <- admissible[Int, Parsed, Recording, Interval](held, ticks, 0.0)
            let missing <- admissible[Int, Parsed, Recording, Point](unplaced, ticks, 0.0)
            case (lenient, strict, negative, crossed, rescaled, starts, missing)
                (D.Ok(_), D.Err(Anticipates("w2")), D.Err(InvalidTime), D.Err(TimeProblem(C.WrongRun)), D.Err(TimeProblem(C.UnitMismatch)), D.Err(Anticipates("w2")), D.Err(TimeProblem(C.UnknownTick))) =>
                    return true
                _ =>
                    return false
        _ =>
            return false

test "admissibility applies a positive tolerance and refuses foreign clocks and unplaced evidence" [numbers=float64] =
    expect admissibility_refusals()
```

[`timecourse.alignment`](timecourse/alignment.qvr.md) turns marks into events at recorded times, and [`timecourse.intervals`](timecourse/intervals.qvr.md) relates and restricts intervals.


## Laws of payload maps

A stream is a functor in its payload: mapping the identity changes nothing, and mapping two functions in turn is mapping their composite. `support_laws` states both laws for a stream of any one support, and it also requires each map to leave the start and the end of every entry unchanged and the payloads of the composite to equal a list of expected values.

The property below runs `support_laws` on a point stream of two events, a sampled stream of two samples, and an interval stream of one held entry, with integer payloads. The two functions add a shift and multiply by a factor, so that a payload $x$ becomes $m\,(x + s)$. The property runs under exact arithmetic at three shifts and three factors (9 assignments).

```qvr
define payloads[s : Support](entries : D.List[Timed[Int](s)]) : D.List[Int] !{} =
    D.List.map[Timed[Int](s), Int](payload, entries)
where
    define payload(entry : Timed[Int](s)) : Int !{} =
        payload_of[Int, s](entry)

define same_ints(xs : D.List[Int], ys : D.List[Int]) : Bool !{} =
    let n <- D.length[Int](xs)
    let m <- D.length[Int](ys)
    let pairs <- D.zip[Int, Int](xs, ys)
    let agree <- D.all[Int * Int](equal_pair, pairs)
    return n == m && agree
where
    define equal_pair(pair : Int * Int) : Bool !{} =
        case pair
            (a, b) =>
                return a == b

define same_reals(xs : D.List[Real], ys : D.List[Real]) : Bool !{} =
    let n <- D.length[Real](xs)
    let m <- D.length[Real](ys)
    let pairs <- D.zip[Real, Real](xs, ys)
    let agree <- D.all[Real * Real](equal_pair, pairs)
    return n == m && agree
where
    define equal_pair(pair : Real * Real) : Bool !{} =
        case pair
            (a, b) =>
                return a == b

define starts[s : Support](entries : D.List[Timed[Int](s)]) : D.List[Real] !{} =
    D.List.map[Timed[Int](s), Real](start, entries)
where
    define start(entry : Timed[Int](s)) : Real !{} =
        start_of[Int, s](entry)

define stops[s : Support](entries : D.List[Timed[Int](s)]) : D.List[Real] !{} =
    D.List.map[Timed[Int](s), Real](stop, entries)
where
    define stop(entry : Timed[Int](s)) : Real !{} =
        case entry
            Event(time, _) =>
                return time
            Sample(time, _) =>
                return time
            Held(_, ending, _) =>
                return ending

# The identity and composite laws on one stream, with the times and endpoints
# of every entry unchanged and the composite's payloads equal to `expected`.
define support_laws[s : Support](source : Stream[Int, Recording, s], shift : Int, multiple : Int, expected : D.List[Int]) : Bool !{} =
    let unchanged <- map_payload[Int, Int, Recording, s](x -> x, source)
    let first <- map_payload[Int, Int, Recording, s](x -> x + shift, source)
    let staged <- map_payload[Int, Int, Recording, s](x -> multiple * x, first)
    let direct <- map_payload[Int, Int, Recording, s](x -> multiple * (x + shift), source)
    case (source, unchanged, staged, direct)
        (Stream(_, _, e0), Stream(_, _, e1), Stream(_, _, e2), Stream(_, _, e3)) =>
            let p0 <- payloads[s](e0)
            let p1 <- payloads[s](e1)
            let p2 <- payloads[s](e2)
            let p3 <- payloads[s](e3)
            let identity <- same_ints(p0, p1)
            let composite <- same_ints(p2, p3)
            let values <- same_ints(p2, expected)
            let t0 <- starts[s](e0)
            let t1 <- starts[s](e1)
            let t2 <- starts[s](e2)
            let t3 <- starts[s](e3)
            let u0 <- stops[s](e0)
            let u1 <- stops[s](e1)
            let u2 <- stops[s](e2)
            let u3 <- stops[s](e3)
            let kept_starts <- same_reals(t0, t1)
            let staged_starts <- same_reals(t0, t2)
            let direct_starts <- same_reals(t0, t3)
            let kept_stops <- same_reals(u0, u1)
            let staged_stops <- same_reals(u0, u2)
            let direct_stops <- same_reals(u0, u3)
            return identity && composite && values && kept_starts && staged_starts && direct_starts && kept_stops && staged_stops && direct_stops

define functor_laws(shift : Int, multiple : Int) : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let events = Stream(recording, Declared(0.0, 1.0), D.Cons(Event(0.25, 3), D.Cons(Event(0.5, -2), D.Nil)))
    let samples = Stream(recording, Declared(0.0, 1.0), D.Cons(Sample(0.125, 4), D.Cons(Sample(0.375, -1), D.Nil)))
    let held = Stream(recording, Declared(0.0, 1.0), D.Cons(Held(0.25, 0.75, 7), D.Nil))
    let point_ok <- support_laws[Point](events, shift, multiple, D.Cons(multiple * (3 + shift), D.Cons(multiple * (-2 + shift), D.Nil)))
    let sampled_ok <- support_laws[Sampled](samples, shift, multiple, D.Cons(multiple * (4 + shift), D.Cons(multiple * (-1 + shift), D.Nil)))
    let interval_ok <- support_laws[Interval](held, shift, multiple, D.Cons(multiple * (7 + shift), D.Nil))
    return point_ok && sampled_ok && interval_ok

property "mapping payloads preserves identities and composites and leaves the times" [numbers=exact] forall (shift : Int in [-3, 0, 5], multiple : Int in [-1, 0, 2]) =
    expect functor_laws(shift, multiple)
```

## Package references

The modules of this package rely on one article and on three definitions in the Layers specification.

- Allen, J. F. (1983). Maintaining knowledge about temporal intervals. *Communications of the ACM*, 26(11), 832–843. [doi:10.1145/182.358434](https://doi.org/10.1145/182.358434)
  Cited in [`timecourse.intervals`](timecourse/intervals.qvr.md).

### Specifications

- *Layers acquisition lexicon*. Defines stream identifiers, offsets, drift, and synchronization uncertainty. [Layers acquisition stream](https://docs.layers.pub/lexicons/acquisition/#stream)
  Cited in [`timecourse.sessions`](timecourse/sessions.qvr.md).
- *Layers annotation lexicon*. Defines annotation layers and the anchors that an annotation can carry. [Layers annotation layer](https://docs.layers.pub/lexicons/annotation/#annotationlayer)
  Cited in [`timecourse.sessions`](timecourse/sessions.qvr.md).
- *Layers temporal spans*. Defines spans with signed endpoints relative to a session, in which the nanosecond fields are authoritative over the millisecond fields when both are present. [Layers temporal spans](https://docs.layers.pub/lexicons/defs/#temporalspan)
  Cited in [`timecourse.sessions`](timecourse/sessions.qvr.md).
