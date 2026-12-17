---
title: "Streams on typed clocks"
description: "Timed streams whose type records point, interval, or sampled support, with evidence cuts that keep predictors from anticipating their input."
---

A *stream* is a list of timed values on one [metric clock](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/clocks.qvr.md). Word onsets, fixations, and the samples of an amplifier can all be stored as lists of times and values, but they say different things about the time between the entries. This module records which of these is meant in the type of the stream, and it records, for values derived from linguistic input, how much of that input they depend on.

## What an entry asserts

A stream has one of three kinds of support, each with its own kind of entry:

| Support | Entry | What the entry asserts |
|---|---|---|
| `Point` | `Event(t, v)` | an event at $t$; for real $v$, the measure $v\,\delta_t$, where $\delta_t$ is the [Dirac measure](https://en.wikipedia.org/wiki/Dirac_measure) at $t$ |
| `Interval` | `Held(t, t', v)` | the value $v$ throughout $[t, t')$ |
| `Sampled` | `Sample(t, v)` | a signal whose value at $t$ is $v$, with nothing said about other times |

A function that needs a value at every moment, for instance, can require interval support, and a sampled stream must first be converted by a stated rule, such as those of [`timecourse.series`](timecourse/series.qvr.md).

A stream may also declare its *extent* $[a, b)$, the part of the axis over which it was observed. The extent distinguishes the absence of an event from the absence of an observation: an empty point stream with a declared extent says that no event occurred in $[a, b)$, while one with an undeclared extent says nothing.

## Evidence and availability

A value computed from language input has two times. One is where it is placed on the clock, and the other is how much of the input it was computed from. A parser's probability for the third word, for instance, depends on three words, and it cannot explain a response recorded before the third word appeared.

A `Mark` thus carries an occurrence identifier, a value, and an availability $k$, a tick of an ordinal *evidence* clock such as word position. Two operations use it. First, the *evidence cut* at $k$ keeps the entries that were available by $k$:

$$\mathsf{through}(S, k) = \{e \in S : \mathsf{available}(e) \leq k\}.$$

Cuts are nested, since $\mathsf{through}(\mathsf{through}(S, k), k') = \mathsf{through}(S, \min(k, k'))$. Second, given a [placement](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/clocks/grids.qvr.md#placements) $\pi$ of evidence ticks on the metric clock, an entry that starts at $t$ is *admissible* when

$$t \geq \pi(\mathsf{available}(e)) - \epsilon$$

for a tolerance $\epsilon \geq 0$. `admissible` returns the stream if every entry meets this condition, and otherwise names the occurrence that anticipates its evidence.

## Definitions

```qvr
import clocks as C
import clocks.grids as G
import clocks.maps as M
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

`validate` checks that the clock has a positive unit, that all times are finite, that each interval has positive length, and that every entry lies inside a declared extent. A held interval may end exactly at the extent's closing bound. The constructors do not perform these checks, so that a stream can be built from entries one at a time.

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

define first_issue[P : Type, s : Support](entries : D.List[Timed[P](s)], extent : Extent) : D.Option[Problem] !{} =
    case entries
        D.Nil =>
            return D.None
        D.Cons(head, rest) =>
            let issue <- entry_issue[P, s](head, extent)
            case issue
                D.Some(_) =>
                    return issue
                D.None =>
                    first_issue[P, s](rest, extent)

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

`map_payload` applies a function to every payload, and `map_values` applies one to the value inside a mark, leaving its occurrence and availability alone. `convert` moves a stream to another clock by a [clock map](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/clocks/maps.qvr.md), which is applied to the endpoints of each entry and to the extent. Since clock maps are increasing, conversion preserves the order of entries, and it commutes with evidence cuts, which do not depend on the metric clock.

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

export define convert[P : Type, C0 : Type, C1 : Type, s : Support](mapping : M.ClockMap[C0, C1], source : Stream[P, C0, s]) : D.Result[Problem, Stream[P, C1, s]] !{} =
    case source
        Stream(clock, extent, entries) =>
            let source_clock <- M.source_of[C0, C1](mapping)
            let same <- C.same_run[C0, C0, C.Metric, C.Metric](source_clock, clock)
            let units <- C.same_metric[C0](source_clock, clock)
            if not same then
                return D.Err(TimeProblem(C.WrongRun))
            else
                if not units then
                    return D.Err(TimeProblem(C.UnitMismatch))
                else
                    let valid <- validate[P, C0, s](source)
                    let checked <- M.validate[C0, C1](mapping)
                    case (valid, checked)
                        (D.Err(problem), _) =>
                            return D.Err(problem)
                        (_, D.Err(problem)) =>
                            return D.Err(TimeProblem(problem))
                        (D.Ok(_), D.Ok(_)) =>
                            let target <- M.target_of[C0, C1](mapping)
                            let moved <- D.List.map[Timed[P](s), Timed[P](s)](entry_on_target, entries)
                            let range <- extent_on_target(extent)
                            validate[P, C1, s](Stream(target, range, moved))
where
    define entry_on_target(entry : Timed[P](s)) : Timed[P](s) !{} =
        case entry
            Event(time, payload) =>
                let mapped <- M.at[C0, C1](mapping, time)
                return Event(mapped, payload)
            Sample(time, payload) =>
                let mapped <- M.at[C0, C1](mapping, time)
                return Sample(mapped, payload)
            Held(start, stop, payload) =>
                let a <- M.at[C0, C1](mapping, start)
                let b <- M.at[C0, C1](mapping, stop)
                return Held(a, b, payload)
    define extent_on_target(extent : Extent) : Extent !{} =
        case extent
            Undeclared =>
                return Undeclared
            Declared(start, stop) =>
                let a <- M.at[C0, C1](mapping, start)
                let b <- M.at[C0, C1](mapping, stop)
                return Declared(a, b)
```

## Deriving and merging streams

`onsets` and `offsets` give the point streams at which intervals begin and end. An interval may end at the closing bound of a half-open extent, where no event may lie, and in that case `offsets` returns a stream with an undeclared extent. `merge` joins the entries of two streams. When both extents are declared and they meet or overlap, the result declares their union. Otherwise its extent is undeclared, since one interval cannot express a gap between two observations.

```qvr
export define onsets[P : Type, C0 : Type](source : Stream[P, C0, Interval]) : Stream[P, C0, Point] !{} =
    case source
        Stream(clock, extent, entries) =>
            let points <- D.List.map[Timed[P](Interval), Timed[P](Point)](onset, entries)
            return Stream(clock, extent, points)
where
    define onset(entry : Timed[P](Interval)) : Timed[P](Point) !{} =
        case entry
            Held(start, _, payload) =>
                return Event(start, payload)

export define offsets[P : Type, C0 : Type](source : Stream[P, C0, Interval]) : Stream[P, C0, Point] !{} =
    case source
        Stream(clock, extent, entries) =>
            let points <- D.List.map[Timed[P](Interval), Timed[P](Point)](offset, entries)
            let issue <- first_issue[P, Point](points, extent)
            case issue
                D.None =>
                    return Stream(clock, extent, points)
                D.Some(_) =>
                    return Stream(clock, Undeclared, points)
where
    define offset(entry : Timed[P](Interval)) : Timed[P](Point) !{} =
        case entry
            Held(_, stop, payload) =>
                return Event(stop, payload)

define combined_extent(left : Extent, right : Extent) : Extent !{} =
    case (left, right)
        (Declared(a, b), Declared(c, d)) =>
            if a <= d && c <= b then
                return Declared(min(a, c), max(b, d))
            else
                return Undeclared
        _ =>
            return Undeclared

export define merge[P : Type, C0 : Type, s : Support](a : Stream[P, C0, s], b : Stream[P, C0, s]) : D.Result[Problem, Stream[P, C0, s]] !{} =
    let first <- validate[P, C0, s](a)
    let second <- validate[P, C0, s](b)
    case (first, second)
        (D.Ok(Stream(clock, e, left)), D.Ok(Stream(other, f, right))) =>
            let run <- C.same_run[C0, C0, C.Metric, C.Metric](clock, other)
            let same <- C.same_metric[C0](clock, other)
            if not run then
                return D.Err(TimeProblem(C.WrongRun))
            else
                if not same then
                    return D.Err(TimeProblem(C.UnitMismatch))
                else
                    let extent <- combined_extent(e, f)
                    let both <- D.append[Timed[P](s)](left, right)
                    return D.Ok(Stream(clock, extent, both))
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)
```

## Cuts and admissibility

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
                        check(entries)
where
    define check(entries : D.List[Timed[Mark[A, V]](s)]) : D.Result[Problem, Stream[Mark[A, V], C0, s]] !{} =
        case entries
            D.Nil =>
                return D.Ok(source)
            D.Cons(entry, rest) =>
                let mark <- payload_of[Mark[A, V], s](entry)
                let time <- start_of[Mark[A, V], s](entry)
                let available <- G.placed[V, C0](placement, mark.available)
                case available
                    D.Err(problem) =>
                        return D.Err(TimeProblem(problem))
                    D.Ok(when) =>
                        if time + tolerance >= when then
                            check(rest)
                        else
                            return D.Err(Anticipates(mark.occurrence))
```

## Examples

The first test marks three words with availabilities 1, 2, and 3. The second mark lies at 0.5, though its evidence arrives only at 0.6, and `admissible` names it. The second test converts a held value through a piecewise affine map, which moves its two ends by different amounts and leaves its value alone.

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
    let plan <- G.placement[Parsed, Recording](ordinal, recording, D.Cons((1, 0.3), D.Cons((2, 0.6), D.Cons((3, 0.9), D.Nil))))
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

define interval_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let mapping <- M.piecewise[Recording, Recording](recording, recording, D.Cons((0.0, 0.0), D.Cons((1.0, 2.0), D.Cons((3.0, 3.0), D.Nil))), D.None)
    let x = Stream(recording, Declared(0.0, 3.0), D.Cons(Held(0.5, 2.0, 4), D.Nil))
    let starts <- onsets[Int, Recording](x)
    let stops <- offsets[Int, Recording](x)
    case (mapping, starts, stops)
        (D.Ok(f), Stream(_, _, D.Cons(Event(a, _), D.Nil)), Stream(_, _, D.Cons(Event(b, _), D.Nil))) =>
            let moved <- convert[Int, Recording, Recording, Interval](f, x)
            case moved
                D.Ok(Stream(_, Declared(lo, hi), D.Cons(Held(c, d, 4), D.Nil))) =>
                    return a == 0.5 && b == 2.0 && c == 1.0 && d == 2.5 && lo == 0.0 && hi == 3.0
                _ =>
                    return false
        _ =>
            return false

test "evidence cuts and admissibility use ordinal placements" [numbers=float64] =
    expect evidence_tests()

test "a piecewise clock map preserves held payloads" [numbers=float64] =
    expect interval_tests()
```

[`timecourse.alignment`](timecourse/alignment.qvr.md) turns marks into events at recorded times, and [`timecourse.intervals`](timecourse/intervals.qvr.md) relates and restricts intervals.
