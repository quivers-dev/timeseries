---
title: "Converting and combining streams"
description: "Moves a stream to another clock by a clock map, derives the onsets and offsets of interval streams, and merges two streams on one clock."
---

The streams of [`timecourse`](../timecourse.qvr.md) are tied to one metric clock. This module carries a stream to another clock of the same run, derives point streams from interval streams, and joins two streams on one clock. Each operation checks the clocks and the stream before it changes either, and it reports the first problem it meets.

## Changing clocks

`convert` moves a stream to another clock by a [clock map](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/src/clocks/maps.qvr.md), which is applied to the endpoints of each entry and to the extent. Since clock maps are increasing, conversion preserves the order of entries, and it commutes with evidence cuts, which do not depend on the metric clock.

```qvr
import clocks as C
import clocks.maps as M
import std.data as D
import timecourse as T

export define convert[P : Type, C0 : Type, C1 : Type, s : T.Support](mapping : M.ClockMap[C0, C1], source : T.Stream[P, C0, s]) : D.Result[T.Problem, T.Stream[P, C1, s]] !{} =
    case source
        T.Stream(clock, extent, entries) =>
            let source_clock <- M.source_of[C0, C1](mapping)
            let same <- C.same_run[C0, C0, C.Metric, C.Metric](source_clock, clock)
            let units <- C.same_metric[C0](source_clock, clock)
            if not same then
                return D.Err(T.TimeProblem(C.WrongRun))
            else
                if not units then
                    return D.Err(T.TimeProblem(C.UnitMismatch))
                else
                    let valid <- T.validate[P, C0, s](source)
                    let checked <- M.validate[C0, C1](mapping)
                    case (valid, checked)
                        (D.Err(problem), _) =>
                            return D.Err(problem)
                        (_, D.Err(problem)) =>
                            return D.Err(T.TimeProblem(problem))
                        (D.Ok(_), D.Ok(_)) =>
                            let target <- M.target_of[C0, C1](mapping)
                            let moved <- D.List.map[T.Timed[P](s), T.Timed[P](s)](entry_on_target, entries)
                            let range <- extent_on_target(extent)
                            T.validate[P, C1, s](T.Stream(target, range, moved))
where
    define entry_on_target(entry : T.Timed[P](s)) : T.Timed[P](s) !{} =
        case entry
            T.Event(time, payload) =>
                let mapped <- M.at[C0, C1](mapping, time)
                return T.Event(mapped, payload)
            T.Sample(time, payload) =>
                let mapped <- M.at[C0, C1](mapping, time)
                return T.Sample(mapped, payload)
            T.Held(start, stop, payload) =>
                let a <- M.at[C0, C1](mapping, start)
                let b <- M.at[C0, C1](mapping, stop)
                return T.Held(a, b, payload)
    define extent_on_target(extent : T.Extent) : T.Extent !{} =
        case extent
            T.Undeclared =>
                return T.Undeclared
            T.Declared(start, stop) =>
                let a <- M.at[C0, C1](mapping, start)
                let b <- M.at[C0, C1](mapping, stop)
                return T.Declared(a, b)
```

## Deriving and merging streams

`onsets` and `offsets` give the point streams at which intervals begin and end. An interval may end at the closing bound of a half-open extent, where no event may lie, and in that case `offsets` returns a stream with an undeclared extent. `merge` joins the entries of two streams. When both extents are declared and they meet or overlap, the result declares their union. Otherwise its extent is undeclared, since one interval cannot express a gap between two observations.

```qvr
export define onsets[P : Type, C0 : Type](source : T.Stream[P, C0, T.Interval]) : T.Stream[P, C0, T.Point] !{} =
    case source
        T.Stream(clock, extent, entries) =>
            let points <- D.List.map[T.Timed[P](T.Interval), T.Timed[P](T.Point)](onset, entries)
            return T.Stream(clock, extent, points)
where
    define onset(entry : T.Timed[P](T.Interval)) : T.Timed[P](T.Point) !{} =
        case entry
            T.Held(start, _, payload) =>
                return T.Event(start, payload)

export define offsets[P : Type, C0 : Type](source : T.Stream[P, C0, T.Interval]) : T.Stream[P, C0, T.Point] !{} =
    case source
        T.Stream(clock, extent, entries) =>
            let points <- D.List.map[T.Timed[P](T.Interval), T.Timed[P](T.Point)](offset, entries)
            let issue <- T.first_issue[P, T.Point](points, extent)
            case issue
                D.None =>
                    return T.Stream(clock, extent, points)
                D.Some(_) =>
                    return T.Stream(clock, T.Undeclared, points)
where
    define offset(entry : T.Timed[P](T.Interval)) : T.Timed[P](T.Point) !{} =
        case entry
            T.Held(_, stop, payload) =>
                return T.Event(stop, payload)

define combined_extent(left : T.Extent, right : T.Extent) : T.Extent !{} =
    case (left, right)
        (T.Declared(a, b), T.Declared(c, d)) =>
            if a <= d && c <= b then
                return T.Declared(min(a, c), max(b, d))
            else
                return T.Undeclared
        _ =>
            return T.Undeclared

export define merge[P : Type, C0 : Type, s : T.Support](a : T.Stream[P, C0, s], b : T.Stream[P, C0, s]) : D.Result[T.Problem, T.Stream[P, C0, s]] !{} =
    let first <- T.validate[P, C0, s](a)
    let second <- T.validate[P, C0, s](b)
    case (first, second)
        (D.Ok(T.Stream(clock, e, left)), D.Ok(T.Stream(other, f, right))) =>
            let run <- C.same_run[C0, C0, C.Metric, C.Metric](clock, other)
            let same <- C.same_metric[C0](clock, other)
            if not run then
                return D.Err(T.TimeProblem(C.WrongRun))
            else
                if not same then
                    return D.Err(T.TimeProblem(C.UnitMismatch))
                else
                    let extent <- combined_extent(e, f)
                    let both <- D.append[T.Timed[P](s)](left, right)
                    return D.Ok(T.Stream(clock, extent, both))
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)
```

## Examples

The test converts a held value through a piecewise affine map, which moves its two ends by different amounts and leaves its value alone, and derives its onset and offset.

```qvr
family Recording : Type
    constructor Recording : Recording

define interval_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let mapping <- M.piecewise[Recording, Recording, 3](recording, recording, [0.0, 1.0, 3.0], [0.0, 2.0, 3.0], D.None)
    let x = T.Stream(recording, T.Declared(0.0, 3.0), D.Cons(T.Held(0.5, 2.0, 4), D.Nil))
    let starts <- onsets[Int, Recording](x)
    let stops <- offsets[Int, Recording](x)
    case (mapping, starts, stops)
        (D.Ok(f), T.Stream(_, _, D.Cons(T.Event(a, _), D.Nil)), T.Stream(_, _, D.Cons(T.Event(b, _), D.Nil))) =>
            let moved <- convert[Int, Recording, Recording, T.Interval](f, x)
            case moved
                D.Ok(T.Stream(_, T.Declared(lo, hi), D.Cons(T.Held(c, d, 4), D.Nil))) =>
                    return a == 0.5 && b == 2.0 && c == 1.0 && d == 2.5 && lo == 0.0 && hi == 3.0
                _ =>
                    return false
        _ =>
            return false

test "a piecewise clock map preserves held payloads" [numbers=float64] =
    expect interval_tests()
```
