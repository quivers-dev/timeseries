---
title: "Converting and combining streams"
description: "Moves a stream to another clock by a clock map, derives the onsets and offsets of interval streams, and merges two streams on one clock."
---

An analysis often has to bring a stream that was recorded on one clock onto another and to combine two streams on one clock. A stream of [`timecourse`](../timecourse.qvr.md) is tied to a single metric clock, and so an analysis that relates a stimulus log to an acquisition clock must first move one of the two. This module moves a stream along a clock map between two clocks of one run, derives point streams from an interval stream, and joins two streams on one clock.

## Changing clocks

`convert` moves a stream from a clock of domain `C0` to a clock of domain `C1` by a [clock map](../../../clocks/src/clocks/maps.qvr.md). It applies the map to the time of each event and sample, to both endpoints of each held interval, and to both endpoints of a declared extent, and it leaves payloads as they were.

Since a valid clock map is increasing, conversion preserves the order of the entries and the half-open form of each interval. And since an evidence cut depends only on the ordinal availability of a mark, which conversion does not read, conversion commutes with a cut. Both statements follow from the definitions, and no test in this module checks either.

`convert` returns the first of the following refusals. The source clock of the map must agree with the stream's clock in run (`TimeProblem(C.WrongRun)`) and in unit (`TimeProblem(C.UnitMismatch)`). The stream must pass `T.validate`, and the map must pass `M.validate`, whose problem is wrapped in `TimeProblem`. Finally, the converted stream must pass `T.validate` on the target clock, which would fail if, for instance, a mapped time were not finite.

```qvr
import clocks as C
import clocks.composition as K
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

`onsets` and `offsets` return the point streams of the times at which the intervals of a stream begin and end, with the payloads and the order unchanged. Neither validates its input. `onsets` keeps the extent, since the start of a valid interval in $[a, b)$ lies in $[a, b)$. `offsets` keeps the extent only when every offset passes the point check of `T.first_issue`. An interval may end at the closing bound $b$, where no event may lie, and in that case the result has an undeclared extent.

`merge` validates both streams, requires that their clocks agree in run and in unit, and concatenates their entries, with those of the first argument first. It does not sort the result by time, and it does not detect entries that coincide or overlap. A caller that needs samples in increasing order must thus establish that order before passing the merged stream to [`timecourse.reconstruction`](reconstruction.qvr.md).

The extent of a merged stream depends on the two extents $[a, b)$ and $[c, d)$. When both are declared and they meet or overlap, that is when $a \leq d$ and $c \leq b$, the result declares their union $[\min(a, c), \max(b, d))$. The extent is otherwise undeclared, since one interval cannot express a gap between two observations and an undeclared extent on either side leaves the union unknown.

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

The first test below uses a piecewise affine map on one clock whose knots 0, 1, and 3 are sent to 0, 2, and 3. A held value of 4 on $[0.5, 2)$ with extent $[0, 3)$ becomes the same value on $[1, 2.5)$, so that the two ends of the interval move by different amounts, and the extent is unchanged because the map fixes 0 and 3. The test also checks that the onset and the offset of the original interval lie at 0.5 and 2.

The second test covers `merge` and the closing bound. Merging $[0, 1)$ with $[1, 2)$ declares the extent $[0, 2)$, while merging it with $[2, 3)$ leaves the extent undeclared. Two streams with the extent $[0, 1)$ whose samples lie at 0.5 and at 0.25 merge to a stream with that extent in which the samples keep the order 0.5 and then 0.25, and a stream on a clock in another run is refused with `TimeProblem(C.WrongRun)`. The offset of an interval that is held from 0.5 to 3.0 in the extent $[0, 3)$ is an event at 3.0 with an undeclared extent.

The third test gives `convert` one fault at a time. A map whose source clock is in another run is refused with `TimeProblem(C.WrongRun)`, a map whose source clock counts milliseconds with `TimeProblem(C.UnitMismatch)`, a stream whose interval ends before it starts with `InvalidInterval`, and a map with a negative slope with `TimeProblem(C.InvalidClockMap)`.

The fourth test gives `convert` streams and maps with several of these faults at once and checks that it reports the earliest in the order above. The same test checks the last refusal, of a converted stream that is itself invalid: a point at 2 under a map with slope $10^{308}$, whose image is infinite, is refused with `InvalidTime`.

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

define merge_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let other_run : C.Run = {session = "s", run = "2"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let elsewhere = C.MetricClock(Recording, other_run, "recording", 1.0)
    let early = T.Stream(recording, T.Declared(0.0, 1.0), D.Cons(T.Sample(0.5, 1.0), D.Nil))
    let late = T.Stream(recording, T.Declared(1.0, 2.0), D.Cons(T.Sample(1.5, 2.0), D.Nil))
    let apart = T.Stream(recording, T.Declared(2.0, 3.0), D.Cons(T.Sample(2.5, 3.0), D.Nil))
    let before = T.Stream(recording, T.Declared(0.0, 1.0), D.Cons(T.Sample(0.25, 4.0), D.Nil))
    let foreign = T.Stream(elsewhere, T.Declared(0.0, 1.0), D.Cons(T.Sample(0.25, 4.0), D.Nil))
    let touching <- merge[Real, Recording, T.Sampled](early, late)
    let gapped <- merge[Real, Recording, T.Sampled](early, apart)
    let unordered <- merge[Real, Recording, T.Sampled](early, before)
    let crossed <- merge[Real, Recording, T.Sampled](early, foreign)
    let closing = T.Stream(recording, T.Declared(0.0, 3.0), D.Cons(T.Held(0.5, 3.0, 4), D.Nil))
    let ends <- offsets[Int, Recording](closing)
    case (touching, gapped, unordered, crossed, ends)
        (D.Ok(T.Stream(_, T.Declared(a, b), _)), D.Ok(T.Stream(_, T.Undeclared, _)), D.Ok(T.Stream(_, T.Declared(c, d), D.Cons(T.Sample(first, _), D.Cons(T.Sample(second, _), D.Nil)))), D.Err(T.TimeProblem(C.WrongRun)), T.Stream(_, T.Undeclared, D.Cons(T.Event(stop, 4), D.Nil))) =>
            return a == 0.0 && b == 2.0 && c == 0.0 && d == 1.0 && first == 0.5 && second == 0.25 && stop == 3.0
        _ =>
            return false

test "merge joins meeting extents and keeps the argument order of the entries" [numbers=float64] =
    expect merge_tests()

define conversion_refusals() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let other_run : C.Run = {session = "s", run = "2"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let milliseconds = C.MetricClock(Recording, run, "recording", 0.001)
    let elsewhere = C.MetricClock(Recording, other_run, "recording", 1.0)
    let x = T.Stream(recording, T.Declared(0.0, 3.0), D.Cons(T.Held(0.5, 2.0, 4), D.Nil))
    let reversed = T.Stream(recording, T.Declared(0.0, 3.0), D.Cons(T.Held(2.0, 0.5, 4), D.Nil))
    let foreign <- convert[Int, Recording, Recording, T.Interval](M.Affine(elsewhere, recording, 1.0, 0.0), x)
    let scaled <- convert[Int, Recording, Recording, T.Interval](M.Affine(milliseconds, recording, 1.0, 0.0), x)
    let invalid <- convert[Int, Recording, Recording, T.Interval](M.Affine(recording, recording, 1.0, 0.0), reversed)
    let backward <- convert[Int, Recording, Recording, T.Interval](M.Affine(recording, recording, -1.0, 0.0), x)
    case (foreign, scaled, invalid, backward)
        (D.Err(T.TimeProblem(C.WrongRun)), D.Err(T.TimeProblem(C.UnitMismatch)), D.Err(T.InvalidInterval), D.Err(T.TimeProblem(C.InvalidClockMap))) =>
            return true
        _ =>
            return false

test "conversion refuses a foreign clock, an invalid stream, and an invalid map in order" [numbers=float64] =
    expect conversion_refusals()

define conversion_precedence() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let other_run : C.Run = {session = "s", run = "2"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let milliseconds = C.MetricClock(Recording, run, "recording", 0.001)
    let distant = C.MetricClock(Recording, other_run, "recording", 0.001)
    let reversed = T.Stream(recording, T.Declared(0.0, 3.0), D.Cons(T.Held(2.0, 0.5, 4), D.Nil))
    let point = T.Stream(recording, T.Undeclared, D.Cons(T.Event(2.0, 4), D.Nil))
    let every <- convert[Int, Recording, Recording, T.Interval](M.Affine(distant, recording, -1.0, 0.0), reversed)
    let unit_first <- convert[Int, Recording, Recording, T.Interval](M.Affine(milliseconds, recording, -1.0, 0.0), reversed)
    let stream_first <- convert[Int, Recording, Recording, T.Interval](M.Affine(recording, recording, -1.0, 0.0), reversed)
    let overflow <- convert[Int, Recording, Recording, T.Point](M.Affine(recording, recording, 1e308, 0.0), point)
    case (every, unit_first, stream_first, overflow)
        (D.Err(T.TimeProblem(C.WrongRun)), D.Err(T.TimeProblem(C.UnitMismatch)), D.Err(T.InvalidInterval), D.Err(T.InvalidTime)) =>
            return true
        _ =>
            return false

test "conversion reports the earliest of several faults and refuses a point mapped to an infinite time" [numbers=float64] =
    expect conversion_precedence()
```

## Laws of conversion

Conversion respects the composition and the inversion of clock maps. Converting by $f$ and then by $g$ gives the stream that converting once by $g \circ f$ gives, and converting by a map and then by its inverse restores the stream.

The property below checks both laws on the endpoints of one held interval over $[0.5, 2)$ under two increasing affine maps of one clock, with the composite built by `compose` of [`clocks.composition`](../../../clocks/src/clocks/composition.qvr.md) and the inverse by `invert`. The endpoints of the staged and the direct conversion must agree to within $10^{-12}$ relative to their size, and the round trip must restore $0.5$ and $2$ to within $10^{-12}$.

The property runs at three scales and three offsets of $f$ and two of each for $g$ (36 assignments). It does not use a piecewise map, a point or sampled stream, or a declared extent.

The test after the property checks both laws at two piecewise maps, of which $f$ sends the knots 0, 1, and 3 to 0, 2, and 3 and $g$ sends the knots 0, 2.5, and 3 to 1, 2, and 6. It converts a point stream, a sampled stream, and an interval stream, each with the declared extent $[0, 3)$ and two entries. The staged and the direct conversion must each give the extent $[1, 6)$, the times 1.4 and 4 for the entries at 0.5 and 2.5, and the intervals $[1.4, 4)$ and $[2, 6)$ for the intervals $[0.5, 2.5)$ and $[2, 3)$. The round trip must restore the extent and the entries, and each comparison allows $10^{-12}$ in the summed absolute difference of the six times that it reads.

```qvr
define bounds_of(moved : D.Result[T.Problem, T.Stream[Int, Recording, T.Interval]]) : Real[Fin 2] !{} =
    case moved
        D.Ok(T.Stream(_, _, D.Cons(T.Held(a, b, _), D.Nil))) =>
            return [a, b]
        _ =>
            return [-1000000.0, -1000000.0]

define then_convert(mapping : M.ClockMap[Recording, Recording], moved : D.Result[T.Problem, T.Stream[Int, Recording, T.Interval]]) : D.Result[T.Problem, T.Stream[Int, Recording, T.Interval]] !{} =
    case moved
        D.Ok(y) =>
            convert[Int, Recording, Recording, T.Interval](mapping, y)
        D.Err(problem) =>
            return D.Err(problem)

define conversion_laws(first_scale : Real, first_offset : Real, second_scale : Real, second_offset : Real) : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let x = T.Stream(recording, T.Undeclared, D.Cons(T.Held(0.5, 2.0, 4), D.Nil))
    let f = M.Affine(recording, recording, first_scale, first_offset)
    let g = M.Affine(recording, recording, second_scale, second_offset)
    let composite <- K.compose[Recording, Recording, Recording](g, f)
    let once <- convert[Int, Recording, Recording, T.Interval](f, x)
    let staged <- then_convert(g, once)
    let inverse <- M.invert[Recording, Recording](f)
    let undone <- then_convert(inverse, once)
    let a <- bounds_of(staged)
    let c <- bounds_of(undone)
    case composite
        D.Ok(h) =>
            let direct <- convert[Int, Recording, Recording, T.Interval](h, x)
            let b <- bounds_of(direct)
            return a[0] > -1000000.0 && sum(abs(a - b)) <= 1e-12 * (1.0 + sum(abs(a))) && sum(abs(c - [0.5, 2.0])) <= 1e-12
        D.Err(_) =>
            return false

property "conversion respects the composition and inversion of clock maps" [numbers=float64] forall (first_scale : Real in [1/2, 1, 3], first_offset : Real in [-1, 0, 5/2], second_scale : Real in [1/4, 2], second_offset : Real in [-3, 1/3]) =
    expect conversion_laws(first_scale, first_offset, second_scale, second_offset)

# The declared extent and the two entries of a stream, each entry as its start
# and its end, which coincide for an event and a sample.
define readings[s : T.Support](moved : D.Result[T.Problem, T.Stream[Int, Recording, s]]) : Real[Fin 6] !{} =
    case moved
        D.Ok(T.Stream(_, T.Declared(low, high), D.Cons(first, D.Cons(second, D.Nil)))) =>
            let a <- span(first)
            let b <- span(second)
            return [low, high, a[0], a[1], b[0], b[1]]
        _ =>
            return [-1000000.0, -1000000.0, -1000000.0, -1000000.0, -1000000.0, -1000000.0]
where
    define span(entry : T.Timed[Int](s)) : Real * Real !{} =
        case entry
            T.Event(time, _) =>
                return (time, time)
            T.Sample(time, _) =>
                return (time, time)
            T.Held(start, stop, _) =>
                return (start, stop)

define reconvert[s : T.Support](mapping : M.ClockMap[Recording, Recording], moved : D.Result[T.Problem, T.Stream[Int, Recording, s]]) : D.Result[T.Problem, T.Stream[Int, Recording, s]] !{} =
    case moved
        D.Ok(y) =>
            convert[Int, Recording, Recording, s](mapping, y)
        D.Err(problem) =>
            return D.Err(problem)

# Both laws at two piecewise maps, for a stream of any support with a declared extent and two entries.
define piecewise_laws[s : T.Support](x : T.Stream[Int, Recording, s], expected : Real[Fin 6]) : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let recording = C.MetricClock(Recording, run, "recording", 1.0)
    let first <- M.piecewise[Recording, Recording, 3](recording, recording, [0.0, 1.0, 3.0], [0.0, 2.0, 3.0], D.None)
    let second <- M.piecewise[Recording, Recording, 3](recording, recording, [0.0, 2.5, 3.0], [1.0, 2.0, 6.0], D.None)
    case (first, second)
        (D.Ok(f), D.Ok(g)) =>
            let composite <- K.compose[Recording, Recording, Recording](g, f)
            let inverse <- M.invert[Recording, Recording](f)
            let once <- convert[Int, Recording, Recording, s](f, x)
            let staged <- reconvert[s](g, once)
            let undone <- reconvert[s](inverse, once)
            let a <- readings[s](staged)
            let b <- readings[s](undone)
            let start <- readings[s](D.Ok(x))
            case composite
                D.Ok(h) =>
                    let direct <- convert[Int, Recording, Recording, s](h, x)
                    let c <- readings[s](direct)
                    return sum(abs(a - expected)) <= 1e-12 && sum(abs(c - expected)) <= 1e-12 && sum(abs(b - start)) <= 1e-12
                D.Err(_) =>
                    return false
        _ =>
            return false

define law_clock() : C.Clock[Recording](C.Metric) !{} =
    let run : C.Run = {session = "s", run = "1"}
    return C.MetricClock(Recording, run, "recording", 1.0)

define laws_by_support() : Bool !{} =
    let recording <- law_clock()
    let extent = T.Declared(0.0, 3.0)
    let points = T.Stream(recording, extent, D.Cons(T.Event(0.5, 4), D.Cons(T.Event(2.5, 5), D.Nil)))
    let samples = T.Stream(recording, extent, D.Cons(T.Sample(0.5, 4), D.Cons(T.Sample(2.5, 5), D.Nil)))
    let spans = T.Stream(recording, extent, D.Cons(T.Held(0.5, 2.5, 4), D.Cons(T.Held(2.0, 3.0, 5), D.Nil)))
    let a <- piecewise_laws[T.Point](points, [1.0, 6.0, 1.4, 1.4, 4.0, 4.0])
    let b <- piecewise_laws[T.Sampled](samples, [1.0, 6.0, 1.4, 1.4, 4.0, 4.0])
    let c <- piecewise_laws[T.Interval](spans, [1.0, 6.0, 1.4, 4.0, 2.0, 6.0])
    return a && b && c

test "conversion by piecewise maps respects composition and inversion for each support and a declared extent" [numbers=float64] =
    expect laws_by_support()
```

