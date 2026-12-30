---
title: "Reconstructing signals from samples"
description: "Holds each sample of a stream until the next, or interpolates linearly between samples, to assign values to the times between them."
---

A sampled stream says what a signal was at its sample times and nothing about the times between them, and so a predictor that needs a value at every moment must choose a rule for those times. This module provides two such rules for the sampled streams of [`timecourse`](../timecourse.qvr.md): the zero-order hold, which keeps each value until the next sample and yields an interval stream, and linear interpolation at given times. Both read the samples in one pass, as a fold over the stream's entries, and both require the sample times to increase strictly.

## Holding samples

The zero-order hold reconstructs a signal from samples $(t_0, v_0), \ldots, (t_m, v_m)$ by keeping each value until the next sample,

$$v(t) = v_i, \qquad t_i \leq t < t_{i+1}.$$

The samples do not determine how long the last value lasts, and so an end time must be supplied in the place of $t_{m+1}$. `hold` takes the end as an argument. `held` uses the closing bound of the stream's declared extent, and it returns `UndeclaredExtent` for a stream that declares none.

`hold` returns the first of four refusals: `InvalidTime` when the end is not finite; the problem that `T.validate` reports for the stream; `NonIncreasingSamples` when a sample time does not exceed the one before it; and `InvalidInterval` when the end does not exceed the last sample time.

The extent of the result runs from the start of the declared extent, or from the first sample when the extent is undeclared, to the end time. An end later than the declared closing bound thus extends the extent. When a declared extent begins before the first sample, the result assigns no value to the times between the two, since no sample precedes them.

An empty stream with an undeclared extent yields an empty interval stream with an undeclared extent. An empty stream with a declared extent $[a, b)$ yields an empty interval stream with the extent from $a$ to the end time, and it is refused with `InvalidInterval` when the end does not exceed $a$.

```qvr
import clocks as C
import clocks.grids as G
import std.data as D
import std.math as Math
import timecourse as T

# The samples read so far: the first refusal, the last sample, and the intervals closed so far in reverse order.
family Holding[P : Type] : Type = {status : D.Result[T.Problem, Bool], previous : D.Option[Real * P], reversed : D.List[T.Timed[P](T.Interval)]}

define hold_step[P : Type](state : Holding[P], entry : T.Timed[P](T.Sampled)) : Holding[P] !{} =
    case state.status
        D.Err(_) =>
            return state
        D.Ok(_) =>
            case entry
                T.Sample(time, payload) =>
                    case state.previous
                        D.None =>
                            return {status = state.status, previous = D.Some((time, payload)), reversed = state.reversed}
                        D.Some((start, value)) =>
                            if start >= time then
                                return {status = D.Err(T.NonIncreasingSamples), previous = state.previous, reversed = state.reversed}
                            else
                                return {status = state.status, previous = D.Some((time, payload)), reversed = D.Cons(T.Held(start, time, value), state.reversed)}

define held_entries[P : Type](entries : D.List[T.Timed[P](T.Sampled)], end : Real) : D.Result[T.Problem, D.List[T.Timed[P](T.Interval)]] !{} =
    let empty : Holding[P] = {status = D.Ok(true), previous = D.None, reversed = D.Nil}
    let read <- D.fold_left[T.Timed[P](T.Sampled), Holding[P]](hold_step, empty, entries)
    case (read.status, read.previous)
        (D.Err(problem), _) =>
            return D.Err(problem)
        (D.Ok(_), D.None) =>
            return D.Ok(D.Nil)
        (D.Ok(_), D.Some((time, payload))) =>
            if time < end then
                let intervals <- D.reverse[T.Timed[P](T.Interval)](D.Cons(T.Held(time, end, payload), read.reversed))
                return D.Ok(intervals)
            else
                return D.Err(T.InvalidInterval)

export define hold[P : Type, C0 : Type](source : T.Stream[P, C0, T.Sampled], end : Real) : D.Result[T.Problem, T.Stream[P, C0, T.Interval]] !{} =
    let checked <- T.validate[P, C0, T.Sampled](source)
    let finite <- C.finite(end)
    if not finite then
        return D.Err(T.InvalidTime)
    else
        case checked
            D.Err(problem) =>
                return D.Err(problem)
            D.Ok(T.Stream(clock, extent, entries)) =>
                let reconstructed <- held_entries[P](entries, end)
                case reconstructed
                    D.Err(problem) =>
                        return D.Err(problem)
                    D.Ok(held) =>
                        case (extent, held)
                            (T.Declared(start, _), _) =>
                                let range = T.Declared(start, end)
                                T.validate[P, C0, T.Interval](T.Stream(clock, range, held))
                            (T.Undeclared, D.Cons(T.Held(start, _, _), _)) =>
                                return D.Ok(T.Stream(clock, T.Declared(start, end), held))
                            (T.Undeclared, D.Nil) =>
                                return D.Ok(T.Stream[P, C0, T.Interval](clock, T.Undeclared, D.Nil))

export define held[P : Type, C0 : Type](source : T.Stream[P, C0, T.Sampled]) : D.Result[T.Problem, T.Stream[P, C0, T.Interval]] !{} =
    case source
        T.Stream(_, T.Undeclared, _) =>
            return D.Err(T.UndeclaredExtent)
        T.Stream(_, T.Declared(_, end), _) =>
            hold[P, C0](source, end)
```

## Linear interpolation

For a requested time $t$ between two consecutive samples, `interpolate` returns

$$v(t) = v_i + (v_{i+1} - v_i)\,\frac{t - t_i}{t_{i+1} - t_i}, \qquad t_i \leq t \leq t_{i+1}.$$

The two formulas that apply at a sample time agree there, and so the closed interval introduces no ambiguity. One pass over the samples checks that their times increase and, for each requested time, evaluates the formula on the first pair of consecutive samples whose later time is not before it.

`interpolate` does not extrapolate. It returns the first of the following refusals: the problem that `T.validate` reports for the stream; `TimeProblem(C.WrongRun)` or `TimeProblem(C.UnitMismatch)` when the clock of the requested times disagrees with the stream's clock in run or in unit; `NonIncreasingSamples`; and `OutsideSeries` when the stream is empty or some requested time lies outside $[t_0, t_m]$. A requested time that is not a number fails the last comparison and is refused in the same way. A stream with a single sample has a value only at the time of that sample.

```qvr
# Interpolation at n times, carried over the samples in order: the previous sample, whether the sample times increase so far, which times have been reached, and their values.
family Interpolation[n : Nat] : Type = {times : Real[Fin n], previous : D.Option[Real * Real], increasing : Bool, done : Bool[Fin n], values : Real[Fin n]}

define interpolation_step[n : Nat](state : Interpolation[n], entry : T.Timed[Real](T.Sampled)) : Interpolation[n] !{} =
    case entry
        T.Sample(b, y) =>
            case state.previous
                D.None =>
                    return {times = state.times, previous = D.Some((b, y)), increasing = state.increasing, done = state.done, values = state.values}
                D.Some((a, x)) =>
                    let hit = for i : Fin n. not state.done[i] && state.times[i] <= b
                    let values = for i : Fin n. select(hit[i], x + (y - x) * (state.times[i] - a) / (b - a), state.values[i])
                    let done = for i : Fin n. state.done[i] || hit[i]
                    return {times = state.times, previous = D.Some((b, y)), increasing = state.increasing && a < b, done = done, values = values}

export define interpolate[C0 : Type, n : Nat](source : T.Stream[Real, C0, T.Sampled], at : G.Times[C0, n]) : D.Result[T.Problem, Real[Fin n]] !{} =
    let valid <- T.validate[Real, C0, T.Sampled](source)
    case (valid, at)
        (D.Err(problem), _) =>
            return D.Err(problem)
        (D.Ok(T.Stream(clock, _, entries)), G.Times(reference, times)) =>
            let match <- C.same_metric[C0](clock, reference)
            let same <- C.same_run[C0, C0, C.Metric, C.Metric](clock, reference)
            let start : Interpolation[n] = {times = times, previous = D.None, increasing = true, done = for i : Fin n. false, values = for i : Fin n. 0.0}
            let read <- D.fold_left[T.Timed[Real](T.Sampled), Interpolation[n]](interpolation_step, start, entries)
            let first <- D.head[T.Timed[Real](T.Sampled)](entries)
            let last <- D.last[T.Timed[Real](T.Sampled)](entries)
            if not same then
                return D.Err(T.TimeProblem(C.WrongRun))
            else
                if not match then
                    return D.Err(T.TimeProblem(C.UnitMismatch))
                else
                    if not read.increasing then
                        return D.Err(T.NonIncreasingSamples)
                    else
                        case (first, last)
                            (D.Some(T.Sample(a, _)), D.Some(T.Sample(b, c))) =>
                                let size <- G.count[n]()
                                let in_span = for i : Fin n. int((a <= times[i]) && (times[i] <= b))
                                if sum(in_span) == size then
                                    let values = for i : Fin n. select(read.done[i], read.values[i], c)
                                    return D.Ok(values)
                                else
                                    return D.Err(T.OutsideSeries)
                            _ =>
                                return D.Err(T.OutsideSeries)
```

## Examples

The first test below holds the samples $(0.25, 2)$ and $(0.5, 4)$ until 1.0, which gives the value 2 on $[0.25, 0.5)$ and the value 4 on $[0.5, 1.0)$. It checks that an end of 0.5, which equals the last sample time, is refused with `InvalidInterval`.

The same test interpolates the line through $(0, 0)$ and $(1, 2)$ at 0.25 and compares the result with 0.5 to within $10^{-12}$, a tolerance small enough that only rounding error could pass. On the samples $(0, 0)$, $(1, 1)$, and $(2, 0)$, which are not collinear, it requires $1/2$ at both 0.5 and 1.5 to within the same tolerance. The test would thus fail if a later segment overwrote the value that a time takes from the segment that contains it.

The second test covers `held` and the refusals. On the samples of the first test with the declared extent $[0, 1)$, `held` closes the last interval at 1 and keeps the extent, and it refuses a stream with an undeclared extent with `UndeclaredExtent`. Samples at 0.5 and then 0.25 are refused with `NonIncreasingSamples` by both `hold` and `interpolate`, and a time of 1.5 on samples at 0 and 1 is refused with `OutsideSeries`. The interpolant takes the sample values 0 and 2 exactly at the knots, and a single sample of 3 at 0.5 has that value at 0.5 and is refused with `OutsideSeries` at 0.75.

The third test holds streams without samples. For an empty stream with the extent $[0, 1)$, `held` returns an empty interval stream with that extent, and `hold` with an end of 2 returns one with the extent $[0, 2)$. An empty stream with an undeclared extent gives an empty interval stream with an undeclared extent, and an infinite end is refused with `InvalidTime`.

The fourth test checks the remaining refusals of `interpolate`. Times on a clock of another run, whose unit also differs, give `TimeProblem(C.WrongRun)`. Times on a clock of the same run with a unit of a millisecond give `TimeProblem(C.UnitMismatch)`, though the samples of that stream are out of order, and so the clocks are compared before the sample times. An empty stream with the extent $[0, 1)$ gives `OutsideSeries`.

```qvr
family Recording : Type
    constructor Recording : Recording

define reconstruction_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let samples = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.25, 2.0), D.Cons(T.Sample(0.5, 4.0), D.Nil)))
    let line = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.0, 0.0), D.Cons(T.Sample(1.0, 2.0), D.Nil)))
    let peak = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.0, 0.0), D.Cons(T.Sample(1.0, 1.0), D.Cons(T.Sample(2.0, 0.0), D.Nil))))
    let good <- hold[Real, Recording](samples, 1.0)
    let bad <- hold[Real, Recording](samples, 0.5)
    let value <- interpolate[Recording, 1](line, G.Times(clock, [0.25]))
    let bent <- interpolate[Recording, 2](peak, G.Times(clock, [0.5, 1.5]))
    case (good, bad, value, bent)
        (D.Ok(T.Stream(_, _, D.Cons(T.Held(a, b, u), D.Cons(T.Held(c, d, v), D.Nil)))), D.Err(T.InvalidInterval), D.Ok(estimate), D.Ok(sides)) =>
            return abs(estimate[0] - 0.5) < 1.0e-12 && a == 0.25 && b == 0.5 && u == 2.0 && c == 0.5 && d == 1.0 && v == 4.0 && abs(sides[0] - 0.5) < 1.0e-12 && abs(sides[1] - 0.5) < 1.0e-12
        _ =>
            return false

test "held and interpolated values agree with their reconstructions" [numbers=float64] =
    expect reconstruction_tests()

define reconstruction_refusals() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let declared = T.Stream(clock, T.Declared(0.0, 1.0), D.Cons(T.Sample(0.25, 2.0), D.Cons(T.Sample(0.5, 4.0), D.Nil)))
    let undeclared = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.25, 2.0), D.Nil))
    let backward = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.5, 1.0), D.Cons(T.Sample(0.25, 2.0), D.Nil)))
    let line = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.0, 0.0), D.Cons(T.Sample(1.0, 2.0), D.Nil)))
    let single = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.5, 3.0), D.Nil))
    let kept <- held[Real, Recording](declared)
    let unknown <- held[Real, Recording](undeclared)
    let unheld <- hold[Real, Recording](backward, 1.0)
    let uninterpolated <- interpolate[Recording, 1](backward, G.Times(clock, [0.3]))
    let beyond <- interpolate[Recording, 1](line, G.Times(clock, [1.5]))
    let knots <- interpolate[Recording, 2](line, G.Times(clock, [0.0, 1.0]))
    let alone <- interpolate[Recording, 1](single, G.Times(clock, [0.5]))
    let off <- interpolate[Recording, 1](single, G.Times(clock, [0.75]))
    case (kept, unknown, unheld, uninterpolated, beyond, knots, alone, off)
        (D.Ok(T.Stream(_, T.Declared(lo, hi), D.Cons(T.Held(a, b, u), D.Cons(T.Held(c, d, v), D.Nil)))), D.Err(T.UndeclaredExtent), D.Err(T.NonIncreasingSamples), D.Err(T.NonIncreasingSamples), D.Err(T.OutsideSeries), D.Ok(ends), D.Ok(only), D.Err(T.OutsideSeries)) =>
            return lo == 0.0 && hi == 1.0 && a == 0.25 && b == 0.5 && u == 2.0 && c == 0.5 && d == 1.0 && v == 4.0 && ends[0] == 0.0 && ends[1] == 2.0 && only[0] == 3.0
        _ =>
            return false

test "holding and interpolation refuse unordered samples and times outside the samples" [numbers=float64] =
    expect reconstruction_refusals()

# Empty streams with and without a declared extent, and an end that is not finite.
define empty_holds() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let declared = T.Stream[Real, Recording, T.Sampled](clock, T.Declared(0.0, 1.0), D.Nil)
    let undeclared = T.Stream[Real, Recording, T.Sampled](clock, T.Undeclared, D.Nil)
    let samples = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.25, 2.0), D.Nil))
    let infinity <- Math.inf()
    let closed <- held[Real, Recording](declared)
    let stretched <- hold[Real, Recording](declared, 2.0)
    let open <- hold[Real, Recording](undeclared, 1.0)
    let endless <- hold[Real, Recording](samples, infinity)
    case (closed, stretched, open, endless)
        (D.Ok(T.Stream(_, T.Declared(a, b), D.Nil)), D.Ok(T.Stream(_, T.Declared(c, d), D.Nil)), D.Ok(T.Stream(_, T.Undeclared, D.Nil)), D.Err(T.InvalidTime)) =>
            return a == 0.0 && b == 1.0 && c == 0.0 && d == 2.0
        _ =>
            return false

test "holding an empty stream keeps or omits its extent, and an end must be finite" [numbers=float64] =
    expect empty_holds()

define interpolation_clocks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let other_run : C.Run = {session = "s", run = "2"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let elsewhere = C.MetricClock(Recording, other_run, "recording", 0.001)
    let milliseconds = C.MetricClock(Recording, run, "recording", 0.001)
    let line = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.0, 0.0), D.Cons(T.Sample(1.0, 2.0), D.Nil)))
    let backward = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(1.0, 0.0), D.Cons(T.Sample(0.0, 2.0), D.Nil)))
    let vacant = T.Stream[Real, Recording, T.Sampled](clock, T.Declared(0.0, 1.0), D.Nil)
    let foreign <- interpolate[Recording, 1](line, G.Times(elsewhere, [0.5]))
    let scaled <- interpolate[Recording, 1](backward, G.Times(milliseconds, [0.5]))
    let empty <- interpolate[Recording, 1](vacant, G.Times(clock, [0.5]))
    case (foreign, scaled, empty)
        (D.Err(T.TimeProblem(C.WrongRun)), D.Err(T.TimeProblem(C.UnitMismatch)), D.Err(T.OutsideSeries)) =>
            return true
        _ =>
            return false

test "interpolation refuses times on another run or unit before unordered samples, and refuses an empty stream" [numbers=float64] =
    expect interpolation_clocks()
```
