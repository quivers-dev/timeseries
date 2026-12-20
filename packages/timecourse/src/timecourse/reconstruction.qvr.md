---
title: "Reconstructing signals from samples"
description: "Holds each sample of a stream until the next, or interpolates linearly between samples, to assign values to the times between them."
---

A sampled stream says what a signal was at its sample times and nothing about the times between them. A predictor that needs a value at every moment must therefore choose a rule for those times. This module gives two such rules for the sampled streams of [`timecourse`](../timecourse.qvr.md): holding each value until the next sample, which yields an interval stream, and linear interpolation at given times. Both read the samples in one pass, as a fold over the stream's entries.

## Holding samples

Holding reconstructs a signal from samples $(t_0, v_0), \ldots, (t_m, v_m)$ by keeping each value until the next sample,

$$v(t) = v_i, \qquad t_i \leq t < t_{i+1}.$$

The last value is held until an end time that must be supplied, since the samples do not determine it. `hold` takes the end as an argument, and `held` uses the end of the stream's declared extent.

```qvr
import clocks as C
import clocks.grids as G
import std.data as D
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

For a time between two samples, `interpolate` returns

$$v(t) = v_i + (v_{i+1} - v_i)\,\frac{t - t_i}{t_{i+1} - t_i}, \qquad t_i \leq t \leq t_{i+1}.$$

A time outside the span of the samples is refused. One pass over the samples checks that their times increase and, for each requested time, interpolates on the first pair of samples whose later time is not before it.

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

The test holds two samples until a given end, refuses an end that does not follow the last sample, and interpolates between two others.

```qvr
family Recording : Type
    constructor Recording : Recording

define reconstruction_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let samples = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.25, 2.0), D.Cons(T.Sample(0.5, 4.0), D.Nil)))
    let line = T.Stream(clock, T.Undeclared, D.Cons(T.Sample(0.0, 0.0), D.Cons(T.Sample(1.0, 2.0), D.Nil)))
    let good <- hold[Real, Recording](samples, 1.0)
    let bad <- hold[Real, Recording](samples, 0.5)
    let value <- interpolate[Recording, 1](line, G.Times(clock, [0.25]))
    case (good, bad, value)
        (D.Ok(T.Stream(_, _, D.Cons(T.Held(a, b, u), D.Cons(T.Held(c, d, v), D.Nil)))), D.Err(T.InvalidInterval), D.Ok(estimate)) =>
            return abs(estimate[0] - 0.5) < 1.0e-12 && a == 0.25 && b == 0.5 && u == 2.0 && c == 0.5 && d == 1.0 && v == 4.0
        _ =>
            return false

test "held and interpolated values agree with their reconstructions" [numbers=float64] =
    expect reconstruction_tests()
```
