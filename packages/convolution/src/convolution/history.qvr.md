---
title: "History-dependent kernels"
description: "Computes predictors in which the contribution of an event depends on the events strictly before it, as well as on its lag."
---

The response to a word may depend on how many words preceded it, or on how recently they came. In the encodings of [`convolution.encode`](encode.qvr.md) and [`convolution.tables`](tables.qvr.md), each event contributes independently of the others, so such a dependence cannot be stated. This module removes that restriction by passing each event, together with the events strictly before it, to a response function that the caller supplies.

## History-dependent kernels

For an event $e_i$ at $t_i$, let $\mathcal{H}_i = \{e_j : t_j < t_i\}$ be the events strictly before it. `history_points` computes

$$Z_{tc} = \sum_{i\,:\,t_i \leq t} g_c(e_i,\ \mathcal{H}_i,\ t - t_i),$$

where the function $g_c$ is supplied by the caller and returns the whole contribution of an event. The encoding of [`convolution.encode`](encode.qvr.md) with a kernel that is zero at negative lags is the special case $g_c(e_i, \mathcal{H}_i, \ell) = v_i h_c(\ell)$.

The response function receives a `History[P]`, a record of the event, the list of earlier events, the lag in seconds, and the clock's number of seconds per unit. The payload type `P` is the caller's, so an event may be a real amplitude or a mark with further fields. The times of the events in the history are in the units of the clock, and `seconds_per_unit` converts differences between them to seconds.

Events at the same time have the same history and do not appear in each other's. When the stream is in order of time, the history lists the most recent event first, and one pass over the stream builds every history. For a stream in another order, each history is the earlier events in the reverse of their order in the stream, and building the histories takes time quadratic in the number of events.

`history_points` has no lag bounds. Every event at or before a prediction time is passed to the response function, including an event at lag zero, and so the function itself must return zero beyond the support it intends. The cost of each prediction time thus grows with the number of events before it.

The stream and the prediction times are checked as in [`convolution.encode`](encode.qvr.md): an invalid stream, a clock of another run or with another unit, and a prediction time that is not finite are refused in that order, and a predictor that is not finite gives `NonFinite`. The payloads are not checked, since their type is the caller's.

```qvr
import clocks as C
import clocks.grids as G
import convolution as Cv
import convolution.encode as E
import convolution.tables as Tb
import std.data as D
import std.math as Math
import timecourse as T

export family History[P : Type] : Type = {event : T.Timed[P](T.Point), earlier : D.List[T.Timed[P](T.Point)], lag : Real, seconds_per_unit : Real}

family EventHistory[P : Type] : Type = {event : T.Timed[P](T.Point), earlier : D.List[T.Timed[P](T.Point)]}

define time_of[P : Type](entry : T.Timed[P](T.Point)) : Real !{} =
    case entry
        T.Event(time, _) =>
            return time

# The events strictly before a cutoff, the latest first when the stream is in order.
define strictly_earlier[P : Type](entries : D.List[T.Timed[P](T.Point)], cutoff : Real) : D.List[T.Timed[P](T.Point)] !{} =
    let kept <- D.filter[T.Timed[P](T.Point)](before, entries)
    D.reverse[T.Timed[P](T.Point)](kept)
where
    define before(entry : T.Timed[P](T.Point)) : Bool !{} =
        let time <- time_of[P](entry)
        return time < cutoff

define histories[P : Type](entries : D.List[T.Timed[P](T.Point)]) : D.List[EventHistory[P]] !{} =
    D.List.map[T.Timed[P](T.Point), EventHistory[P]](with_history, entries)
where
    define with_history(event : T.Timed[P](T.Point)) : EventHistory[P] !{} =
        let time <- time_of[P](event)
        let previous <- strictly_earlier[P](entries, time)
        return {event = event, earlier = previous}

record Order {ordered : Bool, previous : Real}

define ordered_events[P : Type](entries : D.List[T.Timed[P](T.Point)], start : Real) : Bool !{} =
    let initial : Order = {ordered = true, previous = start}
    let final <- D.fold_left[T.Timed[P](T.Point), Order](step, initial, entries)
    return final.ordered
where
    define step(state : Order, entry : T.Timed[P](T.Point)) : Order !{} =
        let time <- time_of[P](entry)
        return {ordered = state.ordered && time >= state.previous, previous = time}

family Sharing[P : Type] : Type = {previous : Real, coincident : D.List[T.Timed[P](T.Point)], earlier : D.List[T.Timed[P](T.Point)], reversed : D.List[EventHistory[P]]}

# In a stream in order of time, events at one time share the history of everything before it.
define shared_histories[P : Type](entries : D.List[T.Timed[P](T.Point)], start : Real) : D.List[EventHistory[P]] !{} =
    let initial : Sharing[P] = {previous = start, coincident = D.Nil, earlier = D.Nil, reversed = D.Nil}
    let final <- D.fold_left[T.Timed[P](T.Point), Sharing[P]](step, initial, entries)
    D.reverse[EventHistory[P]](final.reversed)
where
    define step(state : Sharing[P], event : T.Timed[P](T.Point)) : Sharing[P] !{} =
        let time <- time_of[P](event)
        if time == state.previous then
            let entry : EventHistory[P] = {event = event, earlier = state.earlier}
            return {previous = time, coincident = D.Cons(event, state.coincident), earlier = state.earlier, reversed = D.Cons(entry, state.reversed)}
        else
            let past <- D.append[T.Timed[P](T.Point)](state.coincident, state.earlier)
            let entry : EventHistory[P] = {event = event, earlier = past}
            return {previous = time, coincident = D.Cons(event, D.Nil), earlier = past, reversed = D.Cons(entry, state.reversed)}

define event_histories[P : Type](entries : D.List[T.Timed[P](T.Point)], ordered : Bool, start : Real) : D.List[EventHistory[P]] !{} =
    if ordered then
        shared_histories[P](entries, start)
    else
        histories[P](entries)

define history_row[P : Type, K : Nat](entries : D.List[EventHistory[P]], response : History[P] -> Real[Fin K] !{}, at : Real, seconds : Real, total : Real[Fin K]) : Real[Fin K] !{} =
    D.fold_left[EventHistory[P], Real[Fin K]](add, total, entries)
where
    define add(running : Real[Fin K], entry : EventHistory[P]) : Real[Fin K] !{} =
        let time <- time_of[P](entry.event)
        if time <= at then
            let input : History[P] = {event = entry.event, earlier = entry.earlier, lag = (at - time) * seconds, seconds_per_unit = seconds}
            let contribution <- response(input)
            return running + contribution
        else
            return running

export define history_points[P : Type, C0 : Type, n : Nat, K : Nat](x : T.Stream[P, C0, T.Point], at : G.Times[C0, n], response : History[P] -> Real[Fin K] !{}) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- T.validate[P, C0, T.Point](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(T.Stream(clock, _, entries)), G.Times(target, times)) =>
            let same <- C.same_metric[C0](clock, target)
            let times_ok <- Cv.finite_array[n](times)
            if not same then
                let mismatch <- E.clock_mismatch[C0](clock, target)
                return D.Err(mismatch)
            else
                if not times_ok then
                    return D.Err(Cv.TimeProblem(T.InvalidTime))
                else
                    let seconds <- C.seconds_per_unit[C0](clock)
                    let infinity <- Math.inf()
                    let ordered <- ordered_events[P](entries, -infinity)
                    let contextual <- event_histories[P](entries, ordered, -infinity)
                    let zero = for k : Fin K. 0.0
                    let rows <- traverse(times, time -> history_row(contextual, response, time, seconds, zero))
                    E.checked_rows[n, K](rows)
```

## Tests

The first test checks the mismatch of units. A stream on a clock in seconds and prediction times on a clock of the same run in milliseconds are refused with `UnitMismatch` by `encode_stream` through `Points` and through `Intervals`, by `encode_table`, and by `history_points`. The same four functions refuse prediction times on a clock of another run with the same unit, and the test requires `WrongRun` from each.

The second test uses four events at 0 s, 1 s, 1 s, and 3 s with values 2, 3, 5, and 7. With a response function that ignores its history and returns the value times a box on $[0, 1.5)$, `history_points` gives exactly the predictors of `encode_stream` through `Points` at 0 s, 1 s, and 2 s, which are 2, 10, and 8. With a response function that, at lags below 1.5 s, multiplies the value by one plus the number of earlier events, and that is zero at later lags, the predictors are 2, 18, and 16. The two events at 1 s each count only the event at 0 s, and neither counts the other or the later event at 3 s.

The same four events in another order give the same predictors, which checks the path for streams that are not in order of time. The response functions of this test use at most the number of earlier events, and so they do not depend on the order of the events within a history.

The last test checks that order with a response that returns the value of the first event of the history at lag zero. For events with values 2, 3 and 5 at 0, 1 and 2 s, a stream in order of time gives the predictors 0, 2 and 3 at those times, so that the most recent earlier event comes first. The same events in the stream order 1, 2, 0 s give 0, 2 and 2, since the history then reverses the order of the stream.

```qvr
family Acquisition : Type
    constructor Acquisition : Acquisition

define clock(run : String, seconds : Real) : C.Clock[Acquisition](C.Metric) !{} =
    let key : C.Run = {session = "s", run = run}
    return C.MetricClock(Acquisition, key, "acquisition", seconds)

define unit_mismatch[n : Nat, K : Nat](result : D.Result[Cv.Problem, Real[Fin n, Fin K]]) : Bool !{} =
    case result
        D.Err(Cv.TimeProblem(T.TimeProblem(C.UnitMismatch))) =>
            return true
        _ =>
            return false

define refuses_other_units() : Bool !{} =
    let base <- clock("first", 1.0)
    let milliseconds <- clock("first", 0.001)
    let points : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, D.Cons(T.Event(0.0, 1.0), D.Nil))
    let spans : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, D.Cons(T.Held(0.0, 1.0, 1.0), D.Nil))
    let rows : Tb.EventTable[Acquisition, 1] = Tb.PointRows(base, T.Undeclared, [0.0], [1.0])
    let at : G.Times[Acquisition, 1] = G.Times(milliseconds, [500.0])
    let basis <- Cv.box(0.0, 1.0)
    case basis
        D.Ok(b) =>
            let a <- E.encode_stream[Acquisition, 1, 1](E.Points, b, points, at)
            let c <- E.encode_stream[Acquisition, 1, 1](E.Intervals, b, spans, at)
            let d <- Tb.encode_table[Acquisition, 1, 1, 1](b, rows, at)
            let e <- history_points[Real, Acquisition, 1, 1](points, at, constant)
            let first <- unit_mismatch[1, 1](a)
            let second <- unit_mismatch[1, 1](c)
            let third <- unit_mismatch[1, 1](d)
            let fourth <- unit_mismatch[1, 1](e)
            return first && second && third && fourth
        D.Err(_) =>
            return false
where
    define constant(past : History[Real]) : Real[Fin 1] !{} =
        return [1.0]

define wrong_run[n : Nat, K : Nat](result : D.Result[Cv.Problem, Real[Fin n, Fin K]]) : Bool !{} =
    case result
        D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun))) =>
            return true
        _ =>
            return false

define refuses_other_runs() : Bool !{} =
    let base <- clock("first", 1.0)
    let elsewhere <- clock("second", 1.0)
    let points : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, D.Cons(T.Event(0.0, 1.0), D.Nil))
    let spans : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, D.Cons(T.Held(0.0, 1.0, 1.0), D.Nil))
    let rows : Tb.EventTable[Acquisition, 1] = Tb.PointRows(base, T.Undeclared, [0.0], [1.0])
    let at : G.Times[Acquisition, 1] = G.Times(elsewhere, [0.5])
    let basis <- Cv.box(0.0, 1.0)
    case basis
        D.Ok(b) =>
            let a <- E.encode_stream[Acquisition, 1, 1](E.Points, b, points, at)
            let c <- E.encode_stream[Acquisition, 1, 1](E.Intervals, b, spans, at)
            let d <- Tb.encode_table[Acquisition, 1, 1, 1](b, rows, at)
            let e <- history_points[Real, Acquisition, 1, 1](points, at, constant)
            let first <- wrong_run[1, 1](a)
            let second <- wrong_run[1, 1](c)
            let third <- wrong_run[1, 1](d)
            let fourth <- wrong_run[1, 1](e)
            return first && second && third && fourth
        D.Err(_) =>
            return false
where
    define constant(past : History[Real]) : Real[Fin 1] !{} =
        return [1.0]

test "each encoder distinguishes a mismatch of units from another run" [numbers=float64] =
    expect refuses_other_units()
    expect refuses_other_runs()

define stationary_reduction(basis : Cv.Basis[1], stream : T.Stream[Real, Acquisition, T.Point], at : G.Times[Acquisition, 3]) : Bool !{} =
    let stationary <- E.encode_stream[Acquisition, 3, 1](E.Points, basis, stream, at)
    let contextual <- history_points[Real, Acquisition, 3, 1](stream, at, fixed)
    case (stationary, contextual)
        (D.Ok(a), D.Ok(b)) =>
            return a[0, 0] == b[0, 0] && a[1, 0] == b[1, 0] && a[2, 0] == b[2, 0]
        _ =>
            return false
where
    define fixed(h : History[Real]) : Real[Fin 1] !{} =
        case h.event
            T.Event(_, value) =>
                let response <- basis.values(h.lag)
                return value * response

family Evidence : Type
    constructor Evidence : Evidence

define amplification(h : History[T.Mark[Real, Evidence]]) : Real[Fin 1] !{} =
    case h.event
        T.Event(_, mark) =>
            let count <- D.length[T.Timed[T.Mark[Real, Evidence]](T.Point)](h.earlier)
            return [select(h.lag < 1.5, mark.value * (1.0 + real(count)), 0.0)]

define history_examples() : Bool !{} =
    let base <- clock("first", 0.001)
    let real_entries : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(0.0, 2.0), D.Cons(T.Event(1000.0, 3.0), D.Cons(T.Event(1000.0, 5.0), D.Cons(T.Event(3000.0, 7.0), D.Nil))))
    let real_stream : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, real_entries)
    let a : T.Mark[Real, Evidence] = {occurrence = "a", available = C.Tick[Evidence](0), value = 2.0}
    let b : T.Mark[Real, Evidence] = {occurrence = "b", available = C.Tick[Evidence](1), value = 3.0}
    let c : T.Mark[Real, Evidence] = {occurrence = "c", available = C.Tick[Evidence](1), value = 5.0}
    let d : T.Mark[Real, Evidence] = {occurrence = "d", available = C.Tick[Evidence](3), value = 7.0}
    let marked : D.List[T.Timed[T.Mark[Real, Evidence]](T.Point)] = D.Cons(T.Event(0.0, a), D.Cons(T.Event(1000.0, b), D.Cons(T.Event(1000.0, c), D.Cons(T.Event(3000.0, d), D.Nil))))
    let unordered : D.List[T.Timed[T.Mark[Real, Evidence]](T.Point)] = D.Cons(T.Event(3000.0, d), D.Cons(T.Event(1000.0, b), D.Cons(T.Event(0.0, a), D.Cons(T.Event(1000.0, c), D.Nil))))
    let stream : T.Stream[T.Mark[Real, Evidence], Acquisition, T.Point] = T.Stream(base, T.Undeclared, marked)
    let unsorted : T.Stream[T.Mark[Real, Evidence], Acquisition, T.Point] = T.Stream(base, T.Undeclared, unordered)
    let at : G.Times[Acquisition, 3] = G.Times(base, [0.0, 1000.0, 2000.0])
    let basis <- Cv.box(0.0, 1.5)
    let result <- history_points[T.Mark[Real, Evidence], Acquisition, 3, 1](stream, at, amplification)
    let reordered <- history_points[T.Mark[Real, Evidence], Acquisition, 3, 1](unsorted, at, amplification)
    case (basis, result, reordered)
        (D.Ok(fixed), D.Ok(values), D.Ok(others)) =>
            let reduced <- stationary_reduction(fixed, real_stream, at)
            let stationary <- E.encode_stream[Acquisition, 3, 1](E.Points, fixed, real_stream, at)
            case stationary
                D.Ok(z) =>
                    return reduced && z[0, 0] == 2.0 && z[1, 0] == 10.0 && z[2, 0] == 8.0 && values[0, 0] == 2.0 && values[1, 0] == 18.0 && values[2, 0] == 16.0 && others[0, 0] == 2.0 && others[1, 0] == 18.0 && others[2, 0] == 16.0
                D.Err(_) =>
                    return false
        _ =>
            return false

test "a fixed history kernel reduces exactly and marked history ignores coincident and future events" [numbers=float64] =
    expect history_examples()

define latest_earlier(h : History[Real]) : Real[Fin 1] !{} =
    case h.earlier
        D.Nil =>
            return [0.0]
        D.Cons(T.Event(_, value), _) =>
            return [select(h.lag == 0.0, value, 0.0)]

define history_order() : Bool !{} =
    let base <- clock("first", 0.001)
    let ordered : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, D.Cons(T.Event(0.0, 2.0), D.Cons(T.Event(1000.0, 3.0), D.Cons(T.Event(2000.0, 5.0), D.Nil))))
    let shuffled : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, D.Cons(T.Event(1000.0, 3.0), D.Cons(T.Event(2000.0, 5.0), D.Cons(T.Event(0.0, 2.0), D.Nil))))
    let at : G.Times[Acquisition, 3] = G.Times(base, [0.0, 1000.0, 2000.0])
    let in_order <- history_points[Real, Acquisition, 3, 1](ordered, at, latest_earlier)
    let out_of_order <- history_points[Real, Acquisition, 3, 1](shuffled, at, latest_earlier)
    case (in_order, out_of_order)
        (D.Ok(a), D.Ok(b)) =>
            return a[0, 0] == 0.0 && a[1, 0] == 2.0 && a[2, 0] == 3.0 && b[0, 0] == 0.0 && b[1, 0] == 2.0 && b[2, 0] == 2.0
        _ =>
            return false

test "a history lists the most recent event first for an ordered stream and reverses stream order otherwise" [numbers=float64] =
    expect history_order()
```
