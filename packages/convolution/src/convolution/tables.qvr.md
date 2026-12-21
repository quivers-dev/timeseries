---
title: "Event tables"
description: "Computes the predictors of a linear response model from events or held values stored as columns, with one ordered window reduction per basis."
---

How should the predictors of [`convolution.encode`](encode.qvr.md) be computed when the events are already stored as arrays? Building a [stream](https://github.com/quivers-dev/timeseries/blob/main/packages/timecourse/src/timecourse.qvr.md) of entries first is then unnecessary. This module takes the columns directly and computes the predictors with the builtin [`ordered_window_sum`](https://quivers.dev/reference/qvr/axes-and-order-statistics/#ordered-window-reductions), which visits the events in their stored order for each prediction time.

## Event tables

An `EventTable` holds $e$ events as columns on a metric clock with an extent. `PointRows` has a column of times and a column of amplitudes, and `HeldRows` has columns of starts, stops and amplitudes for values held over $[a_i, b_i)$. Times are in the units of the clock, and differences of times are converted to seconds before a kernel is evaluated.

`encode_table` returns the array $Z_{tc}$ of `encode` over $n$ prediction times and the $K$ components of the basis: sums of kernel values for point rows, and sums of differences of integrals for held rows. Lags outside the bounds of the basis contribute nothing. An empty table or an empty list of prediction times gives an array of zeros.

The function refuses an input for the first of the following reasons that applies, which is the order in which the stream encoder checks them.

1. The clock of the table has a number of seconds per unit that is not finite and positive (`InvalidTime` from `clocks`).
2. A declared extent has a bound that is not finite, or its lower bound is not below its upper bound (`InvalidInterval`).
3. A row is invalid or lies outside a declared extent. The earliest such row in the table decides the reason. A point row is invalid when its time is not finite (`InvalidTime`), and a held row when a bound is not finite or its start is not before its stop (`InvalidInterval`). A point row is outside when its time is below the lower bound or at or above the upper bound, and a held row when it starts below the lower bound or stops above the upper one (`OutsideExtent`).
4. The prediction times are on a clock that is not interchangeable with the clock of the table (the reason that `clock_mismatch` gives).
5. A prediction time is not finite (`InvalidTime`).
6. An amplitude is not finite, or an entry of the result is not finite (`NonFinite`).

The following block defines the table type, these checks and `encode_table`.

```qvr
import clocks as C
import clocks.grids as G
import convolution as Cv
import convolution.encode as E
import std.data as D
import std.math as Math
import timecourse as T

export family EventTable[C0 : Type, e : Nat] : Type
    constructor PointRows : C.Clock[C0](C.Metric) * T.Extent * Real[Fin e] * Real[Fin e] -> EventTable[C0, e]
    constructor HeldRows : C.Clock[C0](C.Metric) * T.Extent * Real[Fin e] * Real[Fin e] * Real[Fin e] -> EventTable[C0, e]

define reduce_table[e : Nat, n : Nat, K : Nat](starts : Real[Fin e], ends : Real[Fin e], amplitudes : Real[Fin e], queries : Real[Fin n], basis : Cv.Basis[K], seconds : Real, held : Bool) : Real[Fin n, Fin K] !{} =
    if length(starts) == 0 || length(queries) == 0 then
        return for i : Fin n. for k : Fin K. 0.0
    else
        let zero = for k : Fin K. 0.0
        if held then
            return ordered_window_sum(starts, ends, amplitudes, queries, seconds, basis.low, basis.high, true, zero, basis.integrals)
        else
            return ordered_window_sum(starts, ends, amplitudes, queries, seconds, basis.low, basis.high, false, zero, basis.values)

define invalid_event_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e], held : Bool) : Bool[Fin e] !{} =
    if held then
        return for j : Fin e. starts[j] - starts[j] != 0.0 || stops[j] - stops[j] != 0.0 || starts[j] >= stops[j]
    else
        return for j : Fin e. starts[j] - starts[j] != 0.0

define outside_event_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e], held : Bool, declared : Bool, low : Real, high : Real) : Bool[Fin e] !{} =
    if declared then
        if held then
            return for j : Fin e. starts[j] < low || stops[j] > high
        else
            return for j : Fin e. starts[j] < low || starts[j] >= high
    else
        return for j : Fin e. false

define first_table_entry_issue[e : Nat](starts : Real[Fin e], stops : Real[Fin e], held : Bool, declared : Bool, low : Real, high : Real) : D.Option[T.Problem] !{} =
    let count = length(starts)
    if count == 0 then
        return D.None
    else
        let invalid <- invalid_event_rows[e](starts, stops, held)
        let outside <- outside_event_rows[e](starts, stops, held, declared, low, high)
        let indices = for j : Fin e. select(invalid[j] || outside[j], j, count)
        let first = min(indices)
        if first == count then
            return D.None
        else
            if invalid[first] then
                if held then
                    return D.Some(T.InvalidInterval)
                else
                    return D.Some(T.InvalidTime)
            else
                return D.Some(T.OutsideExtent)

define table_extent_issue[e : Nat](extent : T.Extent, starts : Real[Fin e], stops : Real[Fin e], held : Bool) : D.Option[T.Problem] !{} =
    case extent
        T.Undeclared =>
            first_table_entry_issue[e](starts, stops, held, false, 0.0, 0.0)
        T.Declared(low, high) =>
            let start_ok <- Math.finite(low)
            let stop_ok <- Math.finite(high)
            if start_ok && stop_ok && low < high then
                first_table_entry_issue[e](starts, stops, held, true, low, high)
            else
                return D.Some(T.InvalidInterval)

define finite_table_values[n : Nat](values : Real[Fin n]) : Bool !{} =
    return sum(values - values) == 0.0

define checked_table_rows[n : Nat, K : Nat](rows : Real[Fin n, Fin K]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let good <- finite_table_values[nat_mul(n, K)](flatten(rows))
    if good then
        return D.Ok(rows)
    else
        return D.Err(Cv.NonFinite)

define table_rows[C0 : Type, e : Nat, n : Nat, K : Nat](basis : Cv.Basis[K], clock : C.Clock[C0](C.Metric), extent : T.Extent, at : G.Times[C0, n], starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e], held : Bool) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let seconds <- C.seconds_per_unit[C0](clock)
    let positive <- C.finite(seconds)
    if not positive || seconds <= 0.0 then
        return D.Err(Cv.TimeProblem(T.TimeProblem(C.InvalidTime)))
    else
        let issue <- table_extent_issue[e](extent, starts, stops, held)
        case (issue, at)
            (D.Some(reason), _) =>
                return D.Err(Cv.TimeProblem(reason))
            (D.None, G.Times(target, queries)) =>
                let same <- C.same_metric[C0](clock, target)
                let times_ok <- finite_table_values[n](queries)
                let values_ok <- finite_table_values[e](amplitudes)
                if not same then
                    let mismatch <- E.clock_mismatch[C0](clock, target)
                    return D.Err(mismatch)
                else
                    if not times_ok then
                        return D.Err(Cv.TimeProblem(T.InvalidTime))
                    else
                        if values_ok then
                            let rows <- reduce_table[e, n, K](starts, stops, amplitudes, queries, basis, seconds, held)
                            checked_table_rows[n, K](rows)
                        else
                            return D.Err(Cv.NonFinite)

export define encode_table[C0 : Type, e : Nat, n : Nat, K : Nat](basis : Cv.Basis[K], table : EventTable[C0, e], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    case table
        PointRows(clock, extent, times, amplitudes) =>
            table_rows[C0, e, n, K](basis, clock, extent, at, times, times, amplitudes, false)
        HeldRows(clock, extent, starts, stops, amplitudes) =>
            table_rows[C0, e, n, K](basis, clock, extent, at, starts, stops, amplitudes, true)
```

## Tests

The first test places four events at time zero with amplitudes $10^{16}$, $1$, $-10^{16}$ and $2$. In double precision the sum taken in this order is 2, since $10^{16} + 1$ rounds to $10^{16}$, whereas the exact sum is 3 and an order that cancels the two large amplitudes first gives 3. The test thus fails if the reduction reorders the events. With a kernel equal to one on $[0, 1]$, it requires the point encoding to be exactly 2 at the prediction times 0, 0.5 and 1 and zero at $-2$ and 2.5, and the encoding of the same amplitudes held over $[0, 1)$ to be 1 at 0.5, 2 at 1 and zero at the other three times. It also requires the reasons `WrongRun` for prediction times on another run and `InvalidInterval` for held rows whose stops equal their starts.

The second test gives the same two held rows to `encode_table` and to `encode_intervals` in six cases, each with more than one invalid input, and requires both to refuse for the same expected reason. The expected reasons are, in turn, a row outside the extent, an invalid row, a clock mismatch, a prediction time that is not finite, an amplitude that is not finite and an invalid clock. An invalid declared extent appears only as a competing defect in the last case, so the second reason above is never the expected one. The third test checks the column predicate directly: it accepts an empty column and one with entries of magnitude $10^{308}$, and rejects columns that contain $+\infty$, $-\infty$ or an undefined value.

```qvr
family Acquisition : Type
    constructor Acquisition : Acquisition

define clock(run : String, seconds : Real) : C.Clock[Acquisition](C.Metric) !{} =
    let key : C.Run = {session = "s", run = run}
    return C.MetricClock(Acquisition, key, "acquisition", seconds)

define ordered_event_table() : Bool !{} =
    let base <- clock("first", 1.0)
    let target <- clock("second", 1.0)
    let schedule : G.Times[Acquisition, 5] = G.Times(base, [2.5, 1.0, 0.0, -2.0, 0.5])
    let wrong : G.Times[Acquisition, 5] = G.Times(target, [2.5, 1.0, 0.0, -2.0, 0.5])
    let weights = [10000000000000000.0, 1.0, -10000000000000000.0, 2.0]
    let starts = [0.0, 0.0, 0.0, 0.0]
    let stops = [1.0, 1.0, 1.0, 1.0]
    let points : EventTable[Acquisition, 4] = PointRows(base, T.Declared(-1.0, 2.0), starts, weights)
    let held : EventTable[Acquisition, 4] = HeldRows(base, T.Declared(-1.0, 2.0), starts, stops, weights)
    let invalid : EventTable[Acquisition, 4] = HeldRows(base, T.Undeclared, starts, starts, weights)
    let basis : Cv.Basis[1] = {values = value, integrals = integral, low = 0.0, high = 1.0}
    let point_values <- encode_table[Acquisition, 4, 5, 1](basis, points, schedule)
    let held_values <- encode_table[Acquisition, 4, 5, 1](basis, held, schedule)
    let refused_clock <- encode_table[Acquisition, 4, 5, 1](basis, points, wrong)
    let refused_interval <- encode_table[Acquisition, 4, 5, 1](basis, invalid, schedule)
    case (point_values, held_values, refused_clock, refused_interval)
        (D.Ok(p), D.Ok(h), D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun))), D.Err(Cv.TimeProblem(T.InvalidInterval))) =>
            return p[0, 0] == 0.0 && p[1, 0] == 2.0 && p[2, 0] == 2.0 && p[3, 0] == 0.0 && p[4, 0] == 2.0 && h[0, 0] == 0.0 && h[1, 0] == 2.0 && h[2, 0] == 0.0 && h[3, 0] == 0.0 && h[4, 0] == 1.0
        _ =>
            return false
where
    define value(lag : Real) : Real[Fin 1] !{} =
        let domain = [1.0, 1.0, 1.0]
        return [domain[int(floor(2.0 * lag))]]
    define integral(lag : Real) : Real[Fin 1] !{} =
        let domain = [1.0, 1.0, 1.0]
        return [lag * domain[int(floor(2.0 * lag))]]

test "an event table applies bounded responses in event order and checks provenance" [numbers=float64] =
    expect ordered_event_table()

define table_problem(result : D.Result[Cv.Problem, Real[Fin 1, Fin 1]]) : Int !{} =
    case result
        D.Err(Cv.TimeProblem(T.OutsideExtent)) =>
            return 1
        D.Err(Cv.TimeProblem(T.InvalidInterval)) =>
            return 2
        D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun))) =>
            return 3
        D.Err(Cv.TimeProblem(T.InvalidTime)) =>
            return 4
        D.Err(Cv.NonFinite) =>
            return 5
        D.Err(Cv.TimeProblem(T.TimeProblem(C.InvalidTime))) =>
            return 6
        _ =>
            return 0

define same_table_problem(basis : Cv.Basis[1], starts : Real[Fin 2], stops : Real[Fin 2], amplitudes : Real[Fin 2], extent : T.Extent, base : C.Clock[Acquisition](C.Metric), at : G.Times[Acquisition, 1], expected : Int) : Bool !{} =
    let entries = D.Cons(T.Held(starts[0], stops[0], amplitudes[0]), D.Cons(T.Held(starts[1], stops[1], amplitudes[1]), D.Nil))
    let stream : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, extent, entries)
    let table : EventTable[Acquisition, 2] = HeldRows(base, extent, starts, stops, amplitudes)
    let original <- E.encode_intervals[Acquisition, 1, 1](basis, stream, at)
    let dense <- encode_table[Acquisition, 2, 1, 1](basis, table, at)
    let old_problem <- table_problem(original)
    let dense_problem <- table_problem(dense)
    return old_problem == expected && dense_problem == expected

define event_table_refusals() : Bool !{} =
    let base <- clock("first", 1.0)
    let other <- clock("second", 1.0)
    let bad_clock <- clock("first", -1.0)
    let nan <- Math.nan()
    let wrong : G.Times[Acquisition, 1] = G.Times(other, [nan])
    let bad_query : G.Times[Acquisition, 1] = G.Times(base, [nan])
    let normal : G.Times[Acquisition, 1] = G.Times(base, [0.5])
    let basis <- Cv.box(0.0, 1.0)
    case basis
        D.Ok(b) =>
            let outside_first <- same_table_problem(b, [2.0, 0.0], [3.0, 0.0], [1.0, 1.0], T.Declared(-1.0, 1.0), base, wrong, 1)
            let invalid_first <- same_table_problem(b, [0.0, 2.0], [0.0, 3.0], [1.0, 1.0], T.Declared(-1.0, 1.0), base, wrong, 2)
            let clock_first <- same_table_problem(b, [0.0, 0.0], [1.0, 1.0], [nan, 1.0], T.Undeclared, base, wrong, 3)
            let query_first <- same_table_problem(b, [0.0, 0.0], [1.0, 1.0], [nan, 1.0], T.Undeclared, base, bad_query, 4)
            let amplitudes_checked <- same_table_problem(b, [0.0, 0.0], [1.0, 1.0], [nan, 1.0], T.Undeclared, base, normal, 5)
            let source_first <- same_table_problem(b, [2.0, 0.0], [3.0, 0.0], [1.0, 1.0], T.Declared(1.0, -1.0), bad_clock, wrong, 6)
            return outside_first && invalid_first && clock_first && query_first && amplitudes_checked && source_first
        D.Err(_) =>
            return false

test "event tables retain first refusal across competing invalid inputs" [numbers=float64] =
    expect event_table_refusals()

define finite_event_columns() : Bool !{} =
    let infinity <- Math.inf()
    let nan <- Math.nan()
    let empty = for j : Fin 0. 0.0
    let empty_ok <- finite_table_values[0](empty)
    let large_ok <- finite_table_values[4]([1e308, 1e308, -1e308, -0.0])
    let infinite <- finite_table_values[2]([0.0, infinity])
    let minus_infinite <- finite_table_values[2]([-infinity, 0.0])
    let undefined <- finite_table_values[2]([nan, 0.0])
    return empty_ok && large_ok && not infinite && not minus_infinite && not undefined

test "event table validation accepts finite columns and rejects nonfinite entries" [numbers=float64] =
    expect finite_event_columns()

```
