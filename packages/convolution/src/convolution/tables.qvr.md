---
title: "Event tables"
description: "Computes the predictors of a linear response model from events or held values stored as columns, with one ordered window reduction per basis."
---

The events of a recording are often already stored as arrays, and the predictors of [`convolution.encode`](encode.qvr.md) can then be computed from the arrays without first building a [stream](../../../timecourse/src/timecourse.qvr.md) of entries. This module takes the columns directly and computes the predictors with the builtin [`ordered_window_sum`](https://quivers.dev/reference/qvr/axes-and-order-statistics/#ordered-window-reductions), which visits the events in their stored order for each prediction time.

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

The checks of a row and the reduction come from the `Contribution` instance of [`convolution.encode`](encode.qvr.md) for the table's support, `Points` for point rows and `Intervals` for held rows. The following block defines the table type, these checks and `encode_table`.

```qvr
import clocks as C
import clocks.grids as G
import convolution as Cv
import convolution.encode as E
import std.data as D
import std.math as Math
import timecourse as T

export family EventTable[C0 : Type, e : Nat] : Type
    constructor PointRows : C.Clock[C0](C.Metric), T.Extent, Real[Fin e], Real[Fin e] -> EventTable[C0, e]
    constructor HeldRows : C.Clock[C0](C.Metric), T.Extent, Real[Fin e], Real[Fin e], Real[Fin e] -> EventTable[C0, e]

define first_table_entry_issue[e : Nat](module A : E.Contribution, starts : Real[Fin e], stops : Real[Fin e], declared : Bool, low : Real, high : Real) : D.Option[T.Problem] !{} =
    let count = length(starts)
    if count == 0 then
        return D.None
    else
        let invalid <- A.invalid_rows[e](starts, stops)
        let placed <- A.outside_rows[e](starts, stops, low, high)
        let outside = for j : Fin e. declared && placed[j]
        let indices = for j : Fin e. select(invalid[j] || outside[j], int(j), count)
        let first = min(indices)
        if first == count then
            return D.None
        else
            if invalid[first] then
                let reason <- A.invalid_row()
                return D.Some(reason)
            else
                return D.Some(T.OutsideExtent)

define table_extent_issue[e : Nat](module A : E.Contribution, extent : T.Extent, starts : Real[Fin e], stops : Real[Fin e]) : D.Option[T.Problem] !{} =
    case extent
        T.Undeclared =>
            first_table_entry_issue[e](A, starts, stops, false, 0.0, 0.0)
        T.Declared(low, high) =>
            let start_ok <- Math.finite(low)
            let stop_ok <- Math.finite(high)
            if start_ok && stop_ok && low < high then
                first_table_entry_issue[e](A, starts, stops, true, low, high)
            else
                return D.Some(T.InvalidInterval)

define checked_table_rows[n : Nat, K : Nat](rows : Real[Fin n, Fin K]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let good <- Cv.finite_array[nat_mul(n, K)](reindex_axis[Fin nat_mul(n, K)](flatten(rows)))
    if good then
        return D.Ok(rows)
    else
        return D.Err(Cv.NonFinite)

define table_rows[C0 : Type, e : Nat, n : Nat, K : Nat](module A : E.Contribution, basis : Cv.Basis[K], clock : C.Clock[C0](C.Metric), extent : T.Extent, at : G.Times[C0, n], starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let seconds <- C.seconds_per_unit[C0](clock)
    let positive <- C.finite(seconds)
    if not positive || seconds <= 0.0 then
        return D.Err(Cv.TimeProblem(T.TimeProblem(C.InvalidTime)))
    else
        let issue <- table_extent_issue[e](A, extent, starts, stops)
        case (issue, at)
            (D.Some(reason), _) =>
                return D.Err(Cv.TimeProblem(reason))
            (D.None, G.Times(target, queries)) =>
                let same <- C.same_metric[C0](clock, target)
                let times_ok <- Cv.finite_array[n](queries)
                let values_ok <- Cv.finite_array[e](amplitudes)
                if not same then
                    let mismatch <- E.clock_mismatch[C0](clock, target)
                    return D.Err(mismatch)
                else
                    if not times_ok then
                        return D.Err(Cv.TimeProblem(T.InvalidTime))
                    else
                        if values_ok then
                            if length(starts) == 0 || length(queries) == 0 then
                                return D.Ok(for i : Fin n. for k : Fin K. 0.0)
                            else
                                let rows <- A.reduce[e, n, K](starts, stops, amplitudes, queries, basis, seconds)
                                checked_table_rows[n, K](rows)
                        else
                            return D.Err(Cv.NonFinite)

export define encode_table[C0 : Type, e : Nat, n : Nat, K : Nat](basis : Cv.Basis[K], table : EventTable[C0, e], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    case table
        PointRows(clock, extent, times, amplitudes) =>
            table_rows[C0, e, n, K](E.Points, basis, clock, extent, at, times, times, amplitudes)
        HeldRows(clock, extent, starts, stops, amplitudes) =>
            table_rows[C0, e, n, K](E.Intervals, basis, clock, extent, at, starts, stops, amplitudes)
```

## Tests

The first test places four events at time zero with amplitudes $10^{16}$, $1$, $-10^{16}$ and $2$. In double precision the sum taken in this order is 2, since $10^{16} + 1$ rounds to $10^{16}$, whereas the exact sum is 3 and an order that cancels the two large amplitudes first gives 3. The test thus fails if the reduction reorders the events. With a kernel equal to one on $[0, 1]$, it requires the point encoding to be exactly 2 at the prediction times 0, 0.5 and 1 and zero at $-2$ and 2.5, and the encoding of the same amplitudes held over $[0, 1)$ to be 1 at 0.5, 2 at 1 and zero at the other three times. It also requires the reasons `WrongRun` for prediction times on another run and `InvalidInterval` for held rows whose stops equal their starts.

The property that follows it compares the values of the table encoder with those of the stream encoder. On a clock with 0.5 s per unit, for 24 generated pairs of times and amplitudes, it encodes the two events, and two values held for half a unit from the same times, through `encode_stream` and through `encode_table`, with the kernel $1 + \ell$ on $[0, 1]$. It requires the predictors of the two encoders to be equal exactly at three prediction times, for the point rows and for the held rows.

The second property compares `encode_table` with the contribution of a single row. On the same clock, with the kernel $1 + \ell$ on $[0.5, 1.5]$, it encodes five rows as events and as held values at three prediction times. It requires each predictor to equal exactly the fold over the rows, in order and starting from zero, of `add` from the corresponding instance of `Contribution`, which receives the lags in seconds from the row's start and stop. The encoding that `encode_table` computes through `reduce` is thus checked against the rule that `add` states for one entry.

Two of the five rows are generated, in 24 cases, and three are fixed. At the prediction time 0, the first fixed row has a lag at the lower bound and the second a lag at the upper bound, as an event and as a held value, and the third held value spans both bounds. The property also calls `add` of `Points` at each bound and requires $2 \times 1.5 = 3$ at the lower and $3 \times 2.5 = 7.5$ at the upper, so that an event at either bound contributes.

The second test places rows at the edges of the extent $[0, 1)$. An event at $1$ and a value held to $1.5$ are `OutsideExtent`, while an event at $0$ and a value held over $[0, 1)$ are accepted.

The third test gives the same two held rows to `encode_table` and to `encode_stream` through `Intervals` in six cases and requires both to refuse for the same expected reason. The expected reasons are, in turn, a row outside the extent, an invalid row, a clock mismatch, a prediction time that is not finite, an amplitude that is not finite, and an invalid clock. Every case but the fifth has more than one invalid input, so that it also checks which reason comes first. An invalid declared extent appears only as a competing defect in the last case, and so the second reason of the list above is never the expected one.

The fourth test checks the column predicate `finite_array` directly. It accepts an empty column and one with entries of magnitude $10^{308}$, and it rejects columns that contain $+\infty$, $-\infty$, or an undefined value.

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

define same_columns(time : Real[Fin 2], weights : Real[Fin 2]) : Bool !{} =
    let base <- clock("shared", 0.5)
    let queries : G.Times[Acquisition, 3] = G.Times(base, [time[1], time[0], time[0] + 1.0])
    let basis : Cv.Basis[1] = {values = height, integrals = area, low = 0.0, high = 1.0}
    let stops = for j : Fin 2. time[j] + 0.5
    let events = D.Cons(T.Event(time[0], weights[0]), D.Cons(T.Event(time[1], weights[1]), D.Nil))
    let intervals = D.Cons(T.Held(time[0], stops[0], weights[0]), D.Cons(T.Held(time[1], stops[1], weights[1]), D.Nil))
    let x : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, events)
    let y : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, intervals)
    let points : EventTable[Acquisition, 2] = PointRows(base, T.Undeclared, time, weights)
    let held : EventTable[Acquisition, 2] = HeldRows(base, T.Undeclared, time, stops, weights)
    let a <- E.encode_stream[Acquisition, 3, 1](E.Points, basis, x, queries)
    let b <- encode_table[Acquisition, 2, 3, 1](basis, points, queries)
    let c <- E.encode_stream[Acquisition, 3, 1](E.Intervals, basis, y, queries)
    let d <- encode_table[Acquisition, 2, 3, 1](basis, held, queries)
    case (a, b, c, d)
        (D.Ok(p), D.Ok(q), D.Ok(r), D.Ok(s)) =>
            return p[0, 0] == q[0, 0] && p[1, 0] == q[1, 0] && p[2, 0] == q[2, 0] && r[0, 0] == s[0, 0] && r[1, 0] == s[1, 0] && r[2, 0] == s[2, 0]
        _ =>
            return false
where
    define height(lag : Real) : Real[Fin 1] !{} =
        return [1.0 + lag]
    define area(lag : Real) : Real[Fin 1] !{} =
        return [lag + 0.5 * lag * lag]

property "stream and table encodings agree for generated points and intervals" [numbers=float64, cases=24, seed=281, size=3] forall (time : Real[Fin 2], weights : Real[Fin 2]) =
    expect same_columns(time, weights)

# The predictors at one query as the fold of `add` over the rows in order.
define folded[e : Nat](module A : E.Contribution, basis : Cv.Basis[1], starts : Real[Fin e], stops : Real[Fin e], weights : Real[Fin e], query : Real, seconds : Real) : Real !{} =
    let rows = for j : Fin e. int(j)
    let total <- fold(rows, [0.0], total -> j -> A.add[1](basis, (query - starts[j]) * seconds, (query - stops[j]) * seconds, weights[j], total))
    return total[0]

# On a clock of 0.5 s per unit and a basis on [0.5, 1.5], the first two rows
# put a lag at each bound for the query at 0, and the third spans both bounds.
define table_adds(time : Real[Fin 2], weights : Real[Fin 2]) : Bool !{} =
    let base <- clock("shared", 0.5)
    let queries = [0.0, time[0], time[1] + 1.5]
    let at : G.Times[Acquisition, 3] = G.Times(base, queries)
    let basis : Cv.Basis[1] = {values = height, integrals = area, low = 0.5, high = 1.5}
    let amplitudes = [2.0, 3.0, 5.0, weights[0], weights[1]]
    let times = [-1.0, -3.0, -4.0, time[0], time[1]]
    let starts = [-1.0, -4.0, -4.0, time[0], time[1]]
    let stops = [-0.5, -3.0, 0.5, time[0] + 0.5, time[1] + 2.0]
    let points <- encode_table[Acquisition, 5, 3, 1](basis, PointRows(base, T.Undeclared, times, amplitudes), at)
    let held <- encode_table[Acquisition, 5, 3, 1](basis, HeldRows(base, T.Undeclared, starts, stops, amplitudes), at)
    let point_sums <- traverse(queries, q -> folded[5](E.Points, basis, times, times, amplitudes, q, 0.5))
    let held_sums <- traverse(queries, q -> folded[5](E.Intervals, basis, starts, stops, amplitudes, q, 0.5))
    let lower <- E.Points.add[1](basis, 0.5, 0.5, 2.0, [0.0])
    let upper <- E.Points.add[1](basis, 1.5, 1.5, 3.0, [0.0])
    case (points, held)
        (D.Ok(p), D.Ok(h)) =>
            let agree = sum(for i : Fin 3. int(p[i, 0] == point_sums[i] && h[i, 0] == held_sums[i])) == 3
            return agree && lower[0] == 3.0 && upper[0] == 7.5
        _ =>
            return false
where
    define height(lag : Real) : Real[Fin 1] !{} =
        return [1.0 + lag]
    define area(lag : Real) : Real[Fin 1] !{} =
        return [lag + 0.5 * lag * lag]

property "a table encoding is the fold of the contributions of its rows, with lags at both bounds" [numbers=float64, cases=24, seed=283, size=3] forall (time : Real[Fin 2], weights : Real[Fin 2]) =
    expect table_adds(time, weights)

define extent_edges() : Bool !{} =
    let base <- clock("first", 1.0)
    let schedule : G.Times[Acquisition, 1] = G.Times(base, [0.5])
    let basis : Cv.Basis[1] = {values = flat, integrals = ramp, low = 0.0, high = 1.0}
    let at_end : EventTable[Acquisition, 1] = PointRows(base, T.Declared(0.0, 1.0), [1.0], [1.0])
    let at_start : EventTable[Acquisition, 1] = PointRows(base, T.Declared(0.0, 1.0), [0.0], [1.0])
    let held_to_end : EventTable[Acquisition, 1] = HeldRows(base, T.Declared(0.0, 1.0), [0.0], [1.0], [1.0])
    let held_past_end : EventTable[Acquisition, 1] = HeldRows(base, T.Declared(0.0, 1.0), [0.0], [1.5], [1.0])
    let a <- encode_table[Acquisition, 1, 1, 1](basis, at_end, schedule)
    let b <- encode_table[Acquisition, 1, 1, 1](basis, at_start, schedule)
    let c <- encode_table[Acquisition, 1, 1, 1](basis, held_to_end, schedule)
    let d <- encode_table[Acquisition, 1, 1, 1](basis, held_past_end, schedule)
    case (a, b, c, d)
        (D.Err(Cv.TimeProblem(T.OutsideExtent)), D.Ok(_), D.Ok(_), D.Err(Cv.TimeProblem(T.OutsideExtent))) =>
            return true
        _ =>
            return false
where
    define flat(lag : Real) : Real[Fin 1] !{} =
        return [1.0]
    define ramp(lag : Real) : Real[Fin 1] !{} =
        return [max(0.0, min(lag, 1.0))]

test "a point row at the upper bound of its extent and a held row past it are outside" [numbers=float64] =
    expect extent_edges()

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
    let original <- E.encode_stream[Acquisition, 1, 1](E.Intervals, basis, stream, at)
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
    let empty_ok <- Cv.finite_array[0](empty)
    let large_ok <- Cv.finite_array[4]([1e308, 1e308, -1e308, -0.0])
    let infinite <- Cv.finite_array[2]([0.0, infinity])
    let minus_infinite <- Cv.finite_array[2]([-infinity, 0.0])
    let undefined <- Cv.finite_array[2]([nan, 0.0])
    return empty_ok && large_ok && not infinite && not minus_infinite && not undefined

test "event table validation accepts finite columns and rejects nonfinite entries" [numbers=float64] =
    expect finite_event_columns()

```
