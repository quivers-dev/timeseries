---
title: "Event and interval encoding"
description: "Computes the predictors of a linear response model at sample times from impulses, held values, event tables, or history-dependent kernels."
---

This module computes the predictors of a linear response model from timed inputs. Words and fixations fall at irregular times, while the signal is sampled at regular ones, and the predictors are the link between the two. They are computed at the exact event times, without first rounding events to samples, as in the continuous-time approach of [Shain and Schuler (2021)](https://doi.org/10.1016/j.cognition.2021.104735).

Let $h_c$ be the kernels of a [lag basis](../convolution.qvr.md) and $H_c$ their integrals. For events with amplitudes $v_i$ at times $u_i$, and for values $v_i$ held over $[a_i, b_i)$, the predictors at time $t$ are

$$Z_{tc} = \sum_i v_i\, h_c(t - u_i)
\qquad\text{and}\qquad
Z_{tc} = \sum_i v_i\,\big[H_c(t - a_i) - H_c(t - b_i)\big].$$

A response with weights $\beta_c$ on the components is then $\sum_c \beta_c Z_{tc}$. The stream and the prediction times must be on the same clock, and differences of times are converted to seconds before a kernel is evaluated.

Only entries whose lags fall within the bounds of the basis contribute, and for a long recording these are few. The encoder stores the entries in a balanced tree whose branches record the earliest start and the latest end beneath them, and it skips a branch that lies outside the bounds. For entries in order of time, the work at each prediction time is thus proportional to the number of entries that contribute, plus a term that grows with the logarithm of the length of the stream.

## Encoding a stream

```qvr
import clocks as C
import clocks.grids as G
import convolution as Cv
import std.data as D
import std.math as Math
import timecourse as T

export family Predictor[C0 : Type] : Type
    constructor Impulses : T.Stream[Real, C0, T.Point] -> Predictor[C0]
    constructor Spans : T.Stream[Real, C0, T.Interval] -> Predictor[C0]

define sample_at(entries : D.List[T.Timed[Real](T.Point)], kernel : Cv.Kernel, output : Real, total : Real) : Real !{} =
    case entries
        D.Nil =>
            return total
        D.Cons(T.Event(at, value), rest) =>
            let score <- kernel(output - at)
            sample_at(rest, kernel, output, total + value * score)

export define sample_points[n : Nat](entries : D.List[T.Timed[Real](T.Point)], times : Real[Fin n], kernel : Cv.Kernel) : Real[Fin n] !{} =
    let values <- traverse(times, at -> sample_at(entries, kernel, at, 0.0))
    return values

define finite_values[n : Nat](values : Real[Fin n]) : Bool !{} =
    let bound <- Math.inf()
    fold(values, true, valid -> value -> valid && -bound < value && value < bound)

define finite_entries[s : T.Support](entries : D.List[T.Timed[Real](s)]) : Bool !{} =
    case entries
        D.Nil =>
            return true
        D.Cons(entry, rest) =>
            let bounds <- support_bounds[s](entry)
            let valid <- Math.finite(bounds.value)
            if valid then
                finite_entries[s](rest)
            else
                return false

define finite_row[K : Nat](ok : Bool, row : Real[Fin K]) : Bool !{} =
    let finite <- finite_values[K](row)
    return ok && finite

define checked_rows[n : Nat, K : Nat](rows : Real[Fin n, Fin K]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let valid <- fold(rows, true, ok -> row -> finite_row(ok, row))
    if valid then
        return D.Ok(rows)
    else
        return D.Err(Cv.NonFinite)

family SupportTree : Type
    constructor EmptySupport : SupportTree
    constructor SupportEntry : Real * Real * Real -> SupportTree
    constructor SupportBranch : Real * Real * SupportTree * SupportTree -> SupportTree

family SupportSplit[s : T.Support] : Type = {earliest : Real, latest : Real, tree : SupportTree, rest : D.List[T.Timed[Real](s)]}

record SupportBounds {start : Real, stop : Real, value : Real}

define support_bounds[s : T.Support](entry : T.Timed[Real](s)) : SupportBounds !{} =
    case entry
        T.Event(time, value) =>
            return {start = time, stop = time, value = value}
        T.Held(start, stop, value) =>
            return {start = start, stop = stop, value = value}
        T.Sample(time, value) =>
            return {start = time, stop = time, value = value}

define build_support[s : T.Support](entries : D.List[T.Timed[Real](s)], count : Int) : SupportSplit[s] !{} =
    if count > 1 then
        let middle = int(floor(real(count) / 2.0))
        let first <- build_support[s](entries, middle)
        let second <- build_support[s](first.rest, count - middle)
        let earliest = min(first.earliest, second.earliest)
        let latest = max(first.latest, second.latest)
        return {earliest = earliest, latest = latest, tree = SupportBranch(earliest, latest, first.tree, second.tree), rest = second.rest}
    else
        case entries
            D.Nil =>
                return {earliest = 0.0, latest = 0.0, tree = EmptySupport, rest = D.Nil}
            D.Cons(entry, rest) =>
                let bounds <- support_bounds[s](entry)
                return {earliest = bounds.start, latest = bounds.stop, tree = SupportEntry(bounds.start, bounds.stop, bounds.value), rest = rest}

define support_tree[s : T.Support](entries : D.List[T.Timed[Real](s)]) : SupportTree !{} =
    let count <- D.length[T.Timed[Real](s)](entries)
    let built <- build_support[s](entries, count)
    return built.tree

define window_row[K : Nat](basis : Cv.Basis[K], tree : SupportTree, at : Real, seconds : Real, total : Real[Fin K], add : Real * Real * Real * Real[Fin K] -> Real[Fin K] !{}) : Real[Fin K] !{} =
    case tree
        EmptySupport =>
            return total
        SupportEntry(start, stop, value) =>
            add((at - start) * seconds, (at - stop) * seconds, value, total)
        SupportBranch(earliest, latest, first, second) =>
            if (at - earliest) * seconds < basis.low || (at - latest) * seconds > basis.high then
                return total
            else
                let before <- window_row[K](basis, first, at, seconds, total, add)
                window_row[K](basis, second, at, seconds, before, add)

# Why two clocks that are not interchangeable differ.
define clock_mismatch[C0 : Type](a : C.Clock[C0](C.Metric), b : C.Clock[C0](C.Metric)) : Cv.Problem !{} =
    let run <- C.same_run[C0, C0, C.Metric, C.Metric](a, b)
    if run then
        return Cv.TimeProblem(T.TimeProblem(C.UnitMismatch))
    else
        return Cv.TimeProblem(T.TimeProblem(C.WrongRun))

export define encode_points[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], x : T.Stream[Real, C0, T.Point], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- T.validate[Real, C0, T.Point](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(T.Stream(clock, _, entries)), G.Times(target, times)) =>
            let same <- C.same_metric[C0](clock, target)
            let times_ok <- finite_values[n](times)
            let values_ok <- finite_entries[T.Point](entries)
            if not same then
                let mismatch <- clock_mismatch[C0](clock, target)
                return D.Err(mismatch)
            else
                if not times_ok then
                    return D.Err(Cv.TimeProblem(T.InvalidTime))
                else
                    if values_ok then
                        let seconds <- C.seconds_per_unit[C0](clock)
                        let tree <- support_tree[T.Point](entries)
                        let zero = for k : Fin K. 0.0
                        let rows <- traverse(times, time -> point_row(basis, tree, time, seconds, zero))
                        checked_rows[n, K](rows)
                    else
                        return D.Err(Cv.NonFinite)

define point_row[K : Nat](basis : Cv.Basis[K], tree : SupportTree, at : Real, seconds : Real, initial : Real[Fin K]) : Real[Fin K] !{} =
    window_row[K](basis, tree, at, seconds, initial, add)
where
    define add(lag : Real, unused : Real, value : Real, total : Real[Fin K]) : Real[Fin K] !{} =
        if lag >= basis.low && lag <= basis.high then
            let response <- basis.values(lag)
            return total + value * response
        else
            return total

define interval_row[K : Nat](basis : Cv.Basis[K], tree : SupportTree, at : Real, seconds : Real, initial : Real[Fin K]) : Real[Fin K] !{} =
    window_row[K](basis, tree, at, seconds, initial, add)
where
    define add(upper : Real, lower : Real, value : Real, total : Real[Fin K]) : Real[Fin K] !{} =
        if upper > basis.low && lower < basis.high then
            let end <- basis.integrals(min(upper, basis.high))
            let begin <- basis.integrals(max(lower, basis.low))
            return total + value * (end - begin)
        else
            return total

export define encode_intervals[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], x : T.Stream[Real, C0, T.Interval], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- T.validate[Real, C0, T.Interval](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(T.Stream(clock, _, entries)), G.Times(target, times)) =>
            let same <- C.same_metric[C0](clock, target)
            let times_ok <- finite_values[n](times)
            let values_ok <- finite_entries[T.Interval](entries)
            if not same then
                let mismatch <- clock_mismatch[C0](clock, target)
                return D.Err(mismatch)
            else
                if not times_ok then
                    return D.Err(Cv.TimeProblem(T.InvalidTime))
                else
                    if values_ok then
                        let seconds <- C.seconds_per_unit[C0](clock)
                        let tree <- support_tree[T.Interval](entries)
                        let zero = for k : Fin K. 0.0
                        let rows <- traverse(times, time -> interval_row(basis, tree, time, seconds, zero))
                        checked_rows[n, K](rows)
                    else
                        return D.Err(Cv.NonFinite)

export define encode[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], x : Predictor[C0], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    case x
        Impulses(points) =>
            encode_points[C0, n, K](basis, points, at)
        Spans(intervals) =>
            encode_intervals[C0, n, K](basis, intervals, at)
```

## Event tables

When events are already stored as arrays, converting them to a list of entries is unnecessary. `EventTable` holds them as columns, with times and amplitudes for events and with starts, stops, and amplitudes for held values. `encode_table` computes the same predictors as `encode`, performs the same checks, and reports the same problem when an input has several.

```qvr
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
                    let mismatch <- clock_mismatch[C0](clock, target)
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

## Design arrays

A model usually has several inputs, such as word length, frequency, and surprisal. `design` encodes a list of $p$ inputs with one basis and returns an array $Z_{tjc}$ over prediction times, inputs, and components. Events and held values may be mixed in the list.

```qvr
define design_columns[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], xs : D.List[Predictor[C0]], at : G.Times[C0, n]) : D.Result[Cv.Problem, D.List[Real[Fin n, Fin K]]] !{} =
    case xs
        D.Nil =>
            return D.Ok(D.Nil)
        D.Cons(x, rest) =>
            let column <- encode[C0, n, K](basis, x, at)
            case column
                D.Err(issue) =>
                    return D.Err(issue)
                D.Ok(entries) =>
                    let tail <- design_columns[C0, n, K](basis, rest, at)
                    case tail
                        D.Err(issue) =>
                            return D.Err(issue)
                        D.Ok(columns) =>
                            return D.Ok(D.Cons(entries, columns))

define column_at[n : Nat, K : Nat](columns : D.List[Real[Fin n, Fin K]], position : Int) : Real[Fin n, Fin K] !{} =
    case columns
        D.Nil =>
            return for t : Fin n. for k : Fin K. 0.0
        D.Cons(column, tail) =>
            if position == 0 then
                return column
            else
                column_at[n, K](tail, position - 1)

export define design[C0 : Type, n : Nat, p : Nat, K : Nat](basis : Cv.Basis[K], xs : D.List[Predictor[C0]], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin p, Fin K]] !{} =
    let indices = for j : Fin p. j
    let count <- D.length[Predictor[C0]](xs)
    if count == length(indices) then
        let rendered <- design_columns[C0, n, K](basis, xs, at)
        case rendered
            D.Err(issue) =>
                return D.Err(issue)
            D.Ok(columns) =>
                let predictors <- traverse(indices, j -> column_at(columns, j))
                let output = for t : Fin n. for j : Fin p. for k : Fin K. predictors[j, t, k]
                return D.Ok(output)
    else
        return D.Err(Cv.InvalidParameters)
```

## History-dependent kernels

In the models above, each event contributes independently of the others. `history_points` removes this restriction. For an event $e_i$ at $t_i$, let $\mathcal{H}_i = \{e_j : t_j < t_i\}$ be the events strictly before it. The prediction is

$$Z_{tc} = \sum_{i\,:\,t_i \leq t} g_c(e_i,\ \mathcal{H}_i,\ t - t_i),$$

where the function $g_c$ is supplied by the caller and returns the whole contribution of an event. The earlier model is the special case $g_c(e_i, \mathcal{H}_i, \ell) = v_i h_c(\ell)$. With access to $\mathcal{H}_i$, the response to a word can also depend on how many words preceded it or how recently they came.

Events at the same time have the same history and do not appear in each other's. The history lists the most recent event first when the stream is in order of time. The lag is in seconds, but the times of the events in the history are in the units of the clock, and `seconds_per_unit` converts differences between them.

```qvr
export family History[P : Type] : Type = {event : T.Timed[P](T.Point), earlier : D.List[T.Timed[P](T.Point)], lag : Real, seconds_per_unit : Real}

family EventHistory[P : Type] : Type = {event : T.Timed[P](T.Point), earlier : D.List[T.Timed[P](T.Point)]}

define strictly_earlier[P : Type](entries : D.List[T.Timed[P](T.Point)], cutoff : Real, previous : D.List[T.Timed[P](T.Point)]) : D.List[T.Timed[P](T.Point)] !{} =
    case entries
        D.Nil =>
            return previous
        D.Cons(T.Event(time, value), rest) =>
            if time < cutoff then
                strictly_earlier[P](rest, cutoff, D.Cons(T.Event(time, value), previous))
            else
                strictly_earlier[P](rest, cutoff, previous)

define histories[P : Type](entries : D.List[T.Timed[P](T.Point)], whole : D.List[T.Timed[P](T.Point)]) : D.List[EventHistory[P]] !{} =
    case entries
        D.Nil =>
            return D.Nil
        D.Cons(T.Event(time, value), rest) =>
            let previous <- strictly_earlier[P](whole, time, D.Nil)
            let tail <- histories[P](rest, whole)
            let entry : EventHistory[P] = {event = T.Event(time, value), earlier = previous}
            return D.Cons(entry, tail)

define ordered_events[P : Type](entries : D.List[T.Timed[P](T.Point)], previous : Real) : Bool !{} =
    case entries
        D.Nil =>
            return true
        D.Cons(T.Event(time, _), rest) =>
            if time >= previous then
                ordered_events[P](rest, time)
            else
                return false

define shared_histories[P : Type](entries : D.List[T.Timed[P](T.Point)], previous : Real, coincident : D.List[T.Timed[P](T.Point)], earlier : D.List[T.Timed[P](T.Point)]) : D.List[EventHistory[P]] !{} =
    case entries
        D.Nil =>
            return D.Nil
        D.Cons(T.Event(time, value), rest) =>
            let event : T.Timed[P](T.Point) = T.Event(time, value)
            if time == previous then
                let tail <- shared_histories[P](rest, time, D.Cons(event, coincident), earlier)
                let entry : EventHistory[P] = {event = event, earlier = earlier}
                return D.Cons(entry, tail)
            else
                let past <- D.append[T.Timed[P](T.Point)](coincident, earlier)
                let tail <- shared_histories[P](rest, time, D.Cons(event, D.Nil), past)
                let entry : EventHistory[P] = {event = event, earlier = past}
                return D.Cons(entry, tail)

define event_histories[P : Type](entries : D.List[T.Timed[P](T.Point)], ordered : Bool, start : Real) : D.List[EventHistory[P]] !{} =
    if ordered then
        shared_histories[P](entries, start, D.Nil, D.Nil)
    else
        histories[P](entries, entries)

define history_row[P : Type, K : Nat](entries : D.List[EventHistory[P]], response : History[P] -> Real[Fin K] !{}, at : Real, seconds : Real, ordered : Bool, total : Real[Fin K]) : Real[Fin K] !{} =
    case entries
        D.Nil =>
            return total
        D.Cons(entry, rest) =>
            case entry.event
                T.Event(time, _) =>
                    if time <= at then
                        let input : History[P] = {event = entry.event, earlier = entry.earlier, lag = (at - time) * seconds, seconds_per_unit = seconds}
                        let contribution <- response(input)
                        history_row[P, K](rest, response, at, seconds, ordered, total + contribution)
                    else
                        if ordered then
                            return total
                        else
                            history_row[P, K](rest, response, at, seconds, ordered, total)

export define history_points[P : Type, C0 : Type, n : Nat, K : Nat](x : T.Stream[P, C0, T.Point], at : G.Times[C0, n], response : History[P] -> Real[Fin K] !{}) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- T.validate[P, C0, T.Point](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(T.Stream(clock, _, entries)), G.Times(target, times)) =>
            let same <- C.same_metric[C0](clock, target)
            let times_ok <- finite_values[n](times)
            if not same then
                let mismatch <- clock_mismatch[C0](clock, target)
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
                    let rows <- traverse(times, time -> history_row(contextual, response, time, seconds, ordered, zero))
                    checked_rows[n, K](rows)
```

## Tests

The first test uses a triangle that peaks at 0.5 s and ends at 1 s. An event of amplitude 2 at 1 s gives a prediction of 2 at 1.5 s. A value of 2 held from 1 s to 2 s gives 0.5 at 1.5 s, 1 at 2 s, and 0 at 3 s. The last test checks that a kernel that ignores its history gives the same predictors as `encode_points`, and that the history of an event excludes events at the same time.

```qvr
family Acquisition : Type
    constructor Acquisition : Acquisition

define clock(run : String, seconds : Real) : C.Clock[Acquisition](C.Metric) !{} =
    let key : C.Run = {session = "s", run = run}
    return C.MetricClock(Acquisition, key, "acquisition", seconds)

define point_and_span() : Bool !{} =
    let base <- clock("first", 0.001)
    let events : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(1000.0, 2.0), D.Nil)
    let loads : D.List[T.Timed[Real](T.Interval)] = D.Cons(T.Held(5000.0, 6000.0, 4.0), D.Cons(T.Held(-5000.0, -4000.0, 7.0), D.Cons(T.Held(1000.0, 2000.0, 2.0), D.Nil)))
    let impulse : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, events)
    let span : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, loads)
    let grid : G.Times[Acquisition, 3] = G.Times(base, [500.0, 1500.0, 2250.0])
    let held_grid : G.Times[Acquisition, 3] = G.Times(base, [1500.0, 2000.0, 3000.0])
    let pulse <- Cv.triangle(0.5, 1.0)
    let box <- Cv.box(0.0, 1.0)
    case (pulse, box)
        (D.Ok(t), D.Ok(b)) =>
            let point_values <- encode_points[Acquisition, 3, 1](t, impulse, grid)
            let box_values <- encode_intervals[Acquisition, 3, 1](b, span, grid)
            let held_values <- encode_intervals[Acquisition, 3, 1](t, span, held_grid)
            case (point_values, box_values, held_values)
                (D.Ok(z), D.Ok(h), D.Ok(w)) =>
                    return z[0, 0] == 0.0 && z[1, 0] == 2.0 && z[2, 0] == 0.0 && h[0, 0] == 0.0 && h[1, 0] == 1.0 && h[2, 0] == 1.5 && w[0, 0] == 0.5 && w[1, 0] == 1.0 && w[2, 0] == 0.0
                _ =>
                    return false
        _ =>
            return false

define direct_design() : Bool !{} =
    let base <- clock("first", 1.0)
    let other <- clock("second", 1.0)
    let events : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(0.0, 1.0), D.Cons(T.Event(1.0, 1.0), D.Nil))
    let stream : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, events)
    let predictors : D.List[Predictor[Acquisition]] = D.Cons(Impulses(stream), D.Nil)
    let schedule : G.Times[Acquisition, 3] = G.Times(base, [0.0, 1.0, 2.0])
    let wrong : G.Times[Acquisition, 3] = G.Times(other, [0.0, 1.0, 2.0])
    let taps <- Cv.fir[2](0.0, 1.0)
    case taps
        D.Ok(b) =>
            let calculated <- design[Acquisition, 3, 1, 2](b, predictors, schedule)
            let refused <- encode_points[Acquisition, 3, 2](b, stream, wrong)
            case (calculated, refused)
                (D.Ok(z), D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun)))) =>
                    let predicted = for i : Fin 3. z[i, 0, 0] + 2.0 * z[i, 0, 1]
                    return predicted[0] == 1.0 && predicted[1] == 3.0 && predicted[2] == 2.0
                _ =>
                    return false
        D.Err(_) =>
            return false

test "impulse and held inputs use kernel values and differences of integrals" [numbers=float64] =
    expect point_and_span()

test "FIR design superposes two events and refuses another run" [numbers=float64] =
    expect direct_design()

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
    let rows : EventTable[Acquisition, 1] = PointRows(base, T.Undeclared, [0.0], [1.0])
    let at : G.Times[Acquisition, 1] = G.Times(milliseconds, [500.0])
    let basis <- Cv.box(0.0, 1.0)
    case basis
        D.Ok(b) =>
            let a <- encode_points[Acquisition, 1, 1](b, points, at)
            let c <- encode_intervals[Acquisition, 1, 1](b, spans, at)
            let d <- encode_table[Acquisition, 1, 1, 1](b, rows, at)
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

test "each encoder distinguishes a mismatch of units from another run" [numbers=float64] =
    expect refuses_other_units()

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
    let original <- encode_intervals[Acquisition, 1, 1](basis, stream, at)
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

define stationary_reduction(basis : Cv.Basis[1], stream : T.Stream[Real, Acquisition, T.Point], at : G.Times[Acquisition, 3]) : Bool !{} =
    let stationary <- encode_points[Acquisition, 3, 1](basis, stream, at)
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
            let stationary <- encode_points[Acquisition, 3, 1](fixed, real_stream, at)
            case stationary
                D.Ok(z) =>
                    return reduced && z[0, 0] == 2.0 && z[1, 0] == 10.0 && z[2, 0] == 8.0 && values[0, 0] == 2.0 && values[1, 0] == 18.0 && values[2, 0] == 16.0 && others[0, 0] == 2.0 && others[1, 0] == 18.0 && others[2, 0] == 16.0
                D.Err(_) =>
                    return false
        _ =>
            return false

test "a fixed history kernel reduces exactly and marked history ignores coincident and future events" [numbers=float64] =
    expect history_examples()
```

## References

- Shain, C., & Schuler, W. (2021). Continuous-time deconvolutional regression for psycholinguistic modeling. *Cognition*, 215, 104735. [doi:10.1016/j.cognition.2021.104735](https://doi.org/10.1016/j.cognition.2021.104735)
