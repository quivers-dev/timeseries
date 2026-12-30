---
title: "Event and interval encoding"
description: "Computes the predictors of a linear response model at sample times from streams of impulses or held values, one input or several at once."
---

Words and fixations fall at irregular times, while a recorded signal is sampled at regular ones. A model of the signal thus needs the contribution of each event at each sample. This module computes that contribution as the predictors of a linear response model. It evaluates the kernels at the exact lag between a sample and an event, without first rounding the events to samples, which is the continuous-time approach of [Shain and Schuler (2021)](https://doi.org/10.1016/j.cognition.2021.104735).

Let $h_c$ be the kernels of a [lag basis](../convolution.qvr.md) and $H_c$ their integrals. For events with amplitudes $v_i$ at times $u_i$, and for values $v_i$ held over $[a_i, b_i)$, the predictors at time $t$ are

$$Z_{tc} = \sum_i v_i\, h_c(t - u_i)
\qquad\text{and}\qquad
Z_{tc} = \sum_i v_i\,\big[H_c(t - a_i) - H_c(t - b_i)\big].$$

A response with weights $\beta_c$ on the components is then $\sum_c \beta_c Z_{tc}$. Times are in the units of a clock from [`clocks`](../../../clocks/README.md), and each difference of times is multiplied by the clock's number of seconds per unit before a kernel is evaluated.

A stream may have any number of entries, since its list of entries has no length in its type. We thus take up to 64 entries at a time and collect their starts, stops, and amplitudes in three columns, over which the builtin `ordered_window_sum` visits the entries in the lag window of each prediction time. Each later batch starts every row from the sum so far, and so the entries are added in the order of the stream whatever the size of a batch.

A final batch with fewer than 64 entries repeats the last pair of times with amplitude zero. An empty stream gives a row of zeros at each prediction time.

The same predictors can be computed from events stored as columns with [`convolution.tables`](tables.qvr.md), and [`convolution.history`](history.qvr.md) lets the contribution of an event depend on the events before it. `clock_mismatch` and `checked_rows` are exported for those modules, which check their inputs in the same way and share the finiteness test `finite_array` of the [root module](../convolution.qvr.md).

## Encoding a stream

What an entry contributes depends only on the support of its stream, and `Contribution` is the signature of that contribution. Its type `Input` is the type of the streams. `checked` validates a stream and returns its clock with its entries as `Entry` records of a start, a stop, and a value, in which an event has its time as both start and stop. `add` adds one entry to a row of predictors, given the lags in seconds from the entry's start and stop to the prediction time.

The remaining members take columns of starts, stops, and amplitudes. `reduce` computes the predictors from such columns with `ordered_window_sum`, and `accumulate` does the same from rows that already hold the sum of earlier columns, which is how `encode_stream` continues from one batch to the next. `invalid_rows` marks the rows whose times are invalid, `outside_rows` marks the rows that fall outside an extent, and `invalid_row` is the problem that an invalid row reports. [`convolution.tables`](tables.qvr.md) applies `reduce` and these three checks to its columns.

`Points` and `Intervals` are the two instances. `encode_stream` takes an instance, a basis with $K$ components, a stream of that instance's `Input`, and $n$ prediction times of type `Times` from [`clocks.grids`](../../../clocks/src/clocks/grids.qvr.md), and it returns the $n \times K$ array $Z$.

Through `Points`, an event contributes at a prediction time when its lag $\ell$ satisfies $\ell_{\min} \leq \ell \leq \ell_{\max}$. Through `Intervals`, a held value contributes when $t - a_i > \ell_{\min}$ and $t - b_i < \ell_{\max}$, and the two integrals are then evaluated at $\min(t - a_i, \ell_{\max})$ and $\max(t - b_i, \ell_{\min})$. This clamping equals the displayed difference whenever the integrals are constant outside the bounds, as they are for a basis whose kernels vanish there. `add` states the two rules for a single entry, and `ordered_window_sum` applies them to the columns that `reduce` and `accumulate` pass to it.

The type `Predictor` wraps either kind of stream, with constructors `Impulses` and `Spans`, so that a list can hold both, and `encode` passes each to `encode_stream` with its instance. The stream and the prediction times share the clock type `C0`, which the type checker establishes. Whether the two clocks belong to the same run and have the same unit is a property of their values, and `encode_stream` checks it when it is called.

`encode_stream` returns the first of the following errors that applies.

1. The stream does not pass `validate` from `timecourse`, which `checked` applies. The error is `TimeProblem` applied to the reason that `validate` gives.
2. The two clocks differ. `clock_mismatch` returns `UnitMismatch` from `clocks` when they belong to the same run and differ in their seconds per unit, and `WrongRun` otherwise, in both cases inside `TimeProblem`.
3. A prediction time is not finite (`InvalidTime` from `timecourse`).
4. An amplitude is not finite (`NonFinite`).
5. A predictor is not finite (`NonFinite`), which `checked_rows` tests after the sums are computed.

`sample_points` is a simpler function for a single kernel. It sums $v_i\,h(t - u_i)$ over every entry of a list at each of $n$ times, without a clock, a conversion to seconds, bounds, or any check. The caller is thus responsible for passing times and a kernel in the same unit.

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

export record Entry {start : Real, stop : Real, value : Real}

export family Entries[C0 : Type] : Type = {clock : C.Clock[C0](C.Metric), entries : D.List[Entry]}

export signature Contribution
    family Input[C0 : Type] : Type
    define checked[C0 : Type](x : Input[C0]) : D.Result[T.Problem, Entries[C0]] !{}
    define add[K : Nat](basis : Cv.Basis[K], upper : Real, lower : Real, value : Real, total : Real[Fin K]) : Real[Fin K] !{}
    define reduce[e : Nat, n : Nat, K : Nat](starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e], queries : Real[Fin n], basis : Cv.Basis[K], seconds : Real) : Real[Fin n, Fin K] !{}
    define accumulate[e : Nat, n : Nat, K : Nat](starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e], queries : Real[Fin n], basis : Cv.Basis[K], seconds : Real, rows : Real[Fin n, Fin K]) : Real[Fin n, Fin K] !{}
    define invalid_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e]) : Bool[Fin e] !{}
    define outside_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e], low : Real, high : Real) : Bool[Fin e] !{}
    define invalid_row() : T.Problem !{}

define sample_at(entries : D.List[T.Timed[Real](T.Point)], kernel : Cv.Kernel, output : Real) : Real !{} =
    D.fold_left[T.Timed[Real](T.Point), Real](add, 0.0, entries)
where
    define add(total : Real, entry : T.Timed[Real](T.Point)) : Real !{} =
        case entry
            T.Event(at, value) =>
                let score <- kernel(output - at)
                return total + value * score

export define sample_points[n : Nat](entries : D.List[T.Timed[Real](T.Point)], times : Real[Fin n], kernel : Cv.Kernel) : Real[Fin n] !{} =
    let values <- traverse(times, at -> sample_at(entries, kernel, at))
    return values

define finite_value(entry : Entry) : Bool !{} =
    Math.finite(entry.value)

define finite_row[K : Nat](ok : Bool, row : Real[Fin K]) : Bool !{} =
    let finite <- Cv.finite_array[K](row)
    return ok && finite

export define checked_rows[n : Nat, K : Nat](rows : Real[Fin n, Fin K]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let valid <- fold(rows, true, ok -> row -> finite_row(ok, row))
    if valid then
        return D.Ok(rows)
    else
        return D.Err(Cv.NonFinite)

define entry_of[s : T.Support](entry : T.Timed[Real](s)) : Entry !{} =
    case entry
        T.Event(time, value) =>
            return {start = time, stop = time, value = value}
        T.Held(start, stop, value) =>
            return {start = start, stop = stop, value = value}
        T.Sample(time, value) =>
            return {start = time, stop = time, value = value}

define checked_entries[C0 : Type, s : T.Support](x : T.Stream[Real, C0, s]) : D.Result[T.Problem, Entries[C0]] !{} =
    let checked <- T.validate[Real, C0, s](x)
    case checked
        D.Err(issue) =>
            return D.Err(issue)
        D.Ok(T.Stream(clock, _, entries)) =>
            let bounded <- D.List.map[T.Timed[Real](s), Entry](bound, entries)
            return D.Ok({clock = clock, entries = bounded})
where
    define bound(entry : T.Timed[Real](s)) : Entry !{} =
        entry_of[s](entry)

export module Points : Contribution
    export family Input[C0 : Type] : Type = T.Stream[Real, C0, T.Point]

    export define checked[C0 : Type](x : Input[C0]) : D.Result[T.Problem, Entries[C0]] !{} =
        checked_entries[C0, T.Point](x)

    export define add[K : Nat](basis : Cv.Basis[K], upper : Real, lower : Real, value : Real, total : Real[Fin K]) : Real[Fin K] !{} =
        if upper >= basis.low && upper <= basis.high then
            let response <- basis.values(upper)
            return total + value * response
        else
            return total

    export define reduce[e : Nat, n : Nat, K : Nat](starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e], queries : Real[Fin n], basis : Cv.Basis[K], seconds : Real) : Real[Fin n, Fin K] !{} =
        let zero = for k : Fin K. 0.0
        return ordered_window_sum(starts, stops, amplitudes, queries, seconds, basis.low, basis.high, false, zero, basis.values)

    export define accumulate[e : Nat, n : Nat, K : Nat](starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e], queries : Real[Fin n], basis : Cv.Basis[K], seconds : Real, rows : Real[Fin n, Fin K]) : Real[Fin n, Fin K] !{} =
        return ordered_window_sum(starts, stops, amplitudes, queries, seconds, basis.low, basis.high, false, rows, basis.values)

    export define invalid_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e]) : Bool[Fin e] !{} =
        return for j : Fin e. starts[j] - starts[j] != 0.0

    export define outside_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e], low : Real, high : Real) : Bool[Fin e] !{} =
        return for j : Fin e. starts[j] < low || starts[j] >= high

    export define invalid_row() : T.Problem !{} =
        return T.InvalidTime

export module Intervals : Contribution
    export family Input[C0 : Type] : Type = T.Stream[Real, C0, T.Interval]

    export define checked[C0 : Type](x : Input[C0]) : D.Result[T.Problem, Entries[C0]] !{} =
        checked_entries[C0, T.Interval](x)

    export define add[K : Nat](basis : Cv.Basis[K], upper : Real, lower : Real, value : Real, total : Real[Fin K]) : Real[Fin K] !{} =
        if upper > basis.low && lower < basis.high then
            let end <- basis.integrals(min(upper, basis.high))
            let begin <- basis.integrals(max(lower, basis.low))
            return total + value * (end - begin)
        else
            return total

    export define reduce[e : Nat, n : Nat, K : Nat](starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e], queries : Real[Fin n], basis : Cv.Basis[K], seconds : Real) : Real[Fin n, Fin K] !{} =
        let zero = for k : Fin K. 0.0
        return ordered_window_sum(starts, stops, amplitudes, queries, seconds, basis.low, basis.high, true, zero, basis.integrals)

    export define accumulate[e : Nat, n : Nat, K : Nat](starts : Real[Fin e], stops : Real[Fin e], amplitudes : Real[Fin e], queries : Real[Fin n], basis : Cv.Basis[K], seconds : Real, rows : Real[Fin n, Fin K]) : Real[Fin n, Fin K] !{} =
        return ordered_window_sum(starts, stops, amplitudes, queries, seconds, basis.low, basis.high, true, rows, basis.integrals)

    export define invalid_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e]) : Bool[Fin e] !{} =
        return for j : Fin e. starts[j] - starts[j] != 0.0 || stops[j] - stops[j] != 0.0 || starts[j] >= stops[j]

    export define outside_rows[e : Nat](starts : Real[Fin e], stops : Real[Fin e], low : Real, high : Real) : Bool[Fin e] !{} =
        return for j : Fin e. starts[j] < low || stops[j] > high

    export define invalid_row() : T.Problem !{} =
        return T.InvalidInterval

family Batch : Type = {rest : D.List[Entry], start : Real[Fin 64], stop : Real[Fin 64], value : Real[Fin 64]}

define batch(entries : D.List[Entry], first : Entry) : Batch !{} =
    let start = for i : Fin 64. first.start
    let stop = for i : Fin 64. first.stop
    let zero = for i : Fin 64. 0.0
    let init : Batch = {rest = entries, start = start, stop = stop, value = zero}
    let indices = for i : Fin 64. int(i)
    fold(indices, init, b -> i -> place(b, i))
where
    define place(b : Batch, i : Int) : Batch !{} =
        case b.rest
            D.Nil =>
                return b
            D.Cons(x, rest) =>
                let starts = for j : Fin 64. select(int(j) >= i, x.start, b.start[j])
                let stops = for j : Fin 64. select(int(j) >= i, x.stop, b.stop[j])
                let values = for j : Fin 64. select(int(j) == i, x.value, b.value[j])
                return {rest = rest, start = starts, stop = stops, value = values}

define batches[n : Nat, K : Nat](module A : Contribution, entries : D.List[Entry], times : Real[Fin n], basis : Cv.Basis[K], seconds : Real, rows : Real[Fin n, Fin K]) : Real[Fin n, Fin K] !{} =
    case entries
        D.Nil =>
            return rows
        D.Cons(first, _) =>
            let b <- batch(entries, first)
            let next <- A.accumulate[64, n, K](b.start, b.stop, b.value, times, basis, seconds, rows)
            batches[n, K](A, b.rest, times, basis, seconds, next)

# Why two clocks that are not interchangeable differ.
export define clock_mismatch[C0 : Type](a : C.Clock[C0](C.Metric), b : C.Clock[C0](C.Metric)) : Cv.Problem !{} =
    let run <- C.same_run[C0, C0, C.Metric, C.Metric](a, b)
    if run then
        return Cv.TimeProblem(T.TimeProblem(C.UnitMismatch))
    else
        return Cv.TimeProblem(T.TimeProblem(C.WrongRun))

export define encode_stream[C0 : Type, n : Nat, K : Nat](module A : Contribution, basis : Cv.Basis[K], x : A.Input[C0], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- A.checked[C0](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(stream), G.Times(target, times)) =>
            let same <- C.same_metric[C0](stream.clock, target)
            let times_ok <- Cv.finite_array[n](times)
            let values_ok <- D.all[Entry](finite_value, stream.entries)
            if not same then
                let mismatch <- clock_mismatch[C0](stream.clock, target)
                return D.Err(mismatch)
            else
                if not times_ok then
                    return D.Err(Cv.TimeProblem(T.InvalidTime))
                else
                    if values_ok then
                        let seconds <- C.seconds_per_unit[C0](stream.clock)
                        let zero = for t : Fin n. for k : Fin K. 0.0
                        let rows <- batches[n, K](A, stream.entries, times, basis, seconds, zero)
                        checked_rows[n, K](rows)
                    else
                        return D.Err(Cv.NonFinite)
export define encode[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], x : Predictor[C0], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    case x
        Impulses(points) =>
            encode_stream[C0, n, K](Points, basis, points, at)
        Spans(intervals) =>
            encode_stream[C0, n, K](Intervals, basis, intervals, at)
```

## Design arrays

A model usually has several inputs, such as word length, frequency, and surprisal. `design` encodes a list of $p$ inputs with one basis and returns an array $Z_{tjc}$ over prediction times, inputs, and components, with the inputs in the order of the list. Events and held values may be mixed in the list.

A list whose length is not $p$ gives `InvalidParameters`. If an input is refused, `design` returns the error of the first such input in the list and does not report later ones.

```qvr
family DesignFill[n : Nat, p : Nat, K : Nat] : Type = {position : Int, columns : D.Result[Cv.Problem, Real[Fin n, Fin p, Fin K]]}

export define design[C0 : Type, n : Nat, p : Nat, K : Nat](basis : Cv.Basis[K], xs : D.List[Predictor[C0]], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin p, Fin K]] !{} =
    let indices = for j : Fin p. int(j)
    let count <- D.length[Predictor[C0]](xs)
    if count == length(indices) then
        let empty : DesignFill[n, p, K] = {position = 0, columns = D.Ok(for t : Fin n. for j : Fin p. for k : Fin K. 0.0)}
        let filled <- D.fold_left[Predictor[C0], DesignFill[n, p, K]](add_column, empty, xs)
        return filled.columns
    else
        return D.Err(Cv.InvalidParameters)
where
    define add_column(state : DesignFill[n, p, K], x : Predictor[C0]) : DesignFill[n, p, K] !{} =
        case state.columns
            D.Err(_) =>
                return state
            D.Ok(output) =>
                let column <- encode[C0, n, K](basis, x, at)
                case column
                    D.Err(issue) =>
                        return {position = state.position + 1, columns = D.Err(issue)}
                    D.Ok(values) =>
                        let placed = for t : Fin n. for j : Fin p. for k : Fin K. select(int(j) == state.position, values[t, k], output[t, j, k])
                        return {position = state.position + 1, columns = D.Ok(placed)}
```

## Tests

The first two tests call `add` directly, with a constant kernel of height one whose integral is the lag, on the bounds 1 and 3. Through `Points`, an event of amplitude 2 at a lag equal to the lower bound adds 2 to a row that holds 1, which the test compares exactly. Through `Intervals`, a value of 2 whose lags run from 0.5 to 4 is clipped to the bounds before the integrals are evaluated, and so it adds $2\,(3 - 1) = 4$, to within $10^{-12}$.

The third test uses a clock in milliseconds and a triangle that peaks at 0.5 s and ends at 1 s. An event of amplitude 2 at 1 s gives a prediction of 2 at 1.5 s and of 0 at 0.5 s and 2.25 s. A value of 2 held from 1 s to 2 s gives 0.5 at 1.5 s, 1 at 2 s, and 0 at 3 s. The same held value through a box on $[0, 1)$ gives 1 at 1.5 s and 1.5 at 2.25 s. The stream of held values lists two other intervals first, one that ends at $-4$ s and one that starts at 5 s, so the test also checks that entries out of temporal order and outside the bounds leave the result unchanged.

The fourth test superposes two unit events one second apart through an FIR basis with two bins of one second, which it encodes with `design` as a single predictor, and it weights the bins by 1 and 2. The predictions at 0 s, 1 s, and 2 s are 1, 3, and 2, the last because a lag equal to the upper bound falls outside the half-open second bin. The test also checks that `encode_stream` through `Points` refuses prediction times on a clock of another run with `WrongRun`.

The fifth test passes `design` the event and the held value of the third test as two predictors and requires each column to equal `encode` of its own predictor. The event's column is 2 at 1.5 s, and the held value's column is $1/2$ at 1.5 s and 1 at 2 s.

The sixth test calls `sample_points` with the triangle, two events of which one has a negative amplitude, and three times, and it calls it with an empty list.

The seventh test checks that a short final batch continues from the batch before it. It gives the private `batches` 66 events at one time, of which the last three in the list have the amplitudes $10^{20}$, $-10^{20}$, and 3 and the others have amplitude zero, so that the first batch ends on $10^{20}$ and the second holds the other two. The row at the time of the events is 3 when the second batch starts from the sum of the first, whereas the sum of the second batch alone rounds to $-10^{20}$ in double precision, and adding it to the first would give zero.

The eighth test compares `accumulate` with `reduce` through both instances, with a basis of two components on $[0, 1]$, two entries, and the prediction times 0.5, 1, and 9. It starts `accumulate` from rows that differ between the prediction times and requires the result to equal those rows plus the output of `reduce` exactly, so that each prediction time continues from its own row. It also requires the first component of `reduce` to differ between the first two prediction times and the row for the time 9, which no entry reaches, to be zero.

The ninth test checks that `design` reports the first input it refuses, here a stream with an event outside its declared extent that precedes a stream on another run, and that it refuses three inputs where two are declared.

The last test gives `encode_stream` inputs that are not finite, through both instances. An amplitude that is not a number gives `NonFinite` even on an event that does not reach the prediction time, an infinite prediction time gives `InvalidTime`, and the two together give `InvalidTime`, so that the time is checked first. A basis whose kernel and integral are infinite gives `NonFinite` from `checked_rows`.

Every comparison but that of the clipped interval is exact. The mismatch of units is tested in [`convolution.history`](history.qvr.md).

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
            let point_values <- encode_stream[Acquisition, 3, 1](Points, t, impulse, grid)
            let box_values <- encode_stream[Acquisition, 3, 1](Intervals, b, span, grid)
            let held_values <- encode_stream[Acquisition, 3, 1](Intervals, t, span, held_grid)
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
            let refused <- encode_stream[Acquisition, 3, 2](Points, b, stream, wrong)
            case (calculated, refused)
                (D.Ok(z), D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun)))) =>
                    let predicted = for i : Fin 3. z[i, 0, 0] + 2.0 * z[i, 0, 1]
                    return predicted[0] == 1.0 && predicted[1] == 3.0 && predicted[2] == 2.0
                _ =>
                    return false
        D.Err(_) =>
            return false

#! The constant kernel's antiderivative extends past both ends of
#! the support. Clipping is the interval contribution's responsibility.
define unit_height(lag : Real) : Real[Fin 1] !{} =
    return [1.0]

define primitive(lag : Real) : Real[Fin 1] !{} =
    return [lag]

define at_boundary() : Real !{} =
    let basis : Cv.Basis[1] = {values = unit_height, integrals = primitive, low = 1.0, high = 3.0}
    let result <- Points.add[1](basis, 1.0, 1.0, 2.0, [1.0])
    return result[0]

test "a point at the lower bound contributes" [numbers=float64] =
    expect at_boundary() == 3.0 within 0.0

define across_boundary() : Real !{} =
    let basis : Cv.Basis[1] = {values = unit_height, integrals = primitive, low = 1.0, high = 3.0}
    let result <- Intervals.add[1](basis, 4.0, 0.5, 2.0, [1.0])
    return result[0]

test "an interval clips both limits to the support before evaluating the integral" [numbers=float64] =
    expect across_boundary() == 5.0 within 1e-12

test "impulse and held inputs use kernel values and differences of integrals" [numbers=float64] =
    expect point_and_span()

test "FIR design superposes two events and refuses another run" [numbers=float64] =
    expect direct_design()

define two_predictors() : Bool !{} =
    let base <- clock("first", 0.001)
    let events : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(1000.0, 2.0), D.Nil)
    let loads : D.List[T.Timed[Real](T.Interval)] = D.Cons(T.Held(1000.0, 2000.0, 2.0), D.Nil)
    let impulse : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, events)
    let span : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, loads)
    let grid : G.Times[Acquisition, 3] = G.Times(base, [1500.0, 2000.0, 3000.0])
    let inputs : D.List[Predictor[Acquisition]] = D.Cons(Impulses(impulse), D.Cons(Spans(span), D.Nil))
    let pulse <- Cv.triangle(0.5, 1.0)
    case pulse
        D.Ok(t) =>
            let joint <- design[Acquisition, 3, 2, 1](t, inputs, grid)
            let first <- encode[Acquisition, 3, 1](t, Impulses(impulse), grid)
            let second <- encode[Acquisition, 3, 1](t, Spans(span), grid)
            case (joint, first, second)
                (D.Ok(z), D.Ok(a), D.Ok(b)) =>
                    let left = for i : Fin 3. z[i, 0, 0] - a[i, 0]
                    let right = for i : Fin 3. z[i, 1, 0] - b[i, 0]
                    return sum(abs(left)) == 0.0 && sum(abs(right)) == 0.0 && a[0, 0] == 2.0 && b[0, 0] == 0.5 && b[1, 0] == 1.0
                _ =>
                    return false
        D.Err(_) =>
            return false

test "a design places each of two different predictors in its own column" [numbers=float64] =
    expect two_predictors()


define sampled_points() : Bool !{} =
    let entries : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(1.0, 2.0), D.Cons(T.Event(1.25, -1.0), D.Nil))
    let values <- sample_points[3](entries, [0.5, 1.5, 3.0], pulse)
    let none <- sample_points[2](D.Nil, [0.5, 1.5], pulse)
    return values[0] == 0.0 && values[1] == 1.5 && values[2] == 0.0 && none[0] == 0.0 && none[1] == 0.0
where
    define pulse(lag : Real) : Real !{} =
        Cv.triangle_value(0.5, 1.0, lag)

test "sampling a kernel adds the contributions of every event" [numbers=float64] =
    expect sampled_points()

define batch_order() : Bool !{} =
    let indices = for j : Fin 66. int(j)
    let empty : D.List[Entry] = D.Nil
    let entries <- fold(indices, empty, xs -> i -> prepend(xs, i))
    let basis : Cv.Basis[1] = {values = unit_height, integrals = primitive, low = 0.0, high = 1.0}
    let rows <- batches[3, 1](Points, entries, [-1.0, 0.0, 2.0], basis, 1.0, [[0.0], [0.0], [0.0]])
    return rows[0, 0] == 0.0 && rows[1, 0] == 3.0 && rows[2, 0] == 0.0
where
    define prepend(xs : D.List[Entry], i : Int) : D.List[Entry] !{} =
        let v = select(i == 0, 3.0, select(i == 1, -1e20, select(i == 2, 1e20, 0.0)))
        return D.Cons({start = 0.0, stop = 0.0, value = v}, xs)

test "a short final batch continues each row in input order" [numbers=float64] =
    expect batch_order()

# Rows that differ between the queries are each continued from their own values.
define continues_rows(module A : Contribution) : Bool !{} =
    let basis : Cv.Basis[2] = {values = heights, integrals = areas, low = 0.0, high = 1.0}
    let starts = [0.0, 0.5]
    let stops = [0.25, 1.0]
    let weights = [2.0, 4.0]
    let queries = [0.5, 1.0, 9.0]
    let rows = [[1.0, -1.0], [10.0, 20.0], [100.0, 300.0]]
    let added <- A.reduce[2, 3, 2](starts, stops, weights, queries, basis, 1.0)
    let continued <- A.accumulate[2, 3, 2](starts, stops, weights, queries, basis, 1.0, rows)
    return sum(sum(abs(continued - (rows + added)))) == 0.0 && added[0, 0] != added[1, 0] && sum(abs(added[2])) == 0.0
where
    define heights(lag : Real) : Real[Fin 2] !{} =
        return [1.0 + lag, 2.0]
    define areas(lag : Real) : Real[Fin 2] !{} =
        return [lag + 0.5 * lag * lag, 2.0 * lag]

test "accumulation continues each query from its own row" [numbers=float64] =
    expect continues_rows(Points)
    expect continues_rows(Intervals)

define design_refusals() : Bool !{} =
    let base <- clock("first", 1.0)
    let other <- clock("second", 1.0)
    let event : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(0.0, 1.0), D.Nil)
    let good : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, event)
    let outside : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Declared(1.0, 2.0), event)
    let foreign : T.Stream[Real, Acquisition, T.Point] = T.Stream(other, T.Undeclared, event)
    let inputs : D.List[Predictor[Acquisition]] = D.Cons(Impulses(good), D.Cons(Impulses(outside), D.Cons(Impulses(foreign), D.Nil)))
    let schedule : G.Times[Acquisition, 2] = G.Times(base, [0.0, 1.0])
    let taps <- Cv.fir[2](0.0, 1.0)
    case taps
        D.Ok(b) =>
            let first <- design[Acquisition, 2, 3, 2](b, inputs, schedule)
            let counted <- design[Acquisition, 2, 2, 2](b, inputs, schedule)
            case (first, counted)
                (D.Err(Cv.TimeProblem(T.OutsideExtent)), D.Err(Cv.InvalidParameters)) =>
                    return true
                _ =>
                    return false
        D.Err(_) =>
            return false

test "a design reports the first refused input and a wrong number of inputs" [numbers=float64] =
    expect design_refusals()

define encode_problem[n : Nat, K : Nat](result : D.Result[Cv.Problem, Real[Fin n, Fin K]]) : Int !{} =
    case result
        D.Ok(_) =>
            return 0
        D.Err(Cv.TimeProblem(T.InvalidTime)) =>
            return 1
        D.Err(Cv.NonFinite) =>
            return 2
        D.Err(_) =>
            return 3

define nonfinite_refusals() : Bool !{} =
    let base <- clock("first", 1.0)
    let nan <- Math.nan()
    let infinity <- Math.inf()
    let late_nan : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, D.Cons(T.Event(0.0, 1.0), D.Cons(T.Event(10.0, nan), D.Nil)))
    let late_held_nan : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, D.Cons(T.Held(0.0, 1.0, 1.0), D.Cons(T.Held(10.0, 11.0, nan), D.Nil)))
    let point : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, D.Cons(T.Event(0.0, 1.0), D.Nil))
    let held : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, D.Cons(T.Held(0.0, 1.0, 1.0), D.Nil))
    let normal : G.Times[Acquisition, 1] = G.Times(base, [0.5])
    let unbounded : G.Times[Acquisition, 2] = G.Times(base, [0.5, infinity])
    let explosive : Cv.Basis[1] = {values = overflow, integrals = overflow, low = 0.0, high = 1.0}
    let made <- Cv.box(0.0, 1.0)
    case made
        D.Ok(b) =>
            let amplitude_point <- encode_stream[Acquisition, 1, 1](Points, b, late_nan, normal)
            let amplitude_held <- encode_stream[Acquisition, 1, 1](Intervals, b, late_held_nan, normal)
            let time_point <- encode_stream[Acquisition, 2, 1](Points, b, point, unbounded)
            let time_held <- encode_stream[Acquisition, 2, 1](Intervals, b, held, unbounded)
            let both_point <- encode_stream[Acquisition, 2, 1](Points, b, late_nan, unbounded)
            let both_held <- encode_stream[Acquisition, 2, 1](Intervals, b, late_held_nan, unbounded)
            let sum_point <- encode_stream[Acquisition, 1, 1](Points, explosive, point, normal)
            let sum_held <- encode_stream[Acquisition, 1, 1](Intervals, explosive, held, normal)
            let a <- encode_problem[1, 1](amplitude_point)
            let c <- encode_problem[1, 1](amplitude_held)
            let d <- encode_problem[2, 1](time_point)
            let e <- encode_problem[2, 1](time_held)
            let f <- encode_problem[2, 1](both_point)
            let g <- encode_problem[2, 1](both_held)
            let h <- encode_problem[1, 1](sum_point)
            let i <- encode_problem[1, 1](sum_held)
            return a == 2 && c == 2 && d == 1 && e == 1 && f == 1 && g == 1 && h == 2 && i == 2
        D.Err(_) =>
            return false
where
    define overflow(lag : Real) : Real[Fin 1] !{} =
        let infinity <- Math.inf()
        return [infinity]

test "a nonfinite time precedes a nonfinite amplitude, and a nonfinite predictor is refused" [numbers=float64] =
    expect nonfinite_refusals()
```

## References

- Shain, C., & Schuler, W. (2021). Continuous-time deconvolutional regression for psycholinguistic modeling. *Cognition*, 215, 104735. [doi:10.1016/j.cognition.2021.104735](https://doi.org/10.1016/j.cognition.2021.104735)
