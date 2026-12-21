---
title: "Event and interval encoding"
description: "Computes the predictors of a linear response model at sample times from streams of impulses or held values, one input or several at once."
---

Words and fixations fall at irregular times, while a recorded signal is sampled at regular ones. A model of the signal thus needs the contribution of each event at each sample. This module computes that contribution as the predictors of a linear response model. It evaluates the kernels at the exact lag between a sample and an event, without first rounding the events to samples, which is the continuous-time approach of [Shain and Schuler (2021)](https://doi.org/10.1016/j.cognition.2021.104735).

Let $h_c$ be the kernels of a [lag basis](../convolution.qvr.md) and $H_c$ their integrals. For events with amplitudes $v_i$ at times $u_i$, and for values $v_i$ held over $[a_i, b_i)$, the predictors at time $t$ are

$$Z_{tc} = \sum_i v_i\, h_c(t - u_i)
\qquad\text{and}\qquad
Z_{tc} = \sum_i v_i\,\big[H_c(t - a_i) - H_c(t - b_i)\big].$$

A response with weights $\beta_c$ on the components is then $\sum_c \beta_c Z_{tc}$. Times are in the units of a clock from [`clocks`](https://github.com/quivers-dev/timeseries/tree/main/packages/clocks), and each difference of times is multiplied by the clock's number of seconds per unit before a kernel is evaluated.

Only entries whose lags fall within the bounds $[\ell_{\min}, \ell_{\max}]$ of the basis contribute, and for a long recording these are few. The encoder stores the entries in a balanced binary tree, each of whose branches records the earliest start and the latest end beneath it, and it skips a branch whose entries all lie outside the bounds. For a stream in order of time, the work at each prediction time is thus proportional to the number of entries that contribute, plus a term that grows with the logarithm of the length of the stream. A stream in another order gives the same predictors, though fewer branches can be skipped. The tree is built and searched by hand-written recursion. A stream is a list whose length is not part of its type, and so its columns cannot be passed as the arrays of fixed extent that the builtin `ordered_window_sum` takes, and the tree also lets each prediction time skip whole branches. Both add the entries in list order.

The same predictors can be computed from events stored as columns with [`convolution.tables`](tables.qvr.md), and [`convolution.history`](history.qvr.md) lets the contribution of an event depend on the events before it. `clock_mismatch` and `checked_rows` are exported for those modules, which check their inputs in the same way and share the finiteness test `finite_array` of the [root module](../convolution.qvr.md).

## Encoding a stream

`encode_points` takes a basis with $K$ components, a point stream of real amplitudes, and $n$ prediction times of type `Times` from [`clocks.grids`](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/src/clocks/grids.qvr.md), and it returns the $n \times K$ array $Z$. An event contributes at a prediction time when its lag $\ell$ satisfies $\ell_{\min} \leq \ell \leq \ell_{\max}$. `encode_intervals` does the same for a stream of held values. A held value contributes when $t - a_i > \ell_{\min}$ and $t - b_i < \ell_{\max}$, and the two integrals are then evaluated at $\min(t - a_i, \ell_{\max})$ and $\max(t - b_i, \ell_{\min})$. This clamping equals the displayed difference whenever the integrals are constant outside the bounds, as they are for a basis whose kernels vanish there.

The type `Predictor` wraps either kind of stream, with constructors `Impulses` and `Spans`, and `encode` chooses the encoder by case. The stream and the prediction times share the clock type `C0`, which the type checker establishes. Whether the two clocks belong to the same run and have the same unit is a property of their values, and the encoders check it when they are called.

Each encoder returns the first of the following errors that applies.

1. The stream does not pass `validate` from `timecourse`. The error is `TimeProblem` applied to the reason that `validate` gives.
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

define finite_entries[s : T.Support](entries : D.List[T.Timed[Real](s)]) : Bool !{} =
    D.all[T.Timed[Real](s)](finite_value, entries)
where
    define finite_value(entry : T.Timed[Real](s)) : Bool !{} =
        let bounds <- support_bounds[s](entry)
        Math.finite(bounds.value)

define finite_row[K : Nat](ok : Bool, row : Real[Fin K]) : Bool !{} =
    let finite <- Cv.finite_array[K](row)
    return ok && finite

export define checked_rows[n : Nat, K : Nat](rows : Real[Fin n, Fin K]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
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
export define clock_mismatch[C0 : Type](a : C.Clock[C0](C.Metric), b : C.Clock[C0](C.Metric)) : Cv.Problem !{} =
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
            let times_ok <- Cv.finite_array[n](times)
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
            let times_ok <- Cv.finite_array[n](times)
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

## Design arrays

A model usually has several inputs, such as word length, frequency, and surprisal. `design` encodes a list of $p$ inputs with one basis and returns an array $Z_{tjc}$ over prediction times, inputs, and components, with the inputs in the order of the list. Events and held values may be mixed in the list.

A list whose length is not $p$ gives `InvalidParameters`. If an input is refused, `design` returns the error of the first such input in the list and does not report later ones.

```qvr
family DesignFill[n : Nat, p : Nat, K : Nat] : Type = {position : Int, columns : D.Result[Cv.Problem, Real[Fin n, Fin p, Fin K]]}

export define design[C0 : Type, n : Nat, p : Nat, K : Nat](basis : Cv.Basis[K], xs : D.List[Predictor[C0]], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin p, Fin K]] !{} =
    let indices = for j : Fin p. j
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
                        let placed = for t : Fin n. for j : Fin p. for k : Fin K. select(j == state.position, values[t, k], output[t, j, k])
                        return {position = state.position + 1, columns = D.Ok(placed)}
```

## Tests

The first test uses a clock in milliseconds and a triangle that peaks at 0.5 s and ends at 1 s. An event of amplitude 2 at 1 s gives a prediction of 2 at 1.5 s and of 0 at 0.5 s and 2.25 s. A value of 2 held from 1 s to 2 s gives 0.5 at 1.5 s, 1 at 2 s, and 0 at 3 s. The same held value through a box on $[0, 1)$ gives 1 at 1.5 s and 1.5 at 2.25 s. The stream of held values lists two other intervals first, one that ends at $-4$ s and one that starts at 5 s, so the test also checks that entries out of temporal order and outside the bounds leave the result unchanged.

The second test superposes two unit events one second apart through an FIR basis with two bins of one second, and it weights the bins by 1 and 2. The predictions at 0 s, 1 s, and 2 s are 1, 3, and 2, the last because a lag equal to the upper bound falls outside the half-open second bin. The test also checks that `encode_points` refuses prediction times on a clock of another run with `WrongRun`.

The third test calls `sample_points` with the triangle at the times of two events, one of them with a negative amplitude, and with an empty list. The last checks that `design` reports the first input it refuses, here a stream with an event outside its declared extent that precedes a stream on another run, and that it refuses three inputs where two are declared.

All comparisons are exact. The last test gives each encoder inputs that are not finite. An amplitude that is not a number gives `NonFinite` even on an event that does not reach the prediction time, an infinite prediction time gives `InvalidTime`, and the two together give `InvalidTime`, so that the time is checked first. A basis whose kernel and integral are infinite gives `NonFinite` from `checked_rows`. The mismatch of units is tested in [`convolution.history`](history.qvr.md).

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
            let amplitude_point <- encode_points[Acquisition, 1, 1](b, late_nan, normal)
            let amplitude_held <- encode_intervals[Acquisition, 1, 1](b, late_held_nan, normal)
            let time_point <- encode_points[Acquisition, 2, 1](b, point, unbounded)
            let time_held <- encode_intervals[Acquisition, 2, 1](b, held, unbounded)
            let both_point <- encode_points[Acquisition, 2, 1](b, late_nan, unbounded)
            let both_held <- encode_intervals[Acquisition, 2, 1](b, late_held_nan, unbounded)
            let sum_point <- encode_points[Acquisition, 1, 1](explosive, point, normal)
            let sum_held <- encode_intervals[Acquisition, 1, 1](explosive, held, normal)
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
