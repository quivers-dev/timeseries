---
title: "Sampled series"
description: "Masked multichannel arrays on a sampling grid with segment restarts and processing history, plus conversion to and from sampled streams, decimation, and row masking."
---

A row of a recorded array needs interpretation when some samples are missing and the recording was interrupted. Recordings at a constant rate are usually stored as arrays, with a row for each sample and a column for each channel. A *series* is such an array together with what is needed to interpret it: the [grid](../../../clocks/src/clocks/grids.qvr.md) that gives each row a time, a mask of the values that were observed, the rows at which the recording restarts, and the processing steps that the values have undergone.

This module constructs series, converts between series and [sampled streams](../timecourse.qvr.md), decimates them, and masks rows. [`timecourse.reconstruction`](reconstruction.qvr.md) gives two rules for assigning values to the times between samples, and [`timecourse.epochs`](epochs.qvr.md) cuts a series into windows around events.

## Series

Let $y \in \mathbb{R}^{n \times k}$ hold the values, $o \in \{0,1\}^{n \times k}$ the observation mask, and $s \in \{0,1\}^n$ the segment starts. A missing value still has a row and a time, so that the number of rows between two observations always reflects the time between them. A value that was not observed may be any number, including one that is not finite, since the operations of this package mark as observed only results that were computed from observed values.

The type `Series[C0, n, k]` fixes the clock domain, the number of rows, and the number of channels, and so the type checker establishes that the values, the mask, and the segment starts agree in shape with one another and with the grid. `series` checks what the types cannot express, and it returns the first of three refusals: the problem that `G.grid` reports for the grid, wrapped in `TimeProblem`; `InvalidTime` when an observed value is not finite; and `OutsideSeries` when $n > 0$ and the first row does not start a segment. The constructor `Series` is itself exported and performs none of these checks.

Each processing step is recorded in the order in which it was applied. `Resampled` holds the rate before, the rate after, and the name of the method. `Filtered` holds the coefficients of a filter, as a tensor whose length belongs to the constructor, and whether the filter was applied causally or with zero phase. `Shifted` holds a shift in time.

Of the operations in this module only `decimate` appends a step, and the other two constructors are available to a caller that filters or shifts a series itself.

```qvr
import clocks as C
import clocks.grids as G
import std.data as D
import std.math as Math
import timecourse as T

export family Phase : Type deriving (Eq)
    constructor Causal : Phase
    constructor ZeroPhase : Phase

export family Step : Type
    constructor Resampled : G.Rate, G.Rate, String -> Step
    constructor Filtered[q : Nat] : Real[Fin q], Phase -> Step
    constructor Shifted : Real -> Step

export family Series[C0 : Type, n : Nat, k : Nat] : Type
    constructor Series : G.Grid[C0, n], Real[Fin n, Fin k], Bool[Fin n, Fin k], Bool[Fin n], D.List[Step] -> Series[C0, n, k]

export family Layout[n : Nat] : Type = {predecessor : Int[Fin n], first : Bool[Fin n]}

export define series[C0 : Type, n : Nat, k : Nat](grid : G.Grid[C0, n], values : Real[Fin n, Fin k], observed : Bool[Fin n, Fin k], starts : Bool[Fin n], steps : D.List[Step]) : D.Result[T.Problem, Series[C0, n, k]] !{} =
    let size <- G.count[n]()
    let bound <- Math.inf()
    let channels <- G.count[k]()
    let valid = for i : Fin n. for channel : Fin k. int(not observed[i, channel] || ((-bound < values[i, channel]) && (values[i, channel] < bound)))
    let valid_values = sum(sum(valid)) == size * channels
    case grid
        G.Grid(clock, origin, rate) =>
            let checked <- G.grid[C0, n](clock, origin, rate)
            case checked
                D.Err(problem) =>
                    return D.Err(T.TimeProblem(problem))
                D.Ok(_) =>
                    if not valid_values then
                        return D.Err(T.InvalidTime)
                    else
                        if size == 0 then
                            return D.Ok(Series(grid, values, observed, starts, steps))
                        else
                            if starts[0] then
                                return D.Ok(Series(grid, values, observed, starts, steps))
                            else
                                return D.Err(T.OutsideSeries)
```

## Segments and predecessors

Autoregressive noise models and recursive filters relate a sample to the one before it, which is not meaningful across a break in the recording. `layout` returns the row that precedes each row within its segment,

$$\mathrm{pred}(i) = \begin{cases} i & s_i = 1\\ i - 1 & s_i = 0,\end{cases}$$

so that the first row of a segment is its own predecessor. It returns the segment starts beside the predecessors as `first`, which a model can use to give the first row of each segment its own initial distribution.

```qvr
export define layout[C0 : Type, n : Nat, k : Nat](source : Series[C0, n, k]) : Layout[n] !{} =
    case source
        Series(_, _, _, starts, _) =>
            let predecessor = for i : Fin n. int(i) - int(not starts[i])
            return {predecessor = predecessor, first = starts}
```

## Series and sampled streams

`to_samples` reads one channel as a sampled stream in row order, omitting the missing values. For a rate of $p/q$ samples per clock unit, the sampling period is $\Delta = q/p$ and the extent of the stream is $[t_0, t_0 + n\Delta)$, where $t_0$ is the origin of the grid. A series with no rows gives a stream with an undeclared extent, and a channel index outside $0, \ldots, k - 1$ is refused with `OutsideSeries`.

`onto` goes in the other direction for a single channel. It first requires that the stream pass `T.validate`, that its clock agree with the grid's clock in run (`TimeProblem(C.WrongRun)`) and in unit (`TimeProblem(C.UnitMismatch)`), and that the tolerance be finite and nonnegative (`InvalidTime`). It then puts each sample at the nearest row of the grid, as computed by `G.nearest`, whose problems it wraps in `TimeProblem`.

A sample is refused with `TimeProblem(C.OffGrid)` in two cases: when its distance from the time of the nearest row exceeds the tolerance, and when an earlier sample already occupies that row. Rows without a sample are marked missing, row 0 is the only segment start, and no processing step is recorded. The extent of the stream is not consulted, and the result passes through the checks of `series`.

```qvr
define sample_entries[n : Nat, k : Nat](times : Real[Fin n], values : Real[Fin n, Fin k], observed : Bool[Fin n, Fin k], channel : Int) : D.List[T.Timed[Real](T.Sampled)] !{} =
    let last = length(times) - 1
    let rows = for i : Fin n. last - int(i)
    let empty : D.List[T.Timed[Real](T.Sampled)] = D.Nil
    let entries <- fold(rows, empty, entries -> row -> prepend(entries, row))
    return entries
where
    define prepend(entries : D.List[T.Timed[Real](T.Sampled)], row : Int) : D.List[T.Timed[Real](T.Sampled)] !{} =
        if observed[row, channel] then
            return D.Cons(T.Sample(times[row], values[row, channel]), entries)
        else
            return entries

export define to_samples[C0 : Type, n : Nat, k : Nat](source : Series[C0, n, k], channel : Int) : D.Result[T.Problem, T.Stream[Real, C0, T.Sampled]] !{} =
    let channels <- G.count[k]()
    let size <- G.count[n]()
    if channel < 0 || channel >= channels then
        return D.Err(T.OutsideSeries)
    else
        case source
            Series(grid, values, observed, _, _) =>
                let schedule <- G.times[C0, n](grid)
                case (grid, schedule)
                    (G.Grid(_, origin, rate), G.Times(clock, times)) =>
                        let entries <- sample_entries[n, k](times, values, observed, channel)
                        if size == 0 then
                            return D.Ok(T.Stream(clock, T.Undeclared, entries))
                        else
                            let period = real(rate.denominator) / real(rate.numerator)
                            let extent = T.Declared(origin, origin + period * real(size))
                            return D.Ok(T.Stream(clock, extent, entries))

# The samples placed so far on a grid of n rows: the first refusal, the value at each row, and which rows hold a sample.
family Placed[n : Nat] : Type = {status : D.Result[T.Problem, Bool], values : Real[Fin n], present : Bool[Fin n]}

export define onto[C0 : Type, n : Nat](source : T.Stream[Real, C0, T.Sampled], grid : G.Grid[C0, n], tolerance : Real) : D.Result[T.Problem, Series[C0, n, 1]] !{} =
    let valid <- T.validate[Real, C0, T.Sampled](source)
    let finite <- C.finite(tolerance)
    case (valid, grid)
        (D.Err(problem), _) =>
            return D.Err(problem)
        (D.Ok(T.Stream(clock, _, entries)), G.Grid(target, _, _)) =>
            let same <- C.same_metric[C0](clock, target)
            let run <- C.same_run[C0, C0, C.Metric, C.Metric](clock, target)
            if not run then
                return D.Err(T.TimeProblem(C.WrongRun))
            else
                if not same then
                    return D.Err(T.TimeProblem(C.UnitMismatch))
                else
                    if not finite || tolerance < 0.0 then
                        return D.Err(T.InvalidTime)
                    else
                        let empty : Placed[n] = {status = D.Ok(true), values = for i : Fin n. 0.0, present = for i : Fin n. false}
                        let found <- D.fold_left[T.Timed[Real](T.Sampled), Placed[n]](place, empty, entries)
                        case found.status
                            D.Err(problem) =>
                                return D.Err(problem)
                            D.Ok(_) =>
                                let values = for i : Fin n. for j : Fin 1. found.values[i]
                                let observed = for i : Fin n. for j : Fin 1. found.present[i]
                                let starts = for i : Fin n. int(i) == 0
                                series[C0, n, 1](grid, values, observed, starts, D.Nil)
where
    define place(state : Placed[n], entry : T.Timed[Real](T.Sampled)) : Placed[n] !{} =
        case state.status
            D.Err(_) =>
                return state
            D.Ok(_) =>
                case entry
                    T.Sample(time, payload) =>
                        let nearest <- G.nearest[C0, n](grid, time)
                        case nearest
                            D.Err(problem) =>
                                return {status = D.Err(T.TimeProblem(problem)), values = state.values, present = state.present}
                            D.Ok((index, residual)) =>
                                if abs(residual) > tolerance || state.present[index] then
                                    return {status = D.Err(T.TimeProblem(C.OffGrid)), values = state.values, present = state.present}
                                else
                                    let values = for i : Fin n. select(int(i) == index, payload, state.values[i])
                                    let present = for i : Fin n. int(i) == index || state.present[i]
                                    return {status = D.Ok(true), values = values, present = present}
```

## Decimation and restriction

`decimate` with stride $m$ and offset $r$ retains the rows $r, r + m, r + 2m, \ldots$ of a series whose rate is $p/q$. The result has rate $p/(qm)$ and origin $t_0 + r\Delta$, and a `Resampled` step is appended to its history. The number of retained rows is a static dimension of the result type, which the caller chooses, and the call is refused with `OutsideSeries` unless $m \geq 1$, $r \geq 0$, and the last retained row exists. The values and the mask are copied from the retained rows, so that a missing value remains missing.

A restart must survive the removal of the row at which it occurred. If any row after one retained row, up to and including the next retained row, starts a segment, then that next retained row starts one. With $c_i$ the number of segment starts among rows $0, \ldots, i$, retained row $r + jm$ thus starts a segment when $j = 0$ or $c_{r + jm} - c_{r + (j-1)m} > 0$.

Decimation does not smooth the signal, and so components above half of the new rate are aliased unless a low-pass filter has been applied first.

`restrict` marks every channel of the rows excluded by `keep` as missing without removing the rows, as when artifacts are excluded, and so it preserves the timing of the rows that remain. It cannot fail, and it records no step.

```qvr
export define decimate[C0 : Type, n : Nat, m : Nat, k : Nat](source : Series[C0, n, k], stride : Int, offset : Int) : D.Result[T.Problem, Series[C0, m, k]] !{} =
    let orig_count <- G.count[n]()
    let size <- G.count[m]()
    let last = offset + (size - 1) * stride
    if stride <= 0 || offset < 0 || last >= orig_count then
        return D.Err(T.OutsideSeries)
    else
        case source
            Series(G.Grid(clock, origin, old_rate), values, observed, starts, steps) =>
                let period = real(old_rate.denominator) / real(old_rate.numerator)
                let new_origin = origin + real(offset) * period
                let rate : G.Rate = {numerator = old_rate.numerator, denominator = old_rate.denominator * stride}
                let grid <- G.grid[C0, m](clock, new_origin, rate)
                case grid
                    D.Err(problem) =>
                        return D.Err(T.TimeProblem(problem))
                    D.Ok(new_grid) =>
                        let new_values = for i : Fin m. for channel : Fin k. values[offset + int(i) * stride, channel]
                        let new_observed = for i : Fin m. for channel : Fin k. observed[offset + int(i) * stride, channel]
                        let counts = cumsum(for i : Fin n. real(int(starts[i])))
                        let new_starts = for i : Fin m. int(i) == 0 || counts[offset + int(i) * stride] - counts[max(offset + (int(i) - 1) * stride, 0)] > 0.0
                        let recorded <- D.append[Step](steps, D.Cons(Resampled(old_rate, rate, "decimate"), D.Nil))
                        series[C0, m, k](new_grid, new_values, new_observed, new_starts, recorded)

export define restrict[C0 : Type, n : Nat, k : Nat](source : Series[C0, n, k], keep : Bool[Fin n]) : Series[C0, n, k] !{} =
    case source
        Series(g, values, observed, starts, steps) =>
            let mask = for i : Fin n. for channel : Fin k. observed[i, channel] && keep[i]
            return Series(g, values, mask, starts, steps)
```

## Examples

The first test below builds five samples at a rate of 20 per clock unit, with segment starts at rows 0 and 3, for which `layout` gives the predecessors 0, 0, 1, 3, and 3. Decimating by two from row 0 retains rows 0, 2, and 4, with values 1, 3, and 5. Row 3 starts a segment and is not retained, and so the restart passes to row 4, the third retained row.

The first test also places two samples, at times 0.0005 and 0.0498, on the same grid with a tolerance of 0.001, and it checks that rows 0 and 1 are observed with the values 1 and 2 and that row 2 is missing. It then restricts the series to rows 0, 2, and 3. It checks that rows 1 and 4 become missing, that row 1 keeps its value, and that row 3 still starts a segment while row 2 does not.

The second test decimates a series whose rows 1 and 2 are missing. Decimating by 2 from row 0 keeps the mask of the retained rows and starts a segment only at the first and third of them. Decimating by 2 from row 1 retains rows 1 and 3, each of which starts a segment, and gives an origin of 0.05.

The second test then checks six refusals. A decimation that overruns the series and a channel index outside the series each give `OutsideSeries`, as does a first row that starts no segment. An observed value that is infinite gives `InvalidTime`, and a sample on an occupied row and a sample beyond the tolerance each give `TimeProblem(C.OffGrid)`.

The third test reads the second channel of a series of three rows whose origin is 1 and whose middle row is missing in that channel. `to_samples` must return the extent $[1, 1.15)$ with the samples 10 at time 1 and 30 at time 1.1, and it must return an empty stream with an undeclared extent for a series with no rows.

The same test reads the histories. The series is built with one `Shifted` step of 0.5. After decimation by 2 its history must be that step followed by a `Resampled` step that holds the rates $20/1$ and $20/2$ and the method `"decimate"`, and after `restrict` it must be the one `Shifted` step, with every value unchanged.

```qvr
family Recording : Type
    constructor Recording : Recording

define series_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 20, denominator = 1}
    let grid = G.Grid[Recording, 5](clock, 0.0, rate)
    let starts = [true, false, false, true, false]
    let input <- series[Recording, 5, 1](grid, [[1.0], [2.0], [3.0], [4.0], [5.0]], [[true], [true], [true], [true], [true]], starts, D.Nil)
    let samples = T.Stream(clock, T.Declared(0.0, 0.25), D.Cons(T.Sample(0.0005, 1.0), D.Cons(T.Sample(0.0498, 2.0), D.Nil)))
    let placed <- onto[Recording, 5](samples, grid, 0.001)
    case (input, placed)
        (D.Ok(data), D.Ok(Series(_, put, mask, _, _))) =>
            let phases <- layout[Recording, 5, 1](data)
            let down <- decimate[Recording, 5, 3, 1](data, 2, 0)
            let kept <- restrict[Recording, 5, 1](data, [true, false, true, true, false])
            case (down, kept)
                (D.Ok(Series(_, values, _, new_starts, _)), Series(_, kept_values, kept_mask, kept_starts, _)) =>
                    let restricted = kept_mask[0, 0] && not kept_mask[1, 0] && kept_mask[2, 0] && kept_mask[3, 0] && not kept_mask[4, 0] && kept_values[1, 0] == 2.0 && kept_starts[3] && not kept_starts[2]
                    return phases.predecessor[0] == 0 && phases.predecessor[1] == 0 && phases.predecessor[2] == 1 && phases.predecessor[3] == 3 && phases.predecessor[4] == 3 && mask[0, 0] && mask[1, 0] && not mask[2, 0] && put[0, 0] == 1.0 && put[1, 0] == 2.0 && values[0, 0] == 1.0 && values[1, 0] == 3.0 && values[2, 0] == 5.0 && new_starts[2] && restricted
                _ =>
                    return false
        _ =>
            return false

test "sample placement and decimation preserve missingness and restart boundaries" [numbers=float64] =
    expect series_tests()

define decimation_and_refusals() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 20, denominator = 1}
    let grid = G.Grid[Recording, 5](clock, 0.0, rate)
    let starts = [true, false, false, true, false]
    let values = [[1.0], [2.0], [3.0], [4.0], [5.0]]
    let observed = [[true], [false], [false], [true], [true]]
    let infinite <- Math.inf()
    let input <- series[Recording, 5, 1](grid, values, observed, starts, D.Nil)
    let unbounded <- series[Recording, 5, 1](grid, [[infinite], [2.0], [3.0], [4.0], [5.0]], observed, starts, D.Nil)
    let unstarted <- series[Recording, 5, 1](grid, values, observed, [false, false, false, true, false], D.Nil)
    let crowded = T.Stream(clock, T.Declared(0.0, 0.25), D.Cons(T.Sample(0.0005, 1.0), D.Cons(T.Sample(0.004, 2.0), D.Nil)))
    let stray = T.Stream(clock, T.Declared(0.0, 0.25), D.Cons(T.Sample(0.02, 1.0), D.Nil))
    let shared <- onto[Recording, 5](crowded, grid, 0.01)
    let distant <- onto[Recording, 5](stray, grid, 0.001)
    case (input, unbounded, unstarted, shared, distant)
        (D.Ok(data), D.Err(T.InvalidTime), D.Err(T.OutsideSeries), D.Err(T.TimeProblem(C.OffGrid)), D.Err(T.TimeProblem(C.OffGrid))) =>
            let even <- decimate[Recording, 5, 3, 1](data, 2, 0)
            let odd <- decimate[Recording, 5, 2, 1](data, 2, 1)
            let overrun <- decimate[Recording, 5, 3, 1](data, 2, 1)
            let channel <- to_samples[Recording, 5, 1](data, 1)
            case (even, odd, overrun, channel)
                (D.Ok(Series(_, _, kept, even_starts, _)), D.Ok(Series(G.Grid(_, origin, _), _, _, odd_starts, _)), D.Err(T.OutsideSeries), D.Err(T.OutsideSeries)) =>
                    return kept[0, 0] && not kept[1, 0] && kept[2, 0] && even_starts[0] && not even_starts[1] && even_starts[2] && odd_starts[0] && odd_starts[1] && abs(origin - 0.05) < 1.0e-12
                _ =>
                    return false
        _ =>
            return false

test "decimation keeps the mask of retained rows and starts no spurious segment" [numbers=float64] =
    expect decimation_and_refusals()

# A series on [1, 1.15) with a missing row, read as a stream, and the history of its decimation.
define stream_and_history() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 20, denominator = 1}
    let grid = G.Grid[Recording, 3](clock, 1.0, rate)
    let values = [[1.0, 10.0], [2.0, 20.0], [3.0, 30.0]]
    let observed = [[true, true], [true, false], [true, true]]
    let input <- series[Recording, 3, 2](grid, values, observed, [true, false, false], D.Cons(Shifted(0.5), D.Nil))
    let vacant <- series[Recording, 0, 1](G.Grid[Recording, 0](clock, 1.0, rate), for i : Fin 0. [0.0], for i : Fin 0. [true], for i : Fin 0. true, D.Nil)
    case (input, vacant)
        (D.Ok(data), D.Ok(empty)) =>
            let stream <- to_samples[Recording, 3, 2](data, 1)
            let none <- to_samples[Recording, 0, 1](empty, 0)
            let down <- decimate[Recording, 3, 2, 2](data, 2, 0)
            let kept <- restrict[Recording, 3, 2](data, [false, true, false])
            case (stream, none, down, kept)
                (D.Ok(T.Stream(_, T.Declared(low, high), D.Cons(T.Sample(s, a), D.Cons(T.Sample(t, b), D.Nil)))), D.Ok(T.Stream(_, T.Undeclared, D.Nil)), D.Ok(Series(_, _, _, _, D.Cons(Shifted(delay), D.Cons(Resampled(before, after, "decimate"), D.Nil)))), Series(_, all, _, _, D.Cons(Shifted(_), D.Nil))) =>
                    let extent = low == 1.0 && abs(high - 1.15) < 1.0e-12
                    let samples = s == 1.0 && a == 10.0 && abs(t - 1.1) < 1.0e-12 && b == 30.0
                    let history = delay == 0.5 && before.numerator == 20 && before.denominator == 1 && after.numerator == 20 && after.denominator == 2
                    return extent && samples && history && sum(sum(abs(all - values))) == 0.0
                _ =>
                    return false
        _ =>
            return false

test "a series read as a stream declares its extent and omits missing values, and decimation records its rates" [numbers=float64] =
    expect stream_and_history()
```
