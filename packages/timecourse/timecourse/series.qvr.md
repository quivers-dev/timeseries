# Sampled series

A *series* is an $n$-position grid with $k$ channels, an $n\times k$ value tensor, a mask of observed values, and a vector of segment starts. The grid identifies a sample position even when the observation is missing. A segment restart makes the present sample its own predecessor. Other samples use the preceding row.

Sampling onto a grid places each observed entry at the nearest position, provided the rounding error is within the caller's tolerance. Two entries cannot fill one position. A *hold* reconstructs samples as constant values over successive intervals, and linear interpolation between $(t_i,v_i)$ and $(t_j,v_j)$ gives $v_i+(v_j-v_i)(t-t_i)/(t_j-t_i)$. Decimation retains a regular subgrid and marks a restart whenever a skipped row started a new segment.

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
    constructor Resampled : G.Rate * G.Rate * String -> Step
    constructor Filtered : D.List[Real] * Phase -> Step
    constructor Shifted : Real -> Step

export family Series[C0 : Type, n : Nat, k : Nat] : Type
    constructor Series : G.Grid[C0, n] * Real[Fin n, Fin k] * Bool[Fin n, Fin k] * Bool[Fin n] * D.List[Step] -> Series[C0, n, k]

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

export define layout[C0 : Type, n : Nat, k : Nat](source : Series[C0, n, k]) : Layout[n] !{} =
    case source
        Series(_, _, _, starts, _) =>
            let predecessor = for i : Fin n. int(i) - int(not starts[i])
            return {predecessor = predecessor, first = starts}

define sample_entries[n : Nat, k : Nat](times : Real[Fin n], values : Real[Fin n, Fin k], observed : Bool[Fin n, Fin k], channel : Int, row : Int, size : Int) : D.List[T.Timed[Real](T.Sampled)] !{} =
    if row == size then
        return D.Nil
    else
        let tail <- sample_entries[n, k](times, values, observed, channel, row + 1, size)
        if observed[row, channel] then
            return D.Cons(T.Sample(times[row], values[row, channel]), tail)
        else
            return tail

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
                        let entries <- sample_entries[n, k](times, values, observed, channel, 0, size)
                        if size == 0 then
                            return D.Ok(T.Stream(clock, T.Undeclared, entries))
                        else
                            let period = real(rate.denominator) / real(rate.numerator)
                            let extent = T.Declared(origin, origin + period * real(size))
                            return D.Ok(T.Stream(clock, extent, entries))

define sample_at(values : D.List[Int * Real], index : Int) : Real !{} =
    case values
        D.Nil =>
            return 0.0
        D.Cons((row, value), rest) =>
            if row == index then
                return value
            else
                sample_at(rest, index)

define represented(values : D.List[Int * Real], index : Int) : Bool !{} =
    case values
        D.Nil =>
            return false
        D.Cons((row, _), rest) =>
            if row == index then
                return true
            else
                represented(rest, index)

define place_samples[C0 : Type, n : Nat](entries : D.List[T.Timed[Real](T.Sampled)], grid : G.Grid[C0, n], tolerance : Real, located : D.List[Int * Real]) : D.Result[T.Problem, D.List[Int * Real]] !{} =
    case entries
        D.Nil =>
            return D.Ok(located)
        D.Cons(T.Sample(time, payload), rest) =>
            let nearest <- G.nearest[C0, n](grid, time)
            case nearest
                D.Err(problem) =>
                    return D.Err(T.TimeProblem(problem))
                D.Ok((index, residual)) =>
                    let duplicate <- represented(located, index)
                    if abs(residual) > tolerance || duplicate then
                        return D.Err(T.TimeProblem(C.OffGrid))
                    else
                        place_samples[C0, n](rest, grid, tolerance, D.Cons((index, payload), located))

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
                        let found <- place_samples[C0, n](entries, grid, tolerance, D.Nil)
                        case found
                            D.Err(problem) =>
                                return D.Err(problem)
                            D.Ok(located) =>
                                let indices = for i : Fin n. int(i)
                                let samples <- traverse(indices, i -> sample_at(located, i))
                                let present <- traverse(indices, i -> represented(located, i))
                                let values = for i : Fin n. for j : Fin 1. samples[i]
                                let observed = for i : Fin n. for j : Fin 1. present[i]
                                let starts = for i : Fin n. int(i) == 0
                                series[C0, n, 1](grid, values, observed, starts, D.Nil)

define held_entries[P : Type](entries : D.List[T.Timed[P](T.Sampled)], end : Real) : D.Result[T.Problem, D.List[T.Timed[P](T.Interval)]] !{} =
    case entries
        D.Nil =>
            return D.Ok(D.Nil)
        D.Cons(T.Sample(time, payload), D.Nil) =>
            if time < end then
                return D.Ok(D.Cons(T.Held(time, end, payload), D.Nil))
            else
                return D.Err(T.InvalidInterval)
        D.Cons(T.Sample(time, payload), D.Cons(T.Sample(next, value), rest)) =>
            if time >= next then
                return D.Err(T.NonIncreasingSamples)
            else
                let tail <- held_entries[P](D.Cons(T.Sample(next, value), rest), end)
                case tail
                    D.Err(problem) =>
                        return D.Err(problem)
                    D.Ok(intervals) =>
                        return D.Ok(D.Cons(T.Held(time, next, payload), intervals))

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

define ordered(src : D.List[T.Timed[Real](T.Sampled)]) : Bool !{} =
    case src
        D.Cons(T.Sample(first, _), D.Cons(T.Sample(second, value), rest)) =>
            if first < second then
                ordered(D.Cons(T.Sample(second, value), rest))
            else
                return false
        _ =>
            return true

define interpolate_value(src : D.List[T.Timed[Real](T.Sampled)], time : Real) : Real !{} =
    case src
        D.Nil =>
            return 0.0
        D.Cons(T.Sample(_, value), D.Nil) =>
            return value
        D.Cons(T.Sample(a, x), D.Cons(T.Sample(b, y), rest)) =>
            if time <= b then
                return x + (y - x) * (time - a) / (b - a)
            else
                interpolate_value(D.Cons(T.Sample(b, y), rest), time)

export define interpolate[C0 : Type, n : Nat](source : T.Stream[Real, C0, T.Sampled], at : G.Times[C0, n]) : D.Result[T.Problem, Real[Fin n]] !{} =
    let valid <- T.validate[Real, C0, T.Sampled](source)
    case (valid, at)
        (D.Err(problem), _) =>
            return D.Err(problem)
        (D.Ok(T.Stream(clock, _, entries)), G.Times(reference, times)) =>
            let match <- C.same_metric[C0](clock, reference)
            let same <- C.same_run[C0, C0, C.Metric, C.Metric](clock, reference)
            let increasing <- ordered(entries)
            let first <- D.head[T.Timed[Real](T.Sampled)](entries)
            let last <- D.last[T.Timed[Real](T.Sampled)](entries)
            if not same then
                return D.Err(T.TimeProblem(C.WrongRun))
            else
                if not match then
                    return D.Err(T.TimeProblem(C.UnitMismatch))
                else
                    if not increasing then
                        return D.Err(T.NonIncreasingSamples)
                    else
                        case (first, last)
                            (D.Some(T.Sample(a, _)), D.Some(T.Sample(b, _))) =>
                                let size <- G.count[n]()
                                let in_span = for i : Fin n. int((a <= times[i]) && (times[i] <= b))
                                if sum(in_span) == size then
                                    let values <- traverse(times, time -> interpolate_value(entries, time))
                                    return D.Ok(values)
                                else
                                    return D.Err(T.OutsideSeries)
                            _ =>
                                return D.Err(T.OutsideSeries)

define segment_in[n : Nat](starts : Bool[Fin n], first : Int, last : Int) : Bool !{} =
    if first > last then
        return false
    else
        if starts[first] then
            return true
        else
            segment_in[n](starts, first + 1, last)

define restart_at[n : Nat](starts : Bool[Fin n], position : Int, base : Int, stride : Int) : Bool !{} =
    if position == 0 then
        return true
    else
        let end = base + position * stride
        segment_in[n](starts, end - stride + 1, end)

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
                        let indices = for i : Fin m. int(i)
                        let new_starts <- traverse(indices, i -> restart_at(starts, i, offset, stride))
                        let recorded <- D.append[Step](steps, D.Cons(Resampled(old_rate, rate, "decimate"), D.Nil))
                        series[C0, m, k](new_grid, new_values, new_observed, new_starts, recorded)

export define restrict[C0 : Type, n : Nat, k : Nat](source : Series[C0, n, k], keep : Bool[Fin n]) : Series[C0, n, k] !{} =
    case source
        Series(g, values, observed, starts, steps) =>
            let mask = for i : Fin n. for channel : Fin k. observed[i, channel] && keep[i]
            return Series(g, values, mask, starts, steps)
```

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
        (D.Ok(data), D.Ok(Series(_, _, mask, _, _))) =>
            let phases <- layout[Recording, 5, 1](data)
            let down <- decimate[Recording, 5, 3, 1](data, 2, 0)
            case down
                D.Ok(Series(_, values, _, new_starts, _)) =>
                    return phases.predecessor[0] == 0 && phases.predecessor[1] == 0 && phases.predecessor[2] == 1 && phases.predecessor[3] == 3 && phases.predecessor[4] == 3 && mask[0, 0] && mask[1, 0] && not mask[2, 0] && values[0, 0] == 1.0 && values[1, 0] == 3.0 && values[2, 0] == 5.0 && new_starts[2]
                D.Err(_) =>
                    return false
        _ =>
            return false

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

test "sample placement and decimation preserve missingness and restart boundaries" [numbers=float64] =
    expect series_tests()

test "held and interpolated values agree with their reconstructions" [numbers=float64] =
    expect reconstruction_tests()
```
