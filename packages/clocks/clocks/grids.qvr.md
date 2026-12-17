---
title: "Sampling grids and ordinal placements"
description: "Constant-rate sampling grids with exact rational rates, nearest-sample lookup, and subgrid tests, plus tables placing ordinal ticks at metric times."
---

This module gives two ways of assigning times to integers. A *grid* assigns them at a constant rate, as an amplifier or a scanner does. A *placement* assigns them from a table, as when each word of a sentence has its own onset.

A grid with origin $t_0$, rate $p/q$ in samples per clock unit, and $n$ positions has the times

$$t_i = t_0 + \frac{q}{p}\,i, \qquad 0 \leq i < n.$$

The rate is a pair of positive integers, so that relations between rates, such as whether one sampling rate divides another, can be decided exactly. A grid is only a schedule. The values sampled on it, including those that are missing, belong to a [series](https://github.com/quivers-dev/timeseries/blob/main/packages/timecourse/timecourse/series.qvr.md).

## Definitions

```qvr
import clocks as C
import std.data as D

export record Rate {numerator : Int, denominator : Int}

export family Grid[C0 : Type, n : Nat] : Type
    constructor Grid : C.Clock[C0](C.Metric) * Real * Rate -> Grid[C0, n]

export family Times[C0 : Type, n : Nat] : Type
    constructor Times : C.Clock[C0](C.Metric) * Real[Fin n] -> Times[C0, n]

export family Placement[V : Type, C0 : Type] : Type
    constructor Placement : C.Clock[V](C.Ordinal) * C.Clock[C0](C.Metric) * D.List[Int * Real] -> Placement[V, C0]

export define count[n : Nat]() : Int !{} =
    let ones = for i : Fin n. 1
    return sum(ones)
```

## Grids

`grid` checks the origin, the unit, and the rate. `times` returns all of the sample times, and `channel_times` adds an offset to each channel's times, as when a multiplexer samples channels one after another.

```qvr
define gcd(a : Int, b : Int) : Int !{} =
    if b == 0 then
        return a
    else
        gcd(b, a % b)

define valid_rate(rate : Rate) : Bool !{} =
    return rate.numerator > 0 && rate.denominator > 0

export define grid[C0 : Type, n : Nat](clock : C.Clock[C0](C.Metric), origin : Real, rate : Rate) : D.Result[C.Problem, Grid[C0, n]] !{} =
    let is_finite <- C.finite(origin)
    let seconds <- C.seconds_per_unit[C0](clock)
    let unit_finite <- C.finite(seconds)
    let valid <- valid_rate(rate)
    if is_finite && unit_finite && seconds > 0.0 && valid then
        return D.Ok(Grid[C0, n](clock, origin, rate))
    else
        return D.Err(C.OffGrid)

export define times[C0 : Type, n : Nat](g : Grid[C0, n]) : Times[C0, n] !{} =
    case g
        Grid(clock, origin, rate) =>
            let period = real(rate.denominator) / real(rate.numerator)
            let values = for i : Fin n. origin + period * real(i)
            return Times(clock, values)

export define channel_times[C0 : Type, n : Nat, k : Nat](g : Grid[C0, n], offsets : Real[Fin k]) : Real[Fin n, Fin k] !{} =
    let schedule <- times[C0, n](g)
    case schedule
        Times(_, t) =>
            return for i : Fin n. for channel : Fin k. t[i] + offsets[channel]
```

## Nearest samples

`nearest` returns the index $i$ of the sample closest to a time $t$, together with the signed residual $t - t_i$ in clock units. A caller can thus apply its own tolerance. A time whose nearest position falls outside the grid is refused.

```qvr
export define nearest[C0 : Type, n : Nat](g : Grid[C0, n], time : Real) : D.Result[C.Problem, Int * Real] !{} =
    case g
        Grid(clock, origin, rate) =>
            let checked <- grid[C0, n](clock, origin, rate)
            let finite <- C.finite(time)
            let size <- count[n]()
            case checked
                D.Err(problem) =>
                    return D.Err(problem)
                D.Ok(_) =>
                    if not finite || size == 0 then
                        return D.Err(C.OffGrid)
                    else
                        let period = real(rate.denominator) / real(rate.numerator)
                        let position = round((time - origin) / period)
                        if position < 0.0 || position >= real(size) then
                            return D.Err(C.OffGrid)
                        else
                            let sample = origin + position * period
                            return D.Ok((int(position), time - sample))
```

## Subgrids

Let a fine grid have rate $p/q$ and a coarse grid rate $p'/q'$. Every sample of the coarse grid is a sample of the fine one when, first, the ratio of the rates

$$m = \frac{p/q}{p'/q'}$$

is an integer; second, the coarse origin falls on a fine sample $r$, up to the given tolerance; and third, the last coarse sample, at fine index $r + (n' - 1)\,m$, lies inside the fine grid. `ratio` reduces $m$ to lowest terms in integer arithmetic, and `subgrid` returns the stride $m$ and the first index $r$.

```qvr
export define ratio(from_rate : Rate, to_rate : Rate) : Int * Int !{} =
    let p <- gcd(to_rate.numerator, from_rate.numerator)
    let q <- gcd(from_rate.denominator, to_rate.denominator)
    let numerator = (to_rate.numerator / p) * (from_rate.denominator / q)
    let denominator = (from_rate.numerator / p) * (to_rate.denominator / q)
    let common <- gcd(numerator, denominator)
    return (numerator / common, denominator / common)

export define subgrid[C0 : Type, n : Nat, m : Nat](fine : Grid[C0, n], coarse : Grid[C0, m], tolerance : Real) : D.Result[C.Problem, Int * Int] !{} =
    case (fine, coarse)
        (Grid(a, origin_a, fast), Grid(b, origin_b, slow)) =>
            let fine_valid <- grid[C0, n](a, origin_a, fast)
            let coarse_valid <- grid[C0, m](b, origin_b, slow)
            let run <- C.same_run[C0, C0, C.Metric, C.Metric](a, b)
            let matches <- C.same_metric[C0](a, b)
            let finite <- C.finite(tolerance)
            if not run then
                return D.Err(C.WrongRun)
            else
                case (fine_valid, coarse_valid)
                    (D.Ok(_), D.Ok(_)) =>
                        let rate <- ratio(slow, fast)
                        let offset <- nearest[C0, n](fine, origin_b)
                        let fine_count <- count[n]()
                        let coarse_count <- count[m]()
                        case (rate, offset)
                            ((stride, 1), D.Ok((first, residual))) =>
                                let last = first + (coarse_count - 1) * stride
                                let aligned = abs(residual) <= tolerance
                                let within = last < fine_count
                                if matches && finite && tolerance >= 0.0 && aligned && within then
                                    return D.Ok((stride, first))
                                else
                                    return D.Err(C.NotSubclock)
                            _ =>
                                return D.Err(C.NotSubclock)
                    _ =>
                        return D.Err(C.OffGrid)
```

## Placements

A placement $\pi$ maps the ticks of an ordinal clock to times on a metric clock in the same run. It is a finite table in which both the ticks and the times increase strictly, so $\pi$ preserves order. `placed` looks up a tick and reports `UnknownTick` for one that the table omits.

```qvr
define valid_table(table : D.List[Int * Real], previous : D.Option[Int * Real]) : Bool !{} =
    case table
        D.Nil =>
            return true
        D.Cons((tick, time), rest) =>
            let finite <- C.finite(time)
            let ordered <- after(previous, tick, time)
            if finite && ordered then
                valid_table(rest, D.Some((tick, time)))
            else
                return false

define after(previous : D.Option[Int * Real], tick : Int, time : Real) : Bool !{} =
    case previous
        D.None =>
            return true
        D.Some((last, earlier)) =>
            return last < tick && earlier < time

export define placement[V : Type, C0 : Type](ticks : C.Clock[V](C.Ordinal), clock : C.Clock[C0](C.Metric), table : D.List[Int * Real]) : D.Result[C.Problem, Placement[V, C0]] !{} =
    let same <- C.same_run[V, C0, C.Ordinal, C.Metric](ticks, clock)
    let seconds <- C.seconds_per_unit[C0](clock)
    let finite <- C.finite(seconds)
    let valid <- valid_table(table, D.None)
    if not same then
        return D.Err(C.WrongRun)
    else
        if finite && seconds > 0.0 && valid then
            return D.Ok(Placement(ticks, clock, table))
        else
            return D.Err(C.InvalidTime)

export define placement_clock[V : Type, C0 : Type](p : Placement[V, C0]) : C.Clock[C0](C.Metric) !{} =
    case p
        Placement(_, clock, _) =>
            return clock

define lookup(table : D.List[Int * Real], tick : Int) : D.Result[C.Problem, Real] !{} =
    case table
        D.Nil =>
            return D.Err(C.UnknownTick)
        D.Cons((index, time), rest) =>
            if tick == index then
                return D.Ok(time)
            else
                if tick < index then
                    return D.Err(C.UnknownTick)
                else
                    lookup(rest, tick)

export define placed[V : Type, C0 : Type](p : Placement[V, C0], tick : C.Tick[V]) : D.Result[C.Problem, Real] !{} =
    case p
        Placement(_, _, table) =>
            let index <- C.tick_index[V](tick)
            lookup(table, index)
```

Durations determine a placement when the ticks follow one another without gaps. For a start time $t_0$ and positive durations $d_0, \ldots, d_{n-1}$, `cumulative` sets

$$\pi(i) = t_0 + \sum_{j < i} d_j.$$

```qvr
define duration_table[n : Nat](durations : Real[Fin n], index : Int, size : Int, time : Real) : D.Result[C.Problem, D.List[Int * Real]] !{} =
    if index == size then
        return D.Ok(D.Nil)
    else
        let duration = durations[index]
        let valid <- C.finite(duration)
        if valid && duration > 0.0 then
            let remaining <- duration_table[n](durations, index + 1, size, time + duration)
            case remaining
                D.Ok(table) =>
                    return D.Ok(D.Cons((index, time), table))
                D.Err(problem) =>
                    return D.Err(problem)
        else
            return D.Err(C.InvalidTime)

export define cumulative[V : Type, C0 : Type, n : Nat](ticks : C.Clock[V](C.Ordinal), clock : C.Clock[C0](C.Metric), start : Real, durations : Real[Fin n]) : D.Result[C.Problem, Placement[V, C0]] !{} =
    let size <- count[n]()
    let finite <- C.finite(start)
    if not finite then
        return D.Err(C.InvalidTime)
    else
        let table <- duration_table[n](durations, 0, size, start)
        case table
            D.Ok(values) =>
                placement[V, C0](ticks, clock, values)
            D.Err(problem) =>
                return D.Err(problem)
```

## Examples

The first test finds a 20 Hz grid inside a 500 Hz grid, with a stride of 25, and refuses to find a 300 Hz grid inside a 1000 Hz grid, since the ratio $10/3$ is not an integer. The second places three words by their durations and looks up a fourth, which has no time.

```qvr
family Recording : Type
    constructor Recording : Recording
family Word : Type
    constructor Word : Word

define grid_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let rate20 : Rate = {numerator = 20, denominator = 1}
    let rate500 : Rate = {numerator = 500, denominator = 1}
    let rate1000 : Rate = {numerator = 1000, denominator = 1}
    let rate300 : Rate = {numerator = 300, denominator = 1}
    let g <- grid[Recording, 10](clock, 0.0, rate20)
    let fast <- grid[Recording, 500](clock, 0.0, rate500)
    let faster <- grid[Recording, 1000](clock, 0.0, rate1000)
    let odd <- grid[Recording, 20](clock, 0.0, rate300)
    case (g, fast, faster, odd)
        (D.Ok(slow), D.Ok(a), D.Ok(b), D.Ok(c)) =>
            let grid_ok <- subgrid[Recording, 500, 10](a, slow, 1.0e-12)
            let refused <- subgrid[Recording, 1000, 20](b, c, 1.0e-12)
            let near <- nearest[Recording, 10](slow, 0.26)
            let rate <- ratio(rate1000, rate300)
            let schedule <- times[Recording, 10](Grid[Recording, 10](clock, 20.0, rate20))
            case (grid_ok, refused, near, rate, schedule)
                (D.Ok((25, 0)), D.Err(C.NotSubclock), D.Ok((5, residual)), (3, 10), Times(_, readings)) =>
                    return abs(residual - 0.01) < 1.0e-12 && abs(readings[3] - 20.15) < 1.0e-12
                _ =>
                    return false
        _ =>
            return false

define placement_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let ticks = C.OrdinalClock(Word, run, "words")
    let p <- cumulative[Word, Recording, 3](ticks, clock, 1.0, [0.3, 0.2, 0.4])
    case p
        D.Ok(placed_words) =>
            let first <- placed[Word, Recording](placed_words, C.Tick[Word](0))
            let second <- placed[Word, Recording](placed_words, C.Tick[Word](1))
            let third <- placed[Word, Recording](placed_words, C.Tick[Word](2))
            let missing <- placed[Word, Recording](placed_words, C.Tick[Word](3))
            case (first, second, third, missing)
                (D.Ok(a), D.Ok(b), D.Ok(c), D.Err(C.UnknownTick)) =>
                    return abs(a - 1.0) < 1.0e-12 && abs(b - 1.3) < 1.0e-12 && abs(c - 1.5) < 1.0e-12
                _ =>
                    return false
        _ =>
            return false

test "grid positions, rate quotients, and subgrid offsets" [numbers=float64] =
    expect grid_tests()

test "cumulative ordinal placement rejects unobserved ticks" [numbers=float64] =
    expect placement_tests()
```
