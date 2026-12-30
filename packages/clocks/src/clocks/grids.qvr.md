---
title: "Sampling grids and ordinal placements"
description: "Constant-rate sampling grids with exact rational rates, nearest-sample lookup, and subgrid tests, plus tables placing ordinal ticks at metric times."
---

A recording identifies its samples, and a stimulus its words, by integers, and an analysis needs the time on a metric clock at which sample 3 was taken or word 3 began. This module gives one construction for each case. A grid assigns times at a constant rate, as an amplifier or a scanner does. A placement assigns them from a table, as when each word of a sentence has its own onset.

A grid with origin $t_0$, rate $p/q$ in samples per clock unit, and $n$ positions has the times

$$t_i = t_0 + \frac{q}{p}\,i, \qquad 0 \leq i < n.$$

The rate is a pair of positive integers $p$ and $q$, so that relations between rates, such as whether one sampling rate divides another, can be decided exactly. A grid is a schedule and holds no data: the values sampled on it, including those that are missing, belong to a [series](../../../timecourse/src/timecourse/series.qvr.md).

## Definitions

The declarations below give the rate record, the grid with its length $n$ in its type, a vector of times on a named clock, and the placement. `count` returns a static length $n$ as an integer.

```qvr
import clocks as C
import std.data as D
import std.math as Math

export record Rate {numerator : Int, denominator : Int}

export family Grid[C0 : Type, n : Nat] : Type
    constructor Grid : C.Clock[C0](C.Metric), Real, Rate -> Grid[C0, n]

export family Times[C0 : Type, n : Nat] : Type
    constructor Times : C.Clock[C0](C.Metric), Real[Fin n] -> Times[C0, n]

export family Placement[V : Type, C0 : Type] : Type
    constructor Placement[m : Nat] : C.Clock[V](C.Ordinal), C.Clock[C0](C.Metric), Int[Fin m], Real[Fin m] -> Placement[V, C0]

export define count[n : Nat]() : Int !{} =
    let ones = for i : Fin n. 1
    return sum(ones)
```

## Grids

`grid` returns a grid when the origin is finite, the unit of the clock is finite and positive, and both terms of the rate are positive, and it returns `OffGrid` otherwise. It accepts a grid of length zero. `times` returns the $n$ sample times of the display above, computing the period $q/p$ once in floating point and multiplying it by each index. `channel_times` adds a per-channel offset to every sample time, giving an $n$ by $k$ array, as when a multiplexer samples $k$ channels one after another.

The block also defines the private function `gcd`, which `ratio` in the section on subgrids uses to reduce a quotient of rates. It is Euclid's algorithm, written as a recursion on its second argument, which decreases at each step. By [Lamé's theorem](https://en.wikipedia.org/wiki/Lam%C3%A9%27s_theorem), the recursion takes at most five times as many steps as the smaller argument has decimal digits.

```qvr
# Euclid's algorithm, a recursion on the decreasing second argument. By Lamé's
# theorem it takes at most five times as many steps as the smaller argument has
# decimal digits.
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
            let values = for i : Fin n. origin + period * real(int(i))
            return Times(clock, values)

export define channel_times[C0 : Type, n : Nat, k : Nat](g : Grid[C0, n], offsets : Real[Fin k]) : Real[Fin n, Fin k] !{} =
    let schedule <- times[C0, n](g)
    case schedule
        Times(_, t) =>
            return for i : Fin n. for channel : Fin k. t[i] + offsets[channel]
```

## Nearest samples

`nearest` returns the index $i$ of the sample closest to a time $t$, together with the signed residual $t - t_i$ in clock units, so that a caller can apply its own tolerance to the residual. The index is $(t - t_0)\,p/q$ rounded by the builtin `round`, which also decides a time that falls halfway between two samples.

The function returns `OffGrid` when the grid fails the checks of `grid`, when the time is not finite, when the grid is empty, or when the rounded index is negative or at least $n$. A time within half a period before the first sample or after the last thus still has a nearest sample, and a time farther out does not.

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

Let a fine grid have rate $p/q$ and length $n$, and a coarse grid rate $p'/q'$ and length $n'$. Every sample of the coarse grid is a sample of the fine one when three conditions hold. First, the ratio of the rates

$$m = \frac{p/q}{p'/q'}$$

is an integer. Second, the coarse origin falls on a fine sample $r$, up to the given tolerance. Third, the last coarse sample, at fine index $r + (n' - 1)\,m$, lies inside the fine grid.

`ratio(from_rate, to_rate)` returns the quotient of the second rate by the first as a numerator and a denominator in lowest terms, computed in integer arithmetic, so that `ratio` of the coarse and the fine rate is $m$. `subgrid` returns the stride $m$ and the first index $r$ when the three conditions hold, with the tolerance read in units of the shared clock and compared with the residual that `nearest` returns.

The failures of `subgrid` are ordered. Grids in different runs give `WrongRun`, and a grid that fails the checks of `grid` then gives `OffGrid`. Every other failure is `NotSubclock`: clocks with different units, a ratio that is not an integer, a coarse origin with no nearest fine sample or one farther away than the tolerance, a last coarse sample beyond the fine grid, and a tolerance that is negative or not finite.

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

A placement $\pi$ maps the ticks of an ordinal clock to times on a metric clock in the same run. It is a finite table of $m$ ticks and their times, held as two columns, in which both the ticks and the times increase strictly, so that $\pi$ preserves order. The table holds its own number of rows, and so a placement of any length has the one type `Placement[V, C0]`.

`placement` checks every adjacent pair of rows in one pass. It returns `WrongRun` when the two clocks belong to different runs, and `InvalidTime` when the unit of the metric clock is not finite and positive, when a time is not finite, or when the ticks or the times fail to increase. `placement_clock` returns the metric clock. `placed` looks up a tick by comparing it with every row and returns `UnknownTick` for a tick that the table omits.

```qvr
define valid_table[m : Nat](ticks : Int[Fin m], times : Real[Fin m]) : Bool !{} =
    let bound <- Math.inf()
    let finite = for i : Fin m. int(-bound < times[i] && times[i] < bound)
    let ordered = for i : Fin m. int(int(i) == 0 || (ticks[max(int(i) - 1, 0)] < ticks[i] && times[max(int(i) - 1, 0)] < times[i]))
    let size <- count[m]()
    return sum(finite) == size && sum(ordered) == size

export define placement[V : Type, C0 : Type, m : Nat](ticks : C.Clock[V](C.Ordinal), clock : C.Clock[C0](C.Metric), positions : Int[Fin m], times : Real[Fin m]) : D.Result[C.Problem, Placement[V, C0]] !{} =
    let same <- C.same_run[V, C0, C.Ordinal, C.Metric](ticks, clock)
    let seconds <- C.seconds_per_unit[C0](clock)
    let finite <- C.finite(seconds)
    let valid <- valid_table[m](positions, times)
    if not same then
        return D.Err(C.WrongRun)
    else
        if finite && seconds > 0.0 && valid then
            return D.Ok(Placement(ticks, clock, positions, times))
        else
            return D.Err(C.InvalidTime)

export define placement_clock[V : Type, C0 : Type](p : Placement[V, C0]) : C.Clock[C0](C.Metric) !{} =
    case p
        Placement(_, clock, _, _) =>
            return clock

export define placed[V : Type, C0 : Type](p : Placement[V, C0], tick : C.Tick[V]) : D.Result[C.Problem, Real] !{} =
    let index <- C.tick_index[V](tick)
    case p
        Placement[m](_, _, positions, times) =>
            let rows = for i : Fin m. positions[i] == index
            if sum(for i : Fin m. int(rows[i])) == 0 then
                return D.Err(C.UnknownTick)
            else
                return D.Ok(sum(for i : Fin m. select(rows[i], times[i], 0.0)))
```

Durations determine a placement when the ticks follow one another without gaps. For a start time $t_0$ and positive durations $d_0, \ldots, d_{n-1}$, `cumulative` numbers the ticks from zero and sets

$$\pi(i) = t_0 + \sum_{j < i} d_j.$$

A `scan` accumulates the durations from $t_0$, adding them in order, and row $i$ of the table takes the running time before duration $i$. The last duration is thus checked but contributes to no time. `cumulative` returns `InvalidTime` when the start is not finite or a duration is not positive and finite, and the table it builds passes through the checks of `placement`.

```qvr
export define cumulative[V : Type, C0 : Type, n : Nat](ticks : C.Clock[V](C.Ordinal), clock : C.Clock[C0](C.Metric), start : Real, durations : Real[Fin n]) : D.Result[C.Problem, Placement[V, C0]] !{} =
    let size <- count[n]()
    let finite <- C.finite(start)
    let bound <- Math.inf()
    let positive = for i : Fin n. int(durations[i] > 0.0 && durations[i] < bound)
    if not finite || sum(positive) != size then
        return D.Err(C.InvalidTime)
    else
        let ends = scan(durations, start, time -> duration -> time + duration)
        let times = for i : Fin n. select(int(i) == 0, start, ends[max(int(i) - 1, 0)])
        let positions = for i : Fin n. int(i)
        placement[V, C0, n](ticks, clock, positions, times)
```

## Examples

The block below has five tests, which we describe in the order in which their functions are defined. The first finds a 20 Hz grid of ten samples inside a 500 Hz grid of 500 samples, with a stride of 25 and a first index of zero. It refuses to find a 300 Hz grid inside a 1000 Hz grid with `NotSubclock`, since the ratio $10/3$ is not an integer, and it checks that `ratio` of the 1000 Hz and the 300 Hz rate is the pair $(3, 10)$. The same test checks that the time $0.26$ is nearest to sample 5 of the 20 Hz grid with a residual of $0.01$, and that sample 3 of a 20 Hz grid with origin $20$ falls at $20.15$, both to within $10^{-12}$.

The second test places three words by their durations $0.3$, $0.2$, and $0.4$ from a start of $1$, checks their times $1.0$, $1.3$, and $1.5$ to within $10^{-12}$, and checks that a fourth tick gives `UnknownTick`.

The third test checks the end of the grid. On the 20 Hz grid of ten samples from $0$, the time $0.47$ is nearest to sample 9 with a residual of $0.02$, while $0.48$ and $0.5$, which round to index 10, and $-0.03$, which rounds to $-1$, are `OffGrid`.

The fourth test moves the origin of the 20 Hz grid to $0.0005$. The grid is refused as a subgrid at a tolerance of $10^{-12}$ and at a tolerance of $-1$, and it is accepted at $0.001$ with a stride of 25 and a first index of zero. Twenty coarse samples fit inside the fine grid and twenty-one run past its end. The same test checks that `channel_times` with channel offsets of $0$ and $0.001$ gives $0.101$ at row 2 of channel 1 and $0.05$ at row 1 of channel 0.

The fifth test requires a placement table whose ticks or times are out of order to be refused with `InvalidTime`. With the ticks $0, 2, 5$, it places tick 5 at $3.0$ and refuses tick 1 with `UnknownTick`.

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

define end_of_grid() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let rate20 : Rate = {numerator = 20, denominator = 1}
    let g : Grid[Recording, 10] = Grid[Recording, 10](clock, 0.0, rate20)
    let last <- nearest[Recording, 10](g, 0.47)
    let past <- nearest[Recording, 10](g, 0.48)
    let beyond <- nearest[Recording, 10](g, 0.5)
    let before <- nearest[Recording, 10](g, -0.03)
    case (last, past, beyond, before)
        (D.Ok((9, residual)), D.Err(C.OffGrid), D.Err(C.OffGrid), D.Err(C.OffGrid)) =>
            return abs(residual - 0.02) < 1.0e-12
        _ =>
            return false

test "a time that rounds to the index one past the last sample is off the grid" [numbers=float64] =
    expect end_of_grid()

test "grid positions, rate quotients, and subgrid offsets" [numbers=float64] =
    expect grid_tests()

test "cumulative ordinal placement rejects unobserved ticks" [numbers=float64] =
    expect placement_tests()

define alignment_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let rate20 : Rate = {numerator = 20, denominator = 1}
    let rate500 : Rate = {numerator = 500, denominator = 1}
    let fine = Grid[Recording, 500](clock, 0.0, rate500)
    let shifted = Grid[Recording, 10](clock, 0.0005, rate20)
    let fits = Grid[Recording, 20](clock, 0.0, rate20)
    let overruns = Grid[Recording, 21](clock, 0.0, rate20)
    let strict <- subgrid[Recording, 500, 10](fine, shifted, 1.0e-12)
    let tolerant <- subgrid[Recording, 500, 10](fine, shifted, 0.001)
    let negative <- subgrid[Recording, 500, 10](fine, shifted, -1.0)
    let inside <- subgrid[Recording, 500, 20](fine, fits, 1.0e-12)
    let beyond <- subgrid[Recording, 500, 21](fine, overruns, 1.0e-12)
    let channels <- channel_times[Recording, 3, 2](Grid[Recording, 3](clock, 0.0, rate20), [0.0, 0.001])
    case (strict, tolerant, negative, inside, beyond)
        (D.Err(C.NotSubclock), D.Ok((25, 0)), D.Err(C.NotSubclock), D.Ok((25, 0)), D.Err(C.NotSubclock)) =>
            return abs(channels[2, 1] - 0.101) < 1.0e-12 && abs(channels[1, 0] - 0.05) < 1.0e-12
        _ =>
            return false

test "subgrids respect the origin tolerance and the end of the fine grid" [numbers=float64] =
    expect alignment_tests()

define table_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Recording, run, "recording", 1.0)
    let ticks = C.OrdinalClock(Word, run, "words")
    let unordered_ticks <- placement[Word, Recording, 3](ticks, clock, [0, 2, 1], [1.0, 2.0, 3.0])
    let unordered_times <- placement[Word, Recording, 3](ticks, clock, [0, 1, 2], [1.0, 3.0, 2.0])
    let ordered <- placement[Word, Recording, 3](ticks, clock, [0, 2, 5], [1.0, 2.0, 3.0])
    case (unordered_ticks, unordered_times, ordered)
        (D.Err(C.InvalidTime), D.Err(C.InvalidTime), D.Ok(table)) =>
            let found <- placed[Word, Recording](table, C.Tick[Word](5))
            let gap <- placed[Word, Recording](table, C.Tick[Word](1))
            case (found, gap)
                (D.Ok(time), D.Err(C.UnknownTick)) =>
                    return time == 3.0
                _ =>
                    return false
        _ =>
            return false

test "a placement table refuses rows out of order" [numbers=float64] =
    expect table_tests()
```

## Laws

`ratio` gives the quotient of two rates as a reduced fraction with a positive denominator. The property below checks, for three rates $r_1$, $r_2$, and $r_3$, that `ratio` of $r_1$ and $r_3$ is reduced, has a positive denominator, and equals $r_3 / r_1$. It also checks that quotients multiply along the chain, so that `ratio` of $r_1$ and $r_3$ is the product of `ratio` of $r_1$ and $r_2$ and `ratio` of $r_2$ and $r_3$.

Since the rates are ratios of integers, the property runs under exact arithmetic and compares the cross-multiplied integers without a tolerance. It runs at three values of the first numerator and two of each other term (96 assignments).

```qvr
define ratios_compose(a : Int, b : Int, c : Int, d : Int, e : Int, f : Int) : Bool !{} =
    let first : Rate = {numerator = a, denominator = b}
    let second : Rate = {numerator = c, denominator = d}
    let third : Rate = {numerator = e, denominator = f}
    let (p, q) <- ratio(first, second)
    let (r, s) <- ratio(second, third)
    let (u, v) <- ratio(first, third)
    let reduced <- gcd(u, v)
    return p * r * v == u * q * s && reduced == 1 && v > 0 && u * a * f == v * e * b

property "rate quotients are reduced and multiply along a chain of rates" [numbers=exact] forall (a : Int in [1, 6, 1000], b : Int in [1, 4], c : Int in [3, 250], d : Int in [1, 9], e : Int in [2, 500], f : Int in [1, 3]) =
    expect ratios_compose(a, b, c, d, e, f)
```
