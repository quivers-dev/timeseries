---
title: "Clock synchronization"
description: "Estimates a clock map from shared events by least squares or repeated medians, or from recorded offsets and drift."
---

Two clocks in one run are related by events that both of them record, such as a trigger pulse that the presentation computer sends and the amplifier receives. This module estimates a [clock map](maps.qvr.md) from such *synchronization pairs* $(x_i, y_i)$, where $x_i$ and $y_i$ are the source and target readings of event $i$, and constructs one from a recorded offset and drift.

Estimation has two steps. A fitting function returns a slope, an intercept, and a summary of the residuals $r_i = y_i - (a x_i + b)$, namely their standard deviation and their largest absolute value. `fitted` then turns the coefficients into a clock map, which requires a positive slope and two clocks from one run.

```qvr
import clocks as C
import clocks.grids as G
import clocks.maps as M
import std.data as D
import std.math as Math

export record Fit {scale : Real, offset : Real, residual_sd : Real, worst : Real}

define finite_vector[n : Nat](x : Real[Fin n]) : Bool !{} =
    let count <- G.count[n]()
    return sum(int(x - x == 0.0)) == count

define summarize[n : Nat](x : Real[Fin n], y : Real[Fin n], scale : Real, offset : Real) : D.Result[C.Problem, Fit] !{} =
    if scale - scale != 0.0 || offset - offset != 0.0 then
        return D.Err(C.InvalidTime)
    else
        let residuals = y - (scale * x + offset)
        let center = mean(residuals)
        let shifted = residuals - center
        let variance = mean(shifted * shifted)
        let worst = max(abs(residuals))
        if variance == 0.0 then
            return D.Ok({scale = scale, offset = offset, residual_sd = 0.0, worst = worst})
        else
            return D.Ok({scale = scale, offset = offset, residual_sd = sqrt(variance), worst = worst})
```

## Least squares

The least-squares coefficients are

$$a = \frac{\sum_i (x_i - \bar x)(y_i - \bar y)}{\sum_i (x_i - \bar x)^2}, \qquad b = \bar y - a \bar x.$$

They exist when at least two source readings differ. A single badly timed event can move them arbitrarily far.

```qvr
export define least_squares[n : Nat](x : Real[Fin n], y : Real[Fin n]) : D.Result[C.Problem, Fit] !{} =
    let size <- G.count[n]()
    let valid_x <- finite_vector[n](x)
    let valid_y <- finite_vector[n](y)
    if size < 2 then
        return D.Err(C.TooFewPairs)
    else
        if not valid_x || not valid_y then
            return D.Err(C.InvalidTime)
        else
            let mean_x = mean(x)
            let mean_y = mean(y)
            let centered_x = x - mean_x
            let centered_y = y - mean_y
            let spread = sum(centered_x * centered_x)
            if spread == 0.0 then
                return D.Err(C.TooFewPairs)
            else
                let scale = sum(centered_x * centered_y) / spread
                let offset = mean_y - scale * mean_x
                summarize[n](x, y, scale, offset)
```

## Repeated medians

The repeated median of [Siegel (1982)](https://doi.org/10.1093/biomet/69.1.242) tolerates gross errors in up to about half of the pairs. It takes the median slope from each point to the others and then the median of those:

$$a = \operatorname*{med}_i\ \operatorname*{med}_{j\,:\,x_j \neq x_i} \frac{y_j - y_i}{x_j - x_i}, \qquad b = \operatorname*{med}_i\,(y_i - a x_i).$$

Pairs with equal source readings have no slope and are left out of the inner median. A median of an even number of values averages the two central ones.

```qvr
# The axis builtin `median` has no exact rational evaluation, and a perfect fit must preserve exact readings.
define sorted_median[n : Nat](entries : Real[Fin n], size : Int) : Real !{} =
    return 0.5 * entries[(size - 1) / 2] + 0.5 * entries[size / 2]

export define repeated_median[n : Nat](x : Real[Fin n], y : Real[Fin n]) : D.Result[C.Problem, Fit] !{} =
    let size <- G.count[n]()
    let valid_x <- finite_vector[n](x)
    let valid_y <- finite_vector[n](y)
    if size < 2 then
        return D.Err(C.TooFewPairs)
    else
        if not valid_x || not valid_y then
            return D.Err(C.InvalidTime)
        else
            if max(x) == min(x) then
                return D.Err(C.TooFewPairs)
            else
                let medians = pairwise_slope_medians(x, y)
                let scale <- sorted_median[n](sort(medians), size)
                let offset <- sorted_median[n](sort(y - scale * x), size)
                summarize[n](x, y, scale, offset)
```

## From a fit to a clock map

`fitted` builds the affine map with the fitted coefficients, checking them against an optional bound on drift.

```qvr
export define fitted[C0 : Type, C1 : Type](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), fit : Fit, drift_bound : D.Option[Real]) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    M.affine[C0, C1](source, target, fit.scale, fit.offset, drift_bound)
```

## Recorded offsets and drift

Some formats record the relation between two clocks as an offset. The [XDF specification](https://github.com/sccn/xdf/wiki/Specifications#clockoffset-chunk), for instance, gives offsets $o_i$ measured at source readings $x_i$, to be added to the stream's timestamps. Each offset yields the pair $(x_i, x_i + o_i)$, to which `from_offsets` fits a line. Both clocks must use the same unit for this sum to be a target reading.

The [Layers acquisition lexicon](https://docs.layers.pub/lexicons/acquisition/#stream) instead gives one offset $o$ in nanoseconds and one drift $d$ in parts per billion. If the stream's unit is $u$ seconds and the session's $v$ seconds, the map has coefficients

$$a = (1 + 10^{-9} d)\,\frac{u}{v}, \qquad b = \frac{10^{-9}\, o}{v}.$$

```qvr
export define from_offsets[C0 : Type, C1 : Type, n : Nat](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), collected : Real[Fin n], offsets : Real[Fin n], drift_bound : D.Option[Real]) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    let fit <- least_squares[n](collected, collected + offsets)
    case fit
        D.Ok(value) =>
            fitted[C0, C1](source, target, value, drift_bound)
        D.Err(problem) =>
            return D.Err(problem)

export define from_drift[C0 : Type, C1 : Type](stream : C.Clock[C0](C.Metric), session : C.Clock[C1](C.Metric), offset_nanos : Int, drift_ppb : Int) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    let stream_seconds <- C.seconds_per_unit[C0](stream)
    let session_seconds <- C.seconds_per_unit[C1](session)
    let scale = (1.0 + 1.0e-9 * real(drift_ppb)) * stream_seconds / session_seconds
    let offset = 1.0e-9 * real(offset_nanos) / session_seconds
    M.affine[C0, C1](stream, session, scale, offset, D.None)
```

## Fitting segments separately

When a device is restarted or corrected during a run, one line does not describe the whole of it. `segmentwise` takes a mask that marks the first pair of each segment, fits each segment by least squares, and uses the fitted values at the segment's first and last readings as knots. The map between two segments interpolates from the end of one to the start of the next. If the fitted knots do not increase, including across a join, the map is refused.

The segments are numbered by a cumulative sum of the start mask, in which the first pair always starts a segment. Segment sums of the readings, their squares and their products then give every segment's coefficients at once, and segment minima and maxima of the row positions give its first and last rows. A segment with fewer than two pairs, or with a single source reading, is refused with `TooFewPairs`. The knots fill the first $2S$ rows of two columns of capacity $2n$, for $S$ segments.

```qvr
export define segmentwise[C0 : Type, C1 : Type, n : Nat](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), x : Real[Fin n], y : Real[Fin n], segment_start : Bool[Fin n], drift_bound : D.Option[Real]) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    let size <- G.count[n]()
    let valid_x <- finite_vector[n](x)
    let valid_y <- finite_vector[n](y)
    if not valid_x || not valid_y then
        return D.Err(C.InvalidTime)
    else
        if size < 2 then
            return D.Err(C.TooFewPairs)
        else
            let starts = cumsum(for i : Fin n. real(int(int(i) == 0 || segment_start[i])))
            let ids = for i : Fin n. int(starts[i]) - 1
            let segments = int(starts[size - 1])
            let counts = segment_sum(for i : Fin n. 1.0, ids, count=n)
            let present = for s : Fin n. counts[s] > 0.0
            let divisor = for s : Fin n. max(counts[s], 1.0)
            let mean_x = segment_sum(x, ids, count=n) / divisor
            let mean_y = segment_sum(y, ids, count=n) / divisor
            let dx = for i : Fin n. x[i] - mean_x[ids[i]]
            let dy = for i : Fin n. y[i] - mean_y[ids[i]]
            let spread = segment_sum(dx * dx, ids, count=n)
            let cross = segment_sum(dx * dy, ids, count=n)
            let refused = for s : Fin n. int(present[s] && (counts[s] < 2.0 || spread[s] == 0.0))
            if sum(refused) > 0 then
                return D.Err(C.TooFewPairs)
            else
                let positions = for i : Fin n. real(i)
                let firsts = segment_min(positions, ids, count=n)
                let lasts = segment_max(positions, ids, count=n)
                let slope = for s : Fin n. select(present[s], cross[s] / select(present[s], spread[s], 1.0), 0.0)
                let intercept = for s : Fin n. mean_y[s] - slope[s] * mean_x[s]
                let x0 = for s : Fin n. select(present[s], x[int(select(present[s], firsts[s], 0.0))], 0.0)
                let x1 = for s : Fin n. select(present[s], x[int(select(present[s], lasts[s], 0.0))], 0.0)
                let xs = flatten(for s : Fin n. [x0[s], x1[s]])
                let ys = flatten(for s : Fin n. [slope[s] * x0[s] + intercept[s], slope[s] * x1[s] + intercept[s]])
                M.piecewise_prefix[C0, C1, nat_mul(n, 2)](source, target, 2 * segments, xs, ys, drift_bound)
```

## Examples

The first test fits four points on a line and one that lies far from it. Least squares gives a slope of $8.2$, while the repeated median recovers the slope of $1$ that the four points share. Later tests cover duplicate source readings, rows with an even number of slopes, and the ways in which a fit can be refused.

```qvr
define fit_checks() : Bool !{} =
    let exact <- least_squares[3]([0.0, 1.0, 2.0], [1.0, 3.0, 5.0])
    let ls <- least_squares[5]([0.0, 1.0, 2.0, 3.0, 4.0], [0.0, 1.0, 2.0, 3.0, 40.0])
    let robust <- repeated_median[5]([0.0, 1.0, 2.0, 3.0, 4.0], [0.0, 1.0, 2.0, 3.0, 40.0])
    let refused <- least_squares[1]([0.0], [1.0])
    case (exact, ls, robust, refused)
        (D.Ok(a), D.Ok(b), D.Ok(c), D.Err(C.TooFewPairs)) =>
            return abs(a.scale - 2.0) < 1.0e-12 && abs(a.offset - 1.0) < 1.0e-12 && a.residual_sd < 1.0e-12 && abs(b.scale - 8.2) < 1.0e-12 && abs(c.scale - 1.0) < 1.0e-12 && abs(c.offset) < 1.0e-12
        _ =>
            return false

family Recording : Type
    constructor Recording : Recording
family Presentation : Type
    constructor Presentation : Presentation

define offset_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let source = C.MetricClock(Presentation, run, "present", 1.0)
    let target = C.MetricClock(Recording, run, "recording", 1.0)
    let fit <- from_offsets[Presentation, Recording, 2](source, target, [0.0, 10.0], [0.5, 0.50001], D.None)
    let direct <- from_drift[Presentation, Recording](source, target, 250000000, 100)
    let segments <- segmentwise[Presentation, Recording, 4](source, target, [0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 3.0, 5.0], [true, false, true, false], D.None)
    case (fit, direct, segments)
        (D.Ok(M.Affine(_, _, a, b)), D.Ok(M.Affine(_, _, c, d)), D.Ok(warp)) =>
            let y <- M.at[Presentation, Recording](warp, 1.5)
            return abs(a - 1.000001) < 1.0e-12 && abs(b - 0.5) < 1.0e-12 && abs(c - 1.0000001) < 1.0e-12 && abs(d - 0.25) < 1.0e-12 && abs(y - 2.0) < 1.0e-12
        _ =>
            return false

test "clock fits agree with the closed-form coefficients" [numbers=float64] =
    expect fit_checks()

define duplicate_readings() : Bool !{} =
    let fitted <- repeated_median[5]([0.0, 0.0, 1.0, 2.0, 3.0], [1.0, 1.0, 3.0, 5.0, 7.0])
    let refused <- repeated_median[2]([1.0, 1.0], [0.0, 1.0])
    case (fitted, refused)
        (D.Ok(value), D.Err(C.TooFewPairs)) =>
            return value.scale == 2.0 && value.offset == 1.0
        _ =>
            return false

test "the repeated median excludes pairs with equal source readings" [numbers=float64] =
    expect duplicate_readings()

define blocked_readings() : Bool !{} =
    let x = for i : Fin 1153. select(i == 1152, 0.0, real(i))
    let y = for i : Fin 1153. select(i == 1152, 500.0, 2.0 * real(i) + 1.0)
    let fitted <- repeated_median[1153](x, y)
    case fitted
        D.Ok(value) =>
            return value.scale == 2.0 && value.offset == 1.0 && value.worst == 499.0
        _ =>
            return false

test "the repeated median keeps a duplicate at the last reading in a large fit" [numbers=float64] =
    expect blocked_readings()

define even_row_and_degenerate_readings() : Bool !{} =
    let even <- repeated_median[3]([0.0, 1.0, 2.0], [0.0, 0.0, 4.0])
    let none <- repeated_median[0]([], [])
    let singleton <- repeated_median[1]([0.0], [1.0])
    let constant <- repeated_median[3]([2.0, 2.0, 2.0], [0.0, 1.0, 2.0])
    let infinite <- Math.inf()
    let nonfinite <- repeated_median[2]([0.0, infinite], [1.0, 2.0])
    case (even, none, singleton, constant, nonfinite)
        (D.Ok(value), D.Err(C.TooFewPairs), D.Err(C.TooFewPairs), D.Err(C.TooFewPairs), D.Err(C.InvalidTime)) =>
            return value.scale == 2.0 && value.offset == 0.0 && value.worst == 2.0
        _ =>
            return false

test "clock fits average even slope rows and distinguish invalid readings from too few pairs" [numbers=float64] =
    expect even_row_and_degenerate_readings()

define exact_duplicate_readings() : Bool !{} =
    let fitted <- repeated_median[5]([0.0, 0.0, 1.0, 2.0, 3.0], [1.0, 1.0, 3.0, 5.0, 7.0])
    case fitted
        D.Ok(value) =>
            return value.scale == 2.0 && value.offset == 1.0 && value.residual_sd == 0.0 && value.worst == 0.0
        D.Err(_) =>
            return false

test "a perfect repeated-median fit preserves exact rational readings" [numbers=exact] =
    expect exact_duplicate_readings()

test "offset, drift, and segment fits yield checked clock maps" [numbers=float64] =
    expect offset_checks()
```

## References

- Siegel, A. F. (1982). Robust regression using repeated medians. *Biometrika*, 69(1), 242–244. [doi:10.1093/biomet/69.1.242](https://doi.org/10.1093/biomet/69.1.242)
