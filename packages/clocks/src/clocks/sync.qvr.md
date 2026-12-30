---
title: "Clock synchronization"
description: "Estimates a clock map from shared events by least squares or repeated medians, or from recorded offsets and drift."
---

The coefficients of a clock map are rarely known in advance, since two devices start at different moments and their oscillators drift apart during a run. What relates two clocks in one run is the set of events that both of them record, such as a trigger pulse that the presentation computer sends and the amplifier receives. This module estimates a [clock map](maps.qvr.md) from such synchronization pairs $(x_i, y_i)$, where $x_i$ and $y_i$ are the source and target readings of event $i$, and it also constructs a map from a recorded offset and drift.

Estimation has two steps. A fitting function returns a `Fit`, which holds a slope $a$, an intercept $b$, and two summaries of the residuals $r_i = y_i - (a x_i + b)$: their standard deviation about their own mean, with divisor $n$, and their largest absolute value. `fitted` then turns the coefficients into a clock map, which requires a positive slope and two clocks from one run.

The first block defines `Fit` and the two private functions that the fits share. `finite_vector` holds when no entry is infinite or NaN, and `summarize` computes the residual summaries, returning `InvalidTime` when a coefficient is not finite.

```qvr
import clocks as C
import clocks.grids as G
import clocks.maps as M
import std.data as D
import std.math as Math
import std.weights as weights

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

They exist when at least two source readings differ, and a single badly timed event can move them arbitrarily far. `least_squares` returns `TooFewPairs` for fewer than two pairs, then `InvalidTime` for a reading that is not finite, and then `TooFewPairs` again when all source readings are equal, that is, when their maximum equals their minimum.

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
            if max(x) == min(x) then
                return D.Err(C.TooFewPairs)
            else
                let mean_x = mean(x)
                let mean_y = mean(y)
                let centered_x = x - mean_x
                let centered_y = y - mean_y
                let spread = sum(centered_x * centered_x)
                let scale = sum(centered_x * centered_y) / spread
                let offset = mean_y - scale * mean_x
                summarize[n](x, y, scale, offset)
```

## Repeated medians

The repeated median slope of [Siegel (1982)](https://doi.org/10.1093/biomet/69.1.242) tolerates gross errors in up to about half of the pairs. It takes the median slope from each point to the others and then the median of those medians, and `repeated_median` takes as its intercept the median of $y_i - a x_i$, the residuals about a line of that slope through the origin:

$$a = \operatorname*{med}_i\ \operatorname*{med}_{j\,:\,x_j \neq x_i} \frac{y_j - y_i}{x_j - x_i}, \qquad b = \operatorname*{med}_i\,(y_i - a x_i).$$

The implementation makes two choices. First, the inner median for a point $i$ ranges over the points $j \neq i$ whose source reading differs from that of $i$, since a pair with equal source readings has no slope. Second, the intercept is computed from the fitted slope. [SciPy's `siegelslopes`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.siegelslopes.html) calls this intercept hierarchical, computes it by default, and lists it as one of two intercepts that it attributes to Siegel (1982), of which the other is the separate repeated median of the intercepts of the lines through each pair of points.

The builtin `pairwise_slope_medians` computes the inner median for every $i$, averaging the two central slopes of a row with an even number of them ([*Axes, order statistics, and compaction*, "Order statistics"](https://github.com/quivers-dev/quivers/blob/5779580e843978c196310c2edd26d91f0152b86e/docs/reference/qvr/axes-and-order-statistics.md#order-statistics)). The outer medians, of the $n$ row medians and of the $n$ residuals, use the builtin `median`. It sorts its values and averages the two central ones, which coincide when $n$ is odd, and under exact arithmetic it computes that average exactly for rational readings. The sixth test of the Examples section checks this on four pairs for which the two central row medians differ, as do the two central residuals.

`repeated_median` refuses its input in the same order as `least_squares`.

```qvr
# The repeated median slope and the hierarchical intercept.
define median_line[n : Nat](x : Real[Fin n], y : Real[Fin n]) : Real * Real !{} =
    let scale = median(pairwise_slope_medians(x, y))
    return (scale, median(y - scale * x))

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
                let line <- median_line[n](x, y)
                summarize[n](x, y, line[0], line[1])
```

## From a fit to a clock map

`fitted` passes the coefficients of a fit to [`affine`](maps.qvr.md), which builds the map and applies its own checks, including an optional bound on drift. A fit with a slope of zero or less is thus returned by the fitting function and refused here, with `InvalidClockMap`.

```qvr
export define fitted[C0 : Type, C1 : Type](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), fit : Fit, drift_bound : D.Option[Real]) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    M.affine[C0, C1](source, target, fit.scale, fit.offset, drift_bound)
```

## Estimators of a clock map

The two fits are interchangeable estimators of one clock map. `ClockFit` is their signature, whose one operation `fit` takes the paired readings and returns a `Fit` or a problem, and `LeastSquares` and `RepeatedMedian` are its instances. `from_pairs` takes the estimator as a module argument, fits the pairs, and turns the fit into a checked map with `fitted`. A problem with the pairs is returned unchanged, and a fitted map is then subject to the checks of `affine`, including the drift bound on the fitted slope.

```qvr
export signature ClockFit
    define fit[n : Nat](x : Real[Fin n], y : Real[Fin n]) : D.Result[C.Problem, Fit] !{}

export module LeastSquares : ClockFit
    export define fit[n : Nat](x : Real[Fin n], y : Real[Fin n]) : D.Result[C.Problem, Fit] !{} =
        least_squares[n](x, y)

export module RepeatedMedian : ClockFit
    export define fit[n : Nat](x : Real[Fin n], y : Real[Fin n]) : D.Result[C.Problem, Fit] !{} =
        repeated_median[n](x, y)

export define from_pairs[C0 : Type, C1 : Type, n : Nat](module E : ClockFit, source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), x : Real[Fin n], y : Real[Fin n], drift_bound : D.Option[Real]) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    let fit <- E.fit[n](x, y)
    case fit
        D.Ok(value) =>
            fitted[C0, C1](source, target, value, drift_bound)
        D.Err(problem) =>
            return D.Err(problem)
```

## Gaussian jitter

`LeastSquares` is the maximum-likelihood estimator under a model of Gaussian jitter. If each target reading is the source reading mapped by the clock map plus independent Gaussian jitter, $y_i \sim \mathcal{N}(a x_i + b, \sigma^2)$, then the log likelihood of the map is maximized over $a$ and $b$ by the least-squares coefficients, and over $\sigma$ by the root mean square of the residuals about the fitted line, the `residual_sd` of the fit.

The repeated median is not the maximum-likelihood estimator of this model. A single badly timed pair, to which the jitter model gives a small probability, moves it little.

The program `jitter` states this model. Its type is `Pair -> Real 1`, where the plate `Pair` has one element for each pair, and it observes the target readings under a normal distribution around the mapped source readings. `jitter_log_likelihood` checks a fit and then runs the program at its scale, offset, and `residual_sd`. The private `jitter_run` handles the `score` effect of the program, and `jitter_log_likelihood` returns the log weight as the value of a `Result`.

`jitter_log_likelihood` returns `InvalidTime` for a scale or an offset that is not finite, and then `InvalidSpread` for a `residual_sd` that is not finite and positive. A perfect fit has a `residual_sd` of zero, at which the normal distribution has no density, and so it is refused. The readings are not checked.

The first of the two tests in the section on laws checks, on one set of five pairs, that the log weight at the least-squares fit equals the profile log likelihood $-\tfrac{n}{2}\big(1 + \log 2\pi\hat\sigma^2\big)$, and that raising the scale or the offset by $0.01$ lowers it. The second checks the refusals.

```qvr
program jitter[Pair : Nat](source : Real[Fin Pair], target : Real[Fin Pair], scale : Real, offset : Real, spread : Real) : Pair -> Real 1
    let center = scale * source + offset
    observe target : Pair <- Normal(loc=center, scale=spread)
    return target

export jitter

export define jitter_log_likelihood[n : Nat](source : Real[Fin n], target : Real[Fin n], fit : Fit) : D.Result[C.Problem, Real] !{} =
    let scale_ok <- C.finite(fit.scale)
    let offset_ok <- C.finite(fit.offset)
    let spread_ok <- C.finite(fit.residual_sd)
    if not scale_ok || not offset_ok then
        return D.Err(C.InvalidTime)
    else
        if not spread_ok || fit.residual_sd <= 0.0 then
            return D.Err(C.InvalidSpread)
        else
            let run <- jitter_run[n](source, target, fit)
            return D.Ok(weight_value(run[1]))

define jitter_run[n : Nat](source : Real[Fin n], target : Real[Fin n], fit : Fit) : Real[Fin n] * LogWeight !{} =
    handle score with weights.weigh in
        jitter[n](source, target, fit.scale, fit.offset, fit.residual_sd)
```

## Recorded offsets and drift

Some formats record the relation between two clocks as an offset. The [XDF specification](https://github.com/sccn/xdf/wiki/Specifications#clockoffset-chunk), for instance, gives offsets $o_i$ measured at source readings $x_i$, to be added to the stream's timestamps. Each offset yields the pair $(x_i, x_i + o_i)$, to which `from_offsets` fits a line by least squares, passing the `LeastSquares` module to `from_pairs`.

The sum is a target reading only when both clocks use the same unit. `from_offsets` does not compare the units itself, though a drift bound makes `affine` refuse a fitted slope that is far from their ratio.

The [Layers acquisition lexicon](https://docs.layers.pub/lexicons/acquisition/#stream) instead gives one offset $o$ in nanoseconds and one drift $d$ in parts per billion. If the unit of the stream is $u$ seconds and that of the session $v$ seconds, `from_drift` builds the map with coefficients

$$a = (1 + 10^{-9} d)\,\frac{u}{v}, \qquad b = \frac{10^{-9}\, o}{v},$$

so that the offset is expressed in units of the session clock. It applies the checks of `affine` without a drift bound.

```qvr
export define from_offsets[C0 : Type, C1 : Type, n : Nat](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), collected : Real[Fin n], offsets : Real[Fin n], drift_bound : D.Option[Real]) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    from_pairs[C0, C1, n](LeastSquares, source, target, collected, collected + offsets, drift_bound)

export define from_drift[C0 : Type, C1 : Type](stream : C.Clock[C0](C.Metric), session : C.Clock[C1](C.Metric), offset_nanos : Int, drift_ppb : Int) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    let stream_seconds <- C.seconds_per_unit[C0](stream)
    let session_seconds <- C.seconds_per_unit[C1](session)
    let scale = (1.0 + 1.0e-9 * real(drift_ppb)) * stream_seconds / session_seconds
    let offset = 1.0e-9 * real(offset_nanos) / session_seconds
    M.affine[C0, C1](stream, session, scale, offset, D.None)
```

## Fitting segments separately

When a device is restarted or corrected during a run, one line does not describe the whole of it. `segmentwise` takes a mask that marks the first pair of each segment, fits each segment by least squares, and uses the fitted values at the source readings of the segment's first and last rows as knots. The map between two segments interpolates from the end of one to the start of the next. The function computes the least-squares coefficients itself, for all segments at once, and it takes no `ClockFit` argument.

The segments are numbered by a cumulative sum of the start mask, in which the first pair always starts a segment. Segment sums of the readings, their squares, and their products then give the coefficients of every segment in one pass, and segment minima and maxima of the row positions give its first and last rows. The knots fill the first $2S$ rows of two columns of capacity $2n$, for $S$ segments.

`segmentwise` returns `InvalidTime` for a reading that is not finite, and then `TooFewPairs` for fewer than two pairs in all, for a segment with fewer than two pairs, or for a segment whose source readings are all equal. The knots then pass through [`piecewise_prefix`](maps.qvr.md), which returns `NonIncreasingKnots` when they do not increase in both coordinates. This covers a segment with a fitted slope of zero or less, a segment whose last row does not have a larger source reading than its first, and a join at which either clock would run backward. The rows between the first and the last of a segment may be in any order.

A drift bound constrains the fitted slope of each segment and does not constrain the joins, since a join interpolates across a restart or a step correction, where the apparent rate is not a clock rate. A problem with the knots is reported first. A negative or non-finite bound then gives `InvalidClockMap`, and a segment whose slope lies outside the bound gives `UnitMismatch`.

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
            let highest = segment_max(x, ids, count=n)
            let lowest = segment_min(x, ids, count=n)
            let refused = for s : Fin n. int(present[s] && (counts[s] < 2.0 || highest[s] == lowest[s]))
            if sum(refused) > 0 then
                return D.Err(C.TooFewPairs)
            else
                let positions = for i : Fin n. real(int(i))
                let firsts = segment_min(positions, ids, count=n)
                let lasts = segment_max(positions, ids, count=n)
                let slope = for s : Fin n. select(present[s], cross[s] / select(present[s], spread[s], 1.0), 0.0)
                let intercept = for s : Fin n. mean_y[s] - slope[s] * mean_x[s]
                let x0 = for s : Fin n. select(present[s], x[int(select(present[s], firsts[s], 0.0))], 0.0)
                let x1 = for s : Fin n. select(present[s], x[int(select(present[s], lasts[s], 0.0))], 0.0)
                let xs = reindex_axis[Fin nat_mul(n, 2)](flatten(for s : Fin n. [x0[s], x1[s]]))
                let ys = reindex_axis[Fin nat_mul(n, 2)](flatten(for s : Fin n. [slope[s] * x0[s] + intercept[s], slope[s] * x1[s] + intercept[s]]))
                let knots <- M.piecewise_prefix[C0, C1, nat_mul(n, 2)](source, target, 2 * segments, xs, ys, D.None)
                let source_unit <- C.seconds_per_unit[C0](source)
                let target_unit <- C.seconds_per_unit[C1](target)
                let rates <- segment_rates[n](present, slope, source_unit, target_unit, drift_bound)
                case (knots, rates)
                    (D.Err(problem), _) =>
                        return D.Err(problem)
                    (_, D.Err(problem)) =>
                        return D.Err(problem)
                    (D.Ok(warp), D.Ok(_)) =>
                        return D.Ok(warp)

# The drift bound applies to the fitted slope of each present segment and not to the joins between segments.
define segment_rates[n : Nat](present : Bool[Fin n], slope : Real[Fin n], source : Real, target : Real, drift_bound : D.Option[Real]) : D.Result[C.Problem, Bool] !{} =
    case drift_bound
        D.None =>
            return D.Ok(true)
        D.Some(bound) =>
            let valid <- C.finite(bound)
            if not valid || bound < 0.0 then
                return D.Err(C.InvalidClockMap)
            else
                let outside = for s : Fin n. int(present[s] && not (abs(slope[s] * target / source - 1.0) <= bound))
                if sum(outside) > 0 then
                    return D.Err(C.UnitMismatch)
                else
                    return D.Ok(true)
```

## Examples

The first test fits four points on the line $y = x$ and one that lies far from it. Least squares gives a slope of $8.2$, while the repeated median returns the slope of $1$ and the intercept of $0$ that the four points share. The same test fits three collinear points by least squares and checks that a single pair is refused.

The next three tests concern the repeated median in floating point. One fits five collinear points, two of which share a source reading, and refuses two pairs with one source reading. One fits 1153 points whose last pair repeats the first source reading with a discrepant target, and checks that the fit is unchanged and that the largest residual is $499$. One checks a fit of three points in which each row has two slopes to average, together with the refusals for no pairs, one pair, a constant source, and an infinite reading.

The comparisons of coefficients in these three tests are exact equalities, which the inputs permit because each median selects values that were computed without rounding.

The fifth test runs under exact arithmetic and checks that a perfect fit has a residual standard deviation and a largest residual of exactly zero. The sixth, also under exact arithmetic, calls the private `median_line`, from which `repeated_median` takes its coefficients, on four pairs. Their row medians have the central values $4/3$ and $3/2$, and the residuals about the fitted slope have the central values $-1/4$ and $0$, so that the test requires a slope of exactly $17/12$ and an intercept of exactly $-1/8$.

The seventh test builds maps with `from_offsets`, `from_drift`, and `segmentwise` and compares their coefficients, and the value of the segmentwise map at a reading inside a join, with constants that the formulas above give, to within $10^{-12}$. The offsets $0.5$ and $0.50001$ at the readings $0$ and $10$ give a slope of $1.000001$ and an offset of $0.5$, an offset of $250000000$ nanoseconds with a drift of $100$ parts per billion gives $1.0000001$ and $0.25$, and the segmentwise map takes the value $2$ at $1.5$.

The last three tests concern equal readings, residuals, and drift bounds. The first of them requires three readings of $0.1$ to be refused with `TooFewPairs` by `least_squares` and as a segment of `segmentwise`, though their computed mean is rounded. It also requires the readings $1$ and $1 + 2^{-30}$ with targets $0$ and $3 \cdot 2^{-30}$ to be fitted with a slope of exactly $3$ and an offset of exactly $-3$.

The second checks the five-point least-squares fit of the first test to within $10^{-12}$. Its offset is $-7.2$ and its residuals are $7.2$, $0$, $-7.2$, $-14.4$, and $14.4$, so that its residual standard deviation is $\sqrt{103.68}$ and its largest residual is $14.4$.

The third concerns drift bounds. `fitted` refuses the slope of $8.2$ under a bound of $0.5$ with `UnitMismatch`, and `from_offsets` accepts a slope of $1.000001$ under a bound of $10^{-5}$ and refuses it under $10^{-7}$. `segmentwise` accepts two segments of slope $1$ joined by a jump of $10$ under a bound of $0.01$, with the value $6$ at $1.5$ inside the join, refuses a second segment of slope $2$ with `UnitMismatch`, and returns `InvalidClockMap` for a bound of $-1$.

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
    let x = for i : Fin 1153. select(i == 1152, 0.0, real(int(i)))
    let y = for i : Fin 1153. select(i == 1152, 500.0, 2.0 * real(int(i)) + 1.0)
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

define exact_even_medians() : Bool !{} =
    let x : Real[Fin 4] = [0.0, 1.0, 2.0, 3.0]
    let y : Real[Fin 4] = [0.0, 1.0, 3.0, 4.0]
    let line <- median_line[4](x, y)
    return line[0] == 17.0 / 12.0 && line[1] == -1.0 / 8.0

test "the repeated median averages two different central values exactly" [numbers=exact] =
    expect exact_even_medians()

test "offset, drift, and segment fits yield checked clock maps" [numbers=float64] =
    expect offset_checks()

define rounded_constant_readings() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let source = C.MetricClock(Presentation, run, "present", 1.0)
    let target = C.MetricClock(Recording, run, "recording", 1.0)
    let tiny = 1.0 / 1073741824.0
    let constant <- least_squares[3]([0.1, 0.1, 0.1], [1.0, 2.0, 3.0])
    let close <- least_squares[2]([1.0, 1.0 + tiny], [0.0, 3.0 * tiny])
    let segment <- segmentwise[Presentation, Recording, 5](source, target, [0.0, 1.0, 0.1, 0.1, 0.1], [0.0, 1.0, 2.0, 3.0, 4.0], [true, false, true, false, false], D.None)
    case (constant, close, segment)
        (D.Err(C.TooFewPairs), D.Ok(fit), D.Err(C.TooFewPairs)) =>
            return fit.scale == 3.0 && fit.offset == -3.0
        _ =>
            return false

test "equal source readings are refused even when their mean is rounded" [numbers=float64] =
    expect rounded_constant_readings()

define residual_summaries() : Bool !{} =
    let ls <- least_squares[5]([0.0, 1.0, 2.0, 3.0, 4.0], [0.0, 1.0, 2.0, 3.0, 40.0])
    case ls
        D.Ok(fit) =>
            return abs(fit.offset + 7.2) < 1.0e-12 && abs(fit.residual_sd - sqrt(103.68)) < 1.0e-12 && abs(fit.worst - 14.4) < 1.0e-12
        D.Err(_) =>
            return false

test "least squares reports the residual spread about the fitted line" [numbers=float64] =
    expect residual_summaries()

define drift_bounds() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let source = C.MetricClock(Presentation, run, "present", 1.0)
    let target = C.MetricClock(Recording, run, "recording", 1.0)
    let steep <- least_squares[5]([0.0, 1.0, 2.0, 3.0, 4.0], [0.0, 1.0, 2.0, 3.0, 40.0])
    let loose <- from_offsets[Presentation, Recording, 2](source, target, [0.0, 10.0], [0.5, 0.50001], D.Some(1.0e-5))
    let tight <- from_offsets[Presentation, Recording, 2](source, target, [0.0, 10.0], [0.5, 0.50001], D.Some(1.0e-7))
    let jump <- segmentwise[Presentation, Recording, 4](source, target, [0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 11.0, 12.0], [true, false, true, false], D.Some(0.01))
    let fast <- segmentwise[Presentation, Recording, 4](source, target, [0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 11.0, 13.0], [true, false, true, false], D.Some(0.01))
    let negative <- segmentwise[Presentation, Recording, 4](source, target, [0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 11.0, 12.0], [true, false, true, false], D.Some(-1.0))
    case steep
        D.Ok(fit) =>
            let refused <- fitted[Presentation, Recording](source, target, fit, D.Some(0.5))
            case (refused, loose, tight, jump, fast, negative)
                (D.Err(C.UnitMismatch), D.Ok(_), D.Err(C.UnitMismatch), D.Ok(warp), D.Err(C.UnitMismatch), D.Err(C.InvalidClockMap)) =>
                    let inside <- M.at[Presentation, Recording](warp, 1.5)
                    return abs(inside - 6.0) < 1.0e-12
                _ =>
                    return false
        D.Err(_) =>
            return false

test "drift bounds apply to fitted slopes and not to the joins between segments" [numbers=float64] =
    expect drift_bounds()
```

## Laws

Both estimators are equivariant under a line added to the targets: fitting $y_i + s x_i + c$ gives the scale and offset of the fit to $y_i$ plus $s$ and $c$. The first two properties check this for each instance of `ClockFit` through one definition, on five pairs of which one is an outlier, to within $10^{-12}$ relative to the size of the line and the outlier. Each runs at four slopes and three intercepts (12 assignments).

The test after them checks the jitter likelihood at the least-squares fit, as described above, on the same five pairs. The log likelihood at the least-squares fit equals $-\tfrac{5}{2}\big(1 + \log(2\pi \cdot 103.68)\big)$ to within $10^{-12}$, and raising the scale or the offset by $0.01$ lowers it.

The last test checks the refusals of `jitter_log_likelihood`. The least-squares fit of three collinear pairs has a `residual_sd` of exactly zero and is refused with `InvalidSpread`, as are a spread that is infinite and one that is not a number. An infinite scale gives `InvalidTime`, and so does an offset that is not a number beside a spread of zero, which the order of the two checks requires.

```qvr
define moves_with_line(module E : ClockFit, slope : Real, intercept : Real) : Bool !{} =
    let x : Real[Fin 5] = [0.0, 1.0, 2.0, 3.0, 4.0]
    let y : Real[Fin 5] = [0.0, 1.0, 2.0, 3.0, 40.0]
    let base <- E.fit[5](x, y)
    let moved <- E.fit[5](x, y + slope * x + intercept)
    case (base, moved)
        (D.Ok(a), D.Ok(b)) =>
            let size = 1.0 + abs(slope) + abs(intercept)
            return abs(b.scale - a.scale - slope) <= 1.0e-12 * size * 40.0 && abs(b.offset - a.offset - intercept) <= 1.0e-12 * size * 40.0
        _ =>
            return false

property "a least-squares fit moves with a line added to the targets" [numbers=float64] forall (slope : Real in [-2, 0, 1/3, 5], intercept : Real in [-10, 0, 7/4]) =
    expect moves_with_line(LeastSquares, slope, intercept)

property "a repeated-median fit moves with a line added to the targets" [numbers=float64] forall (slope : Real in [-2, 0, 1/3, 5], intercept : Real in [-10, 0, 7/4]) =
    expect moves_with_line(RepeatedMedian, slope, intercept)

define jitter_at_fit() : Bool !{} =
    let x : Real[Fin 5] = [0.0, 1.0, 2.0, 3.0, 4.0]
    let y : Real[Fin 5] = [0.0, 1.0, 2.0, 3.0, 40.0]
    let fit <- least_squares[5](x, y)
    case fit
        D.Ok(f) =>
            let at_fit <- jitter_log_likelihood[5](x, y, f)
            let steeper : Fit = {scale = f.scale + 0.01, offset = f.offset, residual_sd = f.residual_sd, worst = f.worst}
            let higher : Fit = {scale = f.scale, offset = f.offset + 0.01, residual_sd = f.residual_sd, worst = f.worst}
            let off_slope <- jitter_log_likelihood[5](x, y, steeper)
            let off_offset <- jitter_log_likelihood[5](x, y, higher)
            let profile = -2.5 * (1.0 + log(6.283185307179586 * 103.68))
            case (at_fit, off_slope, off_offset)
                (D.Ok(best), D.Ok(steep), D.Ok(high)) =>
                    return abs(best - profile) < 1.0e-12 && steep < best && high < best
                _ =>
                    return false
        D.Err(_) =>
            return false

test "the least-squares fit maximizes the Gaussian jitter likelihood at its residual spread" [numbers=float64] =
    expect jitter_at_fit()

define jitter_refusals() : Bool !{} =
    let x : Real[Fin 3] = [0.0, 1.0, 2.0]
    let y : Real[Fin 3] = [1.0, 3.0, 5.0]
    let infinite <- Math.inf()
    let undefined <- Math.nan()
    let perfect <- least_squares[3](x, y)
    let unbounded <- jitter_log_likelihood[3](x, y, {scale = 2.0, offset = 1.0, residual_sd = infinite, worst = 0.0})
    let missing <- jitter_log_likelihood[3](x, y, {scale = 2.0, offset = 1.0, residual_sd = undefined, worst = 0.0})
    let steep <- jitter_log_likelihood[3](x, y, {scale = infinite, offset = 1.0, residual_sd = 1.0, worst = 0.0})
    let displaced <- jitter_log_likelihood[3](x, y, {scale = 2.0, offset = undefined, residual_sd = 0.0, worst = 0.0})
    case perfect
        D.Ok(fit) =>
            let flat <- jitter_log_likelihood[3](x, y, fit)
            case (flat, unbounded, missing, steep, displaced)
                (D.Err(C.InvalidSpread), D.Err(C.InvalidSpread), D.Err(C.InvalidSpread), D.Err(C.InvalidTime), D.Err(C.InvalidTime)) =>
                    return fit.residual_sd == 0.0
                _ =>
                    return false
        D.Err(_) =>
            return false

test "the jitter likelihood refuses a perfect fit, a spread that is not finite, and coefficients that are not finite" [numbers=float64] =
    expect jitter_refusals()
```

## References

- *Layers acquisition lexicon*. Defines an offset in nanoseconds and a drift in parts per billion for each stream, relative to the session's clock. [Layers acquisition stream](https://docs.layers.pub/lexicons/acquisition/#stream)
- Siegel, A. F. (1982). Robust regression using repeated medians. *Biometrika*, 69(1), 242–244. [doi:10.1093/biomet/69.1.242](https://doi.org/10.1093/biomet/69.1.242)
- *Extensible Data Format (XDF)*. Defines collection times and signed offsets in `ClockOffset` chunks, with the offset added to the stream's timestamps. [XDF format specification](https://github.com/sccn/xdf/wiki/Specifications#clockoffset-chunk)
