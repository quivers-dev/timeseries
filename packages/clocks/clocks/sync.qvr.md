# Clock synchronization

A *synchronization pair* associates two readings of one event. The least-squares fit of the target readings $y_i$ to the source readings $x_i$ has slope $\sum_i(x_i-\bar x)(y_i-\bar y)/\sum_i(x_i-\bar x)^2$ and intercept $\bar y-a\bar x$. For the repeated median, each point first contributes the median of its slopes to the other points with distinct source readings. The median of these medians gives the slope, and the median of $y_i-a x_i$ gives the intercept. Fits of up to 1024 pairs sort the rows of a slope tensor together. Larger fits sort one row at a time to limit the memory used for slopes.

The fit reports the population standard deviation and the maximum absolute value of the residuals. A usable clock map also needs a positive slope and two clocks from one run. `fitted` applies those checks independently of the fitting method.

An offset recorded for source reading $x_i$ provides the synchronization pair $(x_i,x_i+o_i)$. For a constant offset in nanoseconds $o$ and drift $d$ in parts per billion, seconds per unit $u_C$ and $u_E$ give $a=(1+10^{-9}d)u_C/u_E$ and $b=10^{-9}o/u_E$.

```qvr
import clocks as C
import clocks.grids as G
import clocks.maps as M
import std.data as D
import std.math as Math

export record Fit {scale : Real, offset : Real, residual_sd : Real, worst : Real}

define finite_vector[n : Nat](x : Real[Fin n]) : Bool !{} =
    let bound <- Math.inf()
    let count <- G.count[n]()
    let checks = for i : Fin n. int((-bound < x[i]) && (x[i] < bound))
    return sum(checks) == count

define summarize[n : Nat](x : Real[Fin n], y : Real[Fin n], scale : Real, offset : Real) : D.Result[C.Problem, Fit] !{} =
    let valid_scale <- C.finite(scale)
    let valid_offset <- C.finite(offset)
    if not valid_scale || not valid_offset then
        return D.Err(C.InvalidTime)
    else
        let residuals = y - (scale * x + offset)
        let center = mean(residuals)
        let shifted = residuals - center
        let spread = sqrt(mean(shifted * shifted))
        let worst = max(abs(residuals))
        return D.Ok({scale = scale, offset = offset, residual_sd = spread, worst = worst})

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

define order_real(a : Real, b : Real) : Int !{} =
    if a < b then
        return -1
    else
        if a > b then
            return 1
        else
            return 0

define median(xs : D.List[Real]) : D.Option[Real] !{} =
    let size <- D.length[Real](xs)
    if size == 0 then
        return D.None
    else
        let sorted <- D.sort[Real](order_real, xs)
        let low <- D.nth[Real](sorted, (size - 1) / 2)
        let high <- D.nth[Real](sorted, size / 2)
        case (low, high)
            (D.Some(a), D.Some(b)) =>
                return D.Some(0.5 * a + 0.5 * b)
            _ =>
                return D.None

define slopes[n : Nat](x : Real[Fin n], y : Real[Fin n], row : Int, other : Int, size : Int, found : D.List[Real]) : D.List[Real] !{} =
    if other >= size then
        return found
    else
        let width = x[other] - x[row]
        if width == 0.0 then
            slopes[n](x, y, row, other + 1, size, found)
        else
            let slope = (y[other] - y[row]) / width
            slopes[n](x, y, row, other + 1, size, D.Cons(slope, found))

define row_medians[n : Nat](x : Real[Fin n], y : Real[Fin n], row : Int, size : Int, found : D.List[Real]) : D.List[Real] !{} =
    if row >= size then
        return found
    else
        let neighbors <- slopes[n](x, y, row, 0, size, D.Nil)
        let middle <- median(neighbors)
        case middle
            D.None =>
                row_medians[n](x, y, row + 1, size, found)
            D.Some(slope) =>
                row_medians[n](x, y, row + 1, size, D.Cons(slope, found))

define intercepts[n : Nat](x : Real[Fin n], y : Real[Fin n], row : Int, size : Int, scale : Real, found : D.List[Real]) : D.List[Real] !{} =
    if row >= size then
        return found
    else
        let value = y[row] - scale * x[row]
        intercepts[n](x, y, row + 1, size, scale, D.Cons(value, found))

define repeated_median_list[n : Nat](x : Real[Fin n], y : Real[Fin n], size : Int) : D.Result[C.Problem, Fit] !{} =
    let medians <- row_medians[n](x, y, 0, size, D.Nil)
    let slope <- median(medians)
    case slope
        D.None =>
            return D.Err(C.TooFewPairs)
        D.Some(scale) =>
            let values <- intercepts[n](x, y, 0, size, scale, D.Nil)
            let center <- median(values)
            case center
                D.None =>
                    return D.Err(C.TooFewPairs)
                D.Some(offset) =>
                    summarize[n](x, y, scale, offset)

define sorted_median[n : Nat](entries : Real[Fin n], size : Int) : Real !{} =
    return 0.5 * entries[(size - 1) / 2] + 0.5 * entries[size / 2]

define repeated_median_tensor[n : Nat](x : Real[Fin n], y : Real[Fin n], size : Int) : D.Result[C.Problem, Fit] !{} =
    let bound <- Math.inf()
    let ones = for i : Fin n. 1.0
    let width = outer(ones, x) - outer(x, ones)
    let difference = outer(ones, y) - outer(y, ones)
    let distinct = width != 0.0
    let slopes = select(distinct, difference / select(distinct, width, 1.0), bound)
    let ordered = sort(slopes)
    let neighbors = sum(int(distinct))
    let medians = for i : Fin n. 0.5 * ordered[i, (neighbors[i] - 1) / 2] + 0.5 * ordered[i, neighbors[i] / 2]
    let scale <- sorted_median[n](sort(medians), size)
    let offset <- sorted_median[n](sort(y - scale * x), size)
    summarize[n](x, y, scale, offset)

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
                if size <= 1024 then
                    repeated_median_tensor[n](x, y, size)
                else
                    repeated_median_list[n](x, y, size)

export define fitted[C0 : Type, C1 : Type](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), fit : Fit, drift_bound : D.Option[Real]) : D.Result[C.Problem, M.ClockMap[C0, C1]] !{} =
    M.affine[C0, C1](source, target, fit.scale, fit.offset, drift_bound)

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

define next_start[n : Nat](starts : Bool[Fin n], position : Int, size : Int) : Int !{} =
    if position == size then
        return size
    else
        if starts[position] then
            return position
        else
            next_start[n](starts, position + 1, size)

define segment_knots[n : Nat](x : Real[Fin n], y : Real[Fin n], starts : Bool[Fin n], first : Int, size : Int) : D.Result[C.Problem, D.List[Real * Real]] !{} =
    if first == size then
        return D.Ok(D.Nil)
    else
        let end <- next_start[n](starts, first + 1, size)
        if end - first < 2 then
            return D.Err(C.TooFewPairs)
        else
            let mask = for i : Fin n. real(i >= first && i < end)
            let length = real(end - first)
            let mean_x = sum(mask * x) / length
            let mean_y = sum(mask * y) / length
            let dx = x - mean_x
            let dy = y - mean_y
            let v = sum(mask * dx * dx)
            if v == 0.0 then
                return D.Err(C.TooFewPairs)
            else
                let a = sum(mask * dx * dy) / v
                let b = mean_y - a * mean_x
                let x0 = x[first]
                let x1 = x[end - 1]
                let rest <- segment_knots[n](x, y, starts, end, size)
                case rest
                    D.Ok(tail) =>
                        return D.Ok(D.Cons((x0, a * x0 + b), D.Cons((x1, a * x1 + b), tail)))
                    D.Err(problem) =>
                        return D.Err(problem)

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
            let knots <- segment_knots[n](x, y, segment_start, 0, size)
            case knots
                D.Err(problem) =>
                    return D.Err(problem)
                D.Ok(values) =>
                    M.piecewise[C0, C1](source, target, values, drift_bound)
```

The segment-wise fit uses each segment's fitted first and last pair as knots. The piecewise constructor checks order, including at the joins between segments.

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

test "offset, drift, and segment fits yield checked clock maps" [numbers=float64] =
    expect offset_checks()
```
