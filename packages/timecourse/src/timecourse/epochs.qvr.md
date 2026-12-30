---
title: "Event-locked epochs"
description: "Extracts fixed-length windows around events from a sampled series without crossing segment breaks, and subtracts per-channel baselines."
---

A continuous recording must be cut into windows around events without joining samples from the two sides of an interruption. Analyses of evoked responses cut a recording into *epochs*, windows of fixed length around each event, and often subtract from each epoch its mean over a baseline period before the event. This module extracts epochs from a [series](series.qvr.md) and applies the baseline, and it records at each step which samples are missing.

## Windows around events

Let $y_{i,c}$ be the value of channel $c$ at row $i$ of a series with sampling period $\Delta$ and origin $t_0$. An event at time $t$ is assigned to the nearest row,

$$r = \operatorname{round}\!\left(\frac{t - t_0}{\Delta}\right),$$

with rounding error $t - (t_0 + r\Delta)$, whose absolute value must not exceed a given tolerance. An epoch with lead $p$ and $l$ lags is then

$$z_{j,c} = y_{r - p + j,\,c}, \qquad 0 \leq j < l,$$

and lag $j$ lies at time $(j - p)\,\Delta$ relative to the event's row. The lead is the number of rows that the window takes before the event's row, and the number of lags is a static dimension of the result type. The rounding error of each event is returned with the epochs, since a latency measured from the row differs from one measured from the event by that error.

All of the rows of a window must exist. A row that was not observed remains missing in the epoch, and a row that belongs to a different [segment](series.qvr.md#segments-and-predecessors) from the event's row is marked missing too, so that an epoch never joins data from two sides of a break.

`epochs` first refuses, with `OutsideSeries`, a negative lead, a window of zero lags, and a tolerance that is negative or not finite. It then checks all of the events at once. If any fails, it reports the problem of the first failing event in the order given, which is `TimeProblem(C.OffGrid)` when the rounding error is not finite or exceeds the tolerance and `OutsideSeries` when the window leaves the series. For an event that fails in both ways, the rounding error takes precedence. `epochs` does not validate the series itself.

The times of an epoch are relative to its event, and so they are readings of a different clock. The grid of the epochs has the domain `Locked[C0]`, with origin $-p\Delta$ and the rate of the series, and the type checker thus keeps a latency from being used as a recording time.

`lock` gives the [clock map](../../../clocks/src/clocks/maps.qvr.md) $t \mapsto t - t_{\mathrm{event}}$ for one event, as an affine map with unit scale from the recording clock to a locked clock of the same run, name, and unit. It does not check that the event time is finite.

```qvr
import clocks as C
import clocks.grids as G
import clocks.maps as M
import std.data as D
import std.math as Math
import timecourse as T
import timecourse.series as S

export family Locked[C0 : Type] : Type
    constructor Locked : C0 -> Locked[C0]

export family Epochs[C0 : Type, e : Nat, l : Nat, k : Nat] : Type
    constructor Epochs : G.Grid[Locked[C0], l], Real[Fin e, Fin l, Fin k], Bool[Fin e, Fin l, Fin k], Real[Fin e] -> Epochs[C0, e, l, k]

export define lock[C0 : Type](clock : C.Clock[C0](C.Metric), tag : C0, at : Real) : M.ClockMap[C0, Locked[C0]] !{} =
    case clock
        C.MetricClock(_, run, name, seconds) =>
            let locked = C.MetricClock(Locked(tag), run, name, seconds)
            return M.Affine(clock, locked, 1.0, -at)

# The first event, in order, whose rounding error is not finite or exceeds the tolerance
# (OffGrid), or whose window leaves the series (OutsideSeries).
define window_checks[e : Nat](centers : Int[Fin e], errors : Real[Fin e], size : Int, lead : Int, width : Int, tolerance : Real) : D.Result[T.Problem, Bool] !{} =
    let bound <- Math.inf()
    let off_grid = for i : Fin e. not (-bound < errors[i] && errors[i] < bound) || abs(errors[i]) > tolerance
    let outside = for i : Fin e. centers[i] < 0 || centers[i] >= size || centers[i] - lead < 0 || centers[i] - lead + width - 1 >= size
    let code = for i : Fin e. select(off_grid[i], 1, select(outside[i], 2, 0))
    if sum(code) == 0 then
        return D.Ok(true)
    else
        let failing = for i : Fin e. int(code[i] > 0)
        let first = argmax(failing)
        if code[first] == 1 then
            return D.Err(T.TimeProblem(C.OffGrid))
        else
            return D.Err(T.OutsideSeries)

export define epochs[C0 : Type, n : Nat, k : Nat, e : Nat, l : Nat](source : S.Series[C0, n, k], events : Real[Fin e], lead : Int, tolerance : Real) : D.Result[T.Problem, Epochs[C0, e, l, k]] !{} =
    let size <- G.count[n]()
    let width <- G.count[l]()
    let valid <- C.finite(tolerance)
    if lead < 0 || width <= 0 || not valid || tolerance < 0.0 then
        return D.Err(T.OutsideSeries)
    else
        case source
            S.Series(G.Grid(C.MetricClock(tag, run, name, seconds), origin, rate), values, observed, starts, _) =>
                let period = real(rate.denominator) / real(rate.numerator)
                let positions = round((events - origin) / period)
                let errors = events - (origin + period * positions)
                let centers = for i : Fin e. int(positions[i])
                let checked <- window_checks[e](centers, errors, size, lead, width, tolerance)
                case checked
                    D.Err(problem) =>
                        return D.Err(problem)
                    D.Ok(_) =>
                        let clock = C.MetricClock(Locked(tag), run, name, seconds)
                        let grid = G.Grid[Locked[C0], l](clock, -real(lead) * period, rate)
                        let result = for i : Fin e. for j : Fin l. for channel : Fin k. values[centers[i] - lead + int(j), channel]
                        let flags = for i : Fin n. real(int(starts[i]))
                        let segments = cumsum(flags)
                        let mask = for i : Fin e. for j : Fin l. for channel : Fin k. observed[centers[i] - lead + int(j), channel] && segments[centers[i] - lead + int(j)] == segments[centers[i]]
                        return D.Ok(Epochs(grid, result, mask, errors))
```

## Baseline subtraction

For a baseline of the first $b$ lags, let $B_c \subseteq \{0, \ldots, b - 1\}$ be the lags at which channel $c$ was observed in an epoch. `baseline` returns

$$z'_{j,c} = z_{j,c} - \frac{1}{|B_c|} \sum_{j' \in B_c} z_{j',c}.$$

The baseline runs from the first lag of the window, and `baseline` does not compare $b$ with the lead $p$. A baseline that ends before the event thus requires $b \leq p$, which the caller must arrange. The call is refused with `OutsideSeries` unless $1 \leq b \leq l$.

`baseline` computes $|B_c|$ and the sum over $B_c$ as masked reductions along the lag axis of every epoch and channel at once. When $B_c$ is empty the mean does not exist, and the channel is marked missing throughout that epoch. The grid and the rounding errors pass through unchanged.

Subtraction gives the samples of an epoch a shared error, the error of the baseline mean, which a noise model for the corrected values should take into account.

```qvr
export define baseline[C0 : Type, e : Nat, l : Nat, k : Nat](source : Epochs[C0, e, l, k], lags : Int) : D.Result[T.Problem, Epochs[C0, e, l, k]] !{} =
    let width <- G.count[l]()
    if lags < 1 || lags > width then
        return D.Err(T.OutsideSeries)
    else
        case source
            Epochs(grid, values, observed, errors) =>
                let lead = for j : Fin l. int(j) < lags
                let counted = for i : Fin e. for channel : Fin k. sum(for j : Fin l. int(lead[j] && observed[i, j, channel]))
                let totals = for i : Fin e. for channel : Fin k. sum(for j : Fin l. select(lead[j] && observed[i, j, channel], values[i, j, channel], 0.0))
                let usable = for i : Fin e. for channel : Fin k. counted[i, channel] > 0
                let means = for i : Fin e. for channel : Fin k. select(usable[i, channel], totals[i, channel] / real(max(counted[i, channel], 1)), 0.0)
                let corrected = for i : Fin e. for j : Fin l. for channel : Fin k. values[i, j, channel] - means[i, channel]
                let mask = for i : Fin e. for j : Fin l. for channel : Fin k. observed[i, j, channel] && usable[i, channel]
                return D.Ok(Epochs(grid, corrected, mask, errors))
```

## Examples

The first test below uses a series of five rows and two channels at unit rate, with segment starts at rows 0 and 2, and takes epochs of two lags with a lead of zero at the events 1 and 3. The first epoch covers rows 1 and 2. Row 2 belongs to the next segment, and so the second lag of that epoch is marked missing. The second epoch covers rows 3 and 4 of one segment, and its second lag is observed with the value 8 on the first channel. An event at row 4 has no room for two lags and is refused with `OutsideSeries`.

The second test takes one epoch of four lags with the values 1, 3, 5, and 7 and subtracts the mean of its first two lags, which is 2, to give $-1$, 1, 3, and 5.

Every call in those two tests has a lead of zero and an event that lies exactly on a row, and every value in the second is observed. The third test takes a lead of one and three lags at the events 3 and 2. It checks the values 4, 6, and 8 that the index $r - p + j$ selects for the first event, the grid origin of $-1$, and the mask at lag 0, which is observed for the first event and missing for the second because row 1 belongs to the previous segment.

The third test also checks the order of the refusals with a tolerance of 0.1. An event at 1.3 gives `TimeProblem(C.OffGrid)`, as does an event at 4.3, which is off the grid and whose window also leaves the series. The events 4 and 1.3, in that order, give `OutsideSeries`, the problem of the first failing event.

The fourth test masks lag 0 on one channel and both baseline lags on the other, in an epoch with the values 1, 3, 5, and 7 on each channel. The baseline of the first channel is then its one observed lag, 3, so that the corrected values at lags 1 to 3 are 0, 2, and 4, and the second channel is missing throughout. The same test requires a baseline of zero lags and one of five lags, in an epoch of four, to be refused with `OutsideSeries`.

The fifth test locks a clock in milliseconds at 2. The map sends 5 to 3 and 1.5 to $-0.5$, its inverse sends 0 back to 2, and the locked clock has the run and the unit of the recording clock.

The sixth test checks the first refusal of `epochs` on a series of three rows. An event at row 1 with a lead of zero, one lag, and a tolerance of zero is accepted, and a lead of $-1$, a window of zero lags, and a tolerance that is $-0.1$, infinite, or not a number each give `OutsideSeries`. An event at 1.3 with a lead of $-1$ and a tolerance of 0.1 gives `OutsideSeries` as well, though the event alone would give `TimeProblem(C.OffGrid)`, and so the window is refused before the events are checked.

```qvr
family Acquisition : Type
    constructor Acquisition : Acquisition

define epoch_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Acquisition, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid = G.Grid[Acquisition, 5](clock, 0.0, rate)
    let values = [[0.0, 1.0], [2.0, 3.0], [4.0, 5.0], [6.0, 7.0], [8.0, 9.0]]
    let observed = [[true, true], [true, true], [true, true], [true, true], [true, true]]
    let source = S.Series(grid, values, observed, [true, false, true, false, false], D.Nil)
    let window <- epochs[Acquisition, 5, 2, 2, 2](source, [1.0, 3.0], 0, 1.0e-12)
    let invalid <- epochs[Acquisition, 5, 2, 1, 2](source, [4.0], 0, 1.0e-12)
    case (window, invalid)
        (D.Ok(Epochs(_, data, mask, error)), D.Err(T.OutsideSeries)) =>
            return data[1, 1, 0] == 8.0 && data[0, 0, 1] == 3.0 && not mask[0, 1, 0] && mask[1, 1, 0] && error[0] == 0.0
        _ =>
            return false

define baseline_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Acquisition, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid = G.Grid[Acquisition, 4](clock, 0.0, rate)
    let source = S.Series(grid, [[1.0], [3.0], [5.0], [7.0]], [[true], [true], [true], [true]], [true, false, false, false], D.Nil)
    let window <- epochs[Acquisition, 4, 1, 1, 4](source, [0.0], 0, 1.0e-12)
    case window
        D.Err(_) =>
            return false
        D.Ok(data) =>
            let shifted <- baseline[Acquisition, 1, 4, 1](data, 2)
            case shifted
                D.Err(_) =>
                    return false
                D.Ok(Epochs(_, x, _, _)) =>
                    return x[0, 0, 0] == -1.0 && x[0, 1, 0] == 1.0 && x[0, 2, 0] == 3.0 && x[0, 3, 0] == 5.0

test "epoch windows respect the series bounds and segment masks" [numbers=float64] =
    expect epoch_checks()

test "baseline subtraction uses the observed lead lags" [numbers=float64] =
    expect baseline_checks()

define leading_epoch_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Acquisition, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid = G.Grid[Acquisition, 5](clock, 0.0, rate)
    let values = [[0.0, 1.0], [2.0, 3.0], [4.0, 5.0], [6.0, 7.0], [8.0, 9.0]]
    let observed = [[true, true], [true, true], [true, true], [true, true], [true, true]]
    let source = S.Series(grid, values, observed, [true, false, true, false, false], D.Nil)
    let led <- epochs[Acquisition, 5, 2, 2, 3](source, [3.0, 2.0], 1, 1.0e-12)
    let off <- epochs[Acquisition, 5, 2, 2, 2](source, [1.0, 1.3], 0, 0.1)
    let both <- epochs[Acquisition, 5, 2, 1, 2](source, [4.3], 0, 0.1)
    let ordered <- epochs[Acquisition, 5, 2, 2, 2](source, [4.0, 1.3], 0, 0.1)
    case (led, off, both, ordered)
        (D.Ok(Epochs(G.Grid(_, origin, _), data, mask, _)), D.Err(T.TimeProblem(C.OffGrid)), D.Err(T.TimeProblem(C.OffGrid)), D.Err(T.OutsideSeries)) =>
            return data[0, 0, 0] == 4.0 && data[0, 1, 0] == 6.0 && data[0, 2, 0] == 8.0 && mask[0, 0, 0] && mask[0, 2, 1] && not mask[1, 0, 0] && mask[1, 1, 0] && data[1, 0, 1] == 3.0 && origin == -1.0
        _ =>
            return false

define masked_baseline_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Acquisition, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid = G.Grid[Locked[Acquisition], 4](C.MetricClock(Locked(Acquisition), run, "recording", 1.0), 0.0, rate)
    let values = [[[1.0, 1.0], [3.0, 3.0], [5.0, 5.0], [7.0, 7.0]]]
    let observed = [[[false, false], [true, false], [true, true], [true, true]]]
    let data = Epochs[Acquisition, 1, 4, 2](grid, values, observed, [0.0])
    let shifted <- baseline[Acquisition, 1, 4, 2](data, 2)
    let empty <- baseline[Acquisition, 1, 4, 2](data, 0)
    let wide <- baseline[Acquisition, 1, 4, 2](data, 5)
    case (shifted, empty, wide)
        (D.Ok(Epochs(_, x, mask, _)), D.Err(T.OutsideSeries), D.Err(T.OutsideSeries)) =>
            return x[0, 1, 0] == 0.0 && x[0, 2, 0] == 2.0 && x[0, 3, 0] == 4.0 && not mask[0, 0, 0] && mask[0, 1, 0] && mask[0, 3, 0] && not mask[0, 0, 1] && not mask[0, 2, 1] && not mask[0, 3, 1]
        _ =>
            return false

test "epochs with a lead index rows before the event and report off-grid events first" [numbers=float64] =
    expect leading_epoch_checks()

test "a baseline averages only its observed lags and drops a channel with none" [numbers=float64] =
    expect masked_baseline_checks()

define lock_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Acquisition, run, "recording", 0.001)
    let locked <- lock[Acquisition](clock, Acquisition, 2.0)
    let later <- M.at[Acquisition, Locked[Acquisition]](locked, 5.0)
    let earlier <- M.at[Acquisition, Locked[Acquisition]](locked, 1.5)
    let back <- M.invert[Acquisition, Locked[Acquisition]](locked)
    let event <- M.at[Locked[Acquisition], Acquisition](back, 0.0)
    let target <- M.target_of[Acquisition, Locked[Acquisition]](locked)
    let same <- C.same_run[Acquisition, Locked[Acquisition], C.Metric, C.Metric](clock, target)
    let seconds <- C.seconds_per_unit[Locked[Acquisition]](target)
    return later == 3.0 && earlier == -0.5 && event == 2.0 && same && seconds == 0.001

test "a lock at an event time maps that time to zero and keeps the run and unit" [numbers=float64] =
    expect lock_checks()

define invalid_window_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Acquisition, run, "recording", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid = G.Grid[Acquisition, 3](clock, 0.0, rate)
    let source = S.Series(grid, [[1.0], [3.0], [5.0]], [[true], [true], [true]], [true, false, false], D.Nil)
    let infinite <- Math.inf()
    let undefined <- Math.nan()
    let valid <- epochs[Acquisition, 3, 1, 1, 1](source, [1.0], 0, 0.0)
    let early <- epochs[Acquisition, 3, 1, 1, 1](source, [1.0], -1, 0.0)
    let narrow <- epochs[Acquisition, 3, 1, 1, 0](source, [1.0], 0, 0.0)
    let negative <- epochs[Acquisition, 3, 1, 1, 1](source, [1.0], 0, -0.1)
    let unbounded <- epochs[Acquisition, 3, 1, 1, 1](source, [1.0], 0, infinite)
    let missing <- epochs[Acquisition, 3, 1, 1, 1](source, [1.0], 0, undefined)
    let first <- epochs[Acquisition, 3, 1, 1, 1](source, [1.3], -1, 0.1)
    case (valid, early, narrow, negative, unbounded, missing, first)
        (D.Ok(_), D.Err(T.OutsideSeries), D.Err(T.OutsideSeries), D.Err(T.OutsideSeries), D.Err(T.OutsideSeries), D.Err(T.OutsideSeries), D.Err(T.OutsideSeries)) =>
            return true
        _ =>
            return false

test "epochs refuse a negative lead, a window of zero lags, and an invalid tolerance before the events" [numbers=float64] =
    expect invalid_window_checks()
```
