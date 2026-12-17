---
title: "Event-locked epochs"
description: "Extracts fixed-length windows around events from a sampled series without crossing segment breaks, and subtracts per-channel baselines."
---

Analyses of evoked responses cut a recording into *epochs*, windows of fixed length around each event, and often subtract from each epoch its mean over a baseline period before the event. This module extracts epochs from a [series](series.qvr.md) and applies the baseline, keeping track of samples that are missing.

## Windows around events

Let $y_{i,c}$ be the value of channel $c$ at row $i$ of a series with sampling period $\Delta$ and origin $t_0$. An event at time $t$ is assigned to the nearest row,

$$r = \operatorname{round}\!\left(\frac{t - t_0}{\Delta}\right),$$

with rounding error $t - (t_0 + r\Delta)$, which must not exceed a given tolerance. An epoch with lead $p$ and $l$ lags is then

$$z_{j,c} = y_{r - p + j,\,c}, \qquad 0 \leq j < l,$$

and lag $j$ lies at time $(j - p)\,\Delta$ relative to the event's row. The rounding error of each event is returned with the epochs.

All of the rows of a window must exist. A row that was not observed remains missing in the epoch, and a row that belongs to another [segment](series.qvr.md#segments-and-predecessors) of the recording is marked missing too, so that an epoch never joins data from two sides of a break.

The times of an epoch are relative to its event, and so they are readings of a different clock. Its grid has the domain `Locked[C]`, which keeps a latency from being used as a recording time. `lock` gives the [clock map](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/clocks/maps.qvr.md) $t \mapsto t - t_{\mathrm{event}}$ for one event.

```qvr
import clocks as C
import clocks.grids as G
import clocks.maps as M
import std.data as D
import timecourse as T
import timecourse.series as S

export family Locked[C0 : Type] : Type
    constructor Locked : C0 -> Locked[C0]

export family Epochs[C0 : Type, e : Nat, l : Nat, k : Nat] : Type
    constructor Epochs : G.Grid[Locked[C0], l] * Real[Fin e, Fin l, Fin k] * Bool[Fin e, Fin l, Fin k] * Real[Fin e] -> Epochs[C0, e, l, k]

export define lock[C0 : Type](clock : C.Clock[C0](C.Metric), tag : C0, at : Real) : M.ClockMap[C0, Locked[C0]] !{} =
    case clock
        C.MetricClock(_, run, name, seconds) =>
            let locked = C.MetricClock(Locked(tag), run, name, seconds)
            return M.Affine(clock, locked, 1.0, -at)

define window_checks[e : Nat](centers : Int[Fin e], errors : Real[Fin e], event : Int, count : Int, size : Int, lead : Int, width : Int, tolerance : Real) : D.Result[T.Problem, Bool] !{} =
    if event == count then
        return D.Ok(true)
    else
        let center = centers[event]
        let first = center - lead
        let last = first + width - 1
        let finite <- C.finite(errors[event])
        if not finite || abs(errors[event]) > tolerance then
            return D.Err(T.TimeProblem(C.OffGrid))
        else
            if center < 0 || center >= size || first < 0 || last >= size then
                return D.Err(T.OutsideSeries)
            else
                window_checks[e](centers, errors, event + 1, count, size, lead, width, tolerance)

export define epochs[C0 : Type, n : Nat, k : Nat, e : Nat, l : Nat](source : S.Series[C0, n, k], events : Real[Fin e], lead : Int, tolerance : Real) : D.Result[T.Problem, Epochs[C0, e, l, k]] !{} =
    let count <- G.count[e]()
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
                let checked <- window_checks[e](centers, errors, 0, count, size, lead, width, tolerance)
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

When $B_c$ is empty the mean does not exist, and the channel is marked missing throughout that epoch. Subtraction gives the samples of an epoch a shared error, the error of the baseline mean, which a noise model for the corrected values should take into account.

```qvr
record Baseline {total : Real, count : Int}

define baseline_for[e : Nat, l : Nat, k : Nat](values : Real[Fin e, Fin l, Fin k], observed : Bool[Fin e, Fin l, Fin k], event : Int, channel : Int, next : Int, count : Int) : Baseline !{} =
    if next == count then
        return {total = 0.0, count = 0}
    else
        let remaining <- baseline_for[e, l, k](values, observed, event, channel, next + 1, count)
        if observed[event, next, channel] then
            return {total = remaining.total + values[event, next, channel], count = remaining.count + 1}
        else
            return remaining

define baseline_at[e : Nat, l : Nat, k : Nat](values : Real[Fin e, Fin l, Fin k], observed : Bool[Fin e, Fin l, Fin k], event : Int, channel : Int, lags : Int) : Real * Bool !{} =
    let stats <- baseline_for[e, l, k](values, observed, event, channel, 0, lags)
    if stats.count > 0 then
        return (stats.total / real(stats.count), true)
    else
        return (0.0, false)

define center_channel[e : Nat, l : Nat, k : Nat](values : Real[Fin e, Fin l, Fin k], observed : Bool[Fin e, Fin l, Fin k], event : Int, channel : Int, lags : Int) : Real[Fin l] !{} =
    let estimate <- baseline_at[e, l, k](values, observed, event, channel, lags)
    case estimate
        (mean, _) =>
            return for j : Fin l. values[event, j, channel] - mean

define keep_channel[e : Nat, l : Nat, k : Nat](values : Real[Fin e, Fin l, Fin k], observed : Bool[Fin e, Fin l, Fin k], event : Int, channel : Int, lags : Int) : Bool[Fin l] !{} =
    let estimate <- baseline_at[e, l, k](values, observed, event, channel, lags)
    case estimate
        (_, usable) =>
            return for j : Fin l. observed[event, j, channel] && usable

define center_epoch[e : Nat, l : Nat, k : Nat](values : Real[Fin e, Fin l, Fin k], observed : Bool[Fin e, Fin l, Fin k], event : Int, lags : Int) : Real[Fin l, Fin k] !{} =
    let channels = for channel : Fin k. int(channel)
    let centered <- traverse(channels, channel -> center_channel(values, observed, event, channel, lags))
    return for j : Fin l. for channel : Fin k. centered[channel,j]

define keep_epoch[e : Nat, l : Nat, k : Nat](values : Real[Fin e, Fin l, Fin k], observed : Bool[Fin e, Fin l, Fin k], event : Int, lags : Int) : Bool[Fin l, Fin k] !{} =
    let channels = for channel : Fin k. int(channel)
    let kept <- traverse(channels, channel -> keep_channel(values, observed, event, channel, lags))
    return for j : Fin l. for channel : Fin k. kept[channel,j]

export define baseline[C0 : Type, e : Nat, l : Nat, k : Nat](source : Epochs[C0, e, l, k], lags : Int) : D.Result[T.Problem, Epochs[C0, e, l, k]] !{} =
    let width <- G.count[l]()
    if lags < 1 || lags > width then
        return D.Err(T.OutsideSeries)
    else
        case source
            Epochs(grid, values, observed, errors) =>
                let events = for i : Fin e. int(i)
                let corrected <- traverse(events, i -> center_epoch(values, observed, i, lags))
                let mask <- traverse(events, i -> keep_epoch(values, observed, i, lags))
                return D.Ok(Epochs(grid, corrected, mask, errors))
```

## Examples

In the first test, an epoch crosses from one segment into the next, and its second row is marked missing. An event in the last row has no room for a window of two rows and is refused. The second test subtracts the mean of the first two lags.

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
```
