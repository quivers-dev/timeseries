---
title: "Scan times"
description: "An fMRI acquisition as a sampling grid of volumes on a scanner clock, with its microtime grid, the times of slices within each volume, and the acquisition left after dropping volumes."
---

A prediction for fMRI needs the time at which each measurement in a run was taken. A scanner measures the brain one volume at a time, and most sequences measure the slices, or groups of slices, within a volume at different times. Since a hemodynamic response can change appreciably over a volume that takes two seconds, a prediction should be evaluated at the time of each measurement.

## Volumes, units, and microtime bins

An `Acquisition` holds a metric clock, the start $t_0$ of the first volume in units of that clock, and the volume rate as a [rate](../../../clocks/src/clocks/grids.qvr.md) $p/q$ in volumes per clock unit, so that the repetition time is $T_R = q/p$. A repetition time of 2 seconds on a clock in seconds is the rate $1/2$, and one of 720 milliseconds on a clock in milliseconds is the rate $1/720$. The volumes are then the sampling grid of `clocks.grids` with origin $t_0$ and that rate, and `volumes` returns it. Its times are

$$t_j = t_0 + j\, T_R.$$

A slice, or any other unit $u$, measured at offset $\delta_u$ within its volume is at $t_j + \delta_u$, which is `G.channel_times` of the volume grid with the offsets $\delta_u$, where `G` is the name under which this module imports `clocks.grids`. Evaluating the model at these times takes the place of interpolating the data to a common time. The caller supplies the offsets, which need not fall within one repetition time.

`microtime` divides each volume into $M$ bins. Its grid has the same origin and the rate $Mp/q$, and its length is $nM$ for $n$ volumes. Bin $jM$ thus coincides with volume $j$, and `G.subgrid` of the microtime grid and the volume grid returns the stride $M$ and the first index $0$.

`retained` gives the acquisition that remains after the first $d$ volumes are discarded, whose start is $t_0 + d\,T_R$. The times of the remaining volumes do not change, and so stimulus onsets need no correction.

`volumes` and `microtime` build their grids with `G.grid`, and they return `OffGrid` when it refuses the grid: the start or the unit of the clock is not finite, the unit is not positive, or a term of the rate is not positive. `microtime` thus also refuses a count of zero bins, which makes the numerator of its rate zero. `retained` returns `OffGrid` in the cases in which `G.grid` refuses the acquisition's own grid, when $d$ is negative, and when the shifted start is not finite.

```qvr
import clocks as C
import clocks.grids as G
import std.data as D
import std.math as Math

export family Acquisition[C0 : Type] : Type
    constructor Acquisition : C.Clock[C0](C.Metric), Real, G.Rate -> Acquisition[C0]

export define volumes[C0 : Type, n : Nat](acquisition : Acquisition[C0]) : D.Result[C.Problem, G.Grid[C0, n]] !{} =
    case acquisition
        Acquisition(clock, start, rate) =>
            G.grid[C0, n](clock, start, rate)

export define microtime[C0 : Type, n : Nat, bins : Nat](acquisition : Acquisition[C0]) : D.Result[C.Problem, G.Grid[C0, nat_mul(n, bins)]] !{} =
    let subdivisions <- G.count[bins]()
    case acquisition
        Acquisition(clock, start, rate) =>
            G.grid[C0, nat_mul(n, bins)](clock, start, {numerator = rate.numerator * subdivisions, denominator = rate.denominator})

export define retained[C0 : Type](acquisition : Acquisition[C0], dropped : Int) : D.Result[C.Problem, Acquisition[C0]] !{} =
    case acquisition
        Acquisition(clock, start, rate) =>
            let checked <- G.grid[C0, 0](clock, start, rate)
            case checked
                D.Err(problem) =>
                    return D.Err(problem)
                D.Ok(_) =>
                    let later = start + real(dropped) * real(rate.denominator) / real(rate.numerator)
                    let finite <- C.finite(later)
                    if dropped >= 0 && finite then
                        return D.Ok(Acquisition(clock, later, rate))
                    else
                        return D.Err(C.OffGrid)
```

## Examples

A run of 362 volumes that starts at 20 seconds with a repetition time of 2 seconds has its last volume at $20 + 361 \times 2 = 742$ seconds. A slice measured half a second into that volume is at 742.5 seconds, and on a grid with 16 bins per volume, the volume is bin $361 \times 16 = 5776$. Discarding two volumes moves the start to 24 seconds, and discarding none leaves it at 20.

The first test checks these values by exact comparison, which is possible because each is a small integer or half-integer in `float64`. It also checks that `G.subgrid` places the volume grid in the microtime grid with stride 16 from index 0. The second test checks that `volumes` refuses a rate with a zero numerator, and that `retained` refuses a negative number of dropped volumes and a start that is not finite, each with `OffGrid`.

```qvr
family Scanner : Type
    constructor Scanner : Scanner

define acquisition_example() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let scanner = C.MetricClock(Scanner, run, "scanner", 1.0)
    let scan = Acquisition(scanner, 20.0, {numerator = 1, denominator = 2})
    let grid <- volumes[Scanner, 362](scan)
    let fine <- microtime[Scanner, 362, 16](scan)
    let after <- retained[Scanner](scan, 2)
    let kept <- retained[Scanner](scan, 0)
    case (grid, fine, after, kept)
        (D.Ok(g), D.Ok(f), D.Ok(Acquisition(_, later, _)), D.Ok(Acquisition(_, same, _))) =>
            let schedule <- G.times[Scanner, 362](g)
            let bins <- G.times[Scanner, 5792](f)
            let slices <- G.channel_times[Scanner, 362, 1](g, [0.5])
            let nested <- G.subgrid[Scanner, 5792, 362](f, g, 0.0)
            case (schedule, bins, nested)
                (G.Times(_, t), G.Times(_, b), D.Ok((16, 0))) =>
                    return t[361] == 742.0 && slices[361, 0] == 742.5 && b[5776] == t[361] && later == 24.0 && same == 20.0
                _ =>
                    return false
        _ =>
            return false

test "the volume, unit and microtime grids share an acquisition clock" [numbers=float64] =
    expect acquisition_example()

define refusals() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let scanner = C.MetricClock(Scanner, run, "scanner", 1.0)
    let infinity <- Math.inf()
    let stopped = Acquisition(scanner, 20.0, {numerator = 0, denominator = 2})
    let scan = Acquisition(scanner, 20.0, {numerator = 1, denominator = 2})
    let unbounded = Acquisition(scanner, infinity, {numerator = 1, denominator = 2})
    let none <- volumes[Scanner, 4](stopped)
    let backward <- retained[Scanner](scan, -1)
    let endless <- retained[Scanner](unbounded, 1)
    case (none, backward, endless)
        (D.Err(C.OffGrid), D.Err(C.OffGrid), D.Err(C.OffGrid)) =>
            return true
        _ =>
            return false

test "an acquisition with a zero rate, a negative drop or an infinite start is refused" [numbers=float64] =
    expect refusals()
```
