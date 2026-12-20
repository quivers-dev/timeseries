---
title: "Scan times"
description: "Times of volumes, slices, and microtime bins from a start and repetition time, including the acquisition left after dropping volumes."
---

A scanner measures the brain one volume at a time, and within a volume, most sequences measure slices or groups of slices at different times. A prediction should be evaluated at the time of each measurement, since a response can change appreciably over a volume that takes two seconds.

An `Acquisition` has a start $t_0$ and a repetition time $T_R$, in seconds. `volume_times` gives the time of volume $j$, counted from zero, and `unit_times` that of a slice, or another unit $u$, measured at offset $\delta_u$ within the volume:

$$t_j = t_0 + j\, T_R, \qquad t_{ju} = t_j + \delta_u.$$

Evaluating the model at $t_{ju}$ takes the place of interpolating the data to a common time.

`microtime_grid` divides each volume into $M$ bins and returns the resulting $nM$ times, at a spacing of $T_R/M$, for models that must be computed on a regular grid. `retained` gives the acquisition that remains after the first $d$ volumes are discarded, whose start is $t_0 + d\,T_R$. The times of the remaining volumes do not change, so stimulus onsets need no correction.

```qvr
import std.data as D
import std.math as Math

export record Acquisition {start : Real, repetition : Real}

export define valid_acquisition(acquisition : Acquisition) : Bool !{} =
    let start_ok <- Math.finite(acquisition.start)
    let repetition_ok <- Math.finite(acquisition.repetition)
    return start_ok && repetition_ok && acquisition.repetition > 0.0

export define volume_times[n : Nat](acquisition : Acquisition) : Real[Fin n] !{} =
    return for j : Fin n. acquisition.start + real(j) * acquisition.repetition

export define unit_times[n : Nat, k : Nat](acquisition : Acquisition, offsets : Real[Fin k]) : Real[Fin n, Fin k] !{} =
    let volumes <- volume_times[n](acquisition)
    return for j : Fin n, u : Fin k. volumes[j] + offsets[u]

export define microtime_grid[n : Nat, bins : Nat](acquisition : Acquisition) : Real[Fin nat_mul(n, bins)] !{} =
    let subdivisions = for j : Fin bins. j
    let step = acquisition.repetition / real(length(subdivisions))
    return for j : Fin nat_mul(n, bins). acquisition.start + real(j) * step

export define retained(acquisition : Acquisition, dropped : Int) : D.Option[Acquisition] !{} =
    let valid <- valid_acquisition(acquisition)
    if valid && dropped >= 0 then
        let start = acquisition.start + real(dropped) * acquisition.repetition
        let finite <- Math.finite(start)
        if finite then
            return D.Some({start = start, repetition = acquisition.repetition})
        else
            return D.None
    else
        return D.None
```

## Examples

A run of 362 volumes that starts at 20 seconds with a repetition time of 2 seconds has its last volume at $20 + 361 \times 2 = 742$ seconds. A slice measured half a second into that volume is at 742.5 seconds, and on a grid with 16 bins per volume, the volume is bin $361 \times 16 = 5776$.

```qvr
define acquisition_example() : Bool !{} =
    let clock : Acquisition = {start = 20.0, repetition = 2.0}
    let volumes <- volume_times[362](clock)
    let shifted <- unit_times[362, 1](clock, [0.5])
    let grid <- microtime_grid[362, 16](clock)
    let after <- retained(clock, 2)
    case after
        D.Some(later) =>
            return volumes[361] == 742.0 && shifted[361, 0] == 742.5 && grid[5776] == volumes[361] && later.start == 24.0
        D.None =>
            return false

test "the volume, unit and microtime grids share an acquisition clock" [numbers=float64] =
    expect acquisition_example()

define nonpositive_repetition_is_rejected() : Bool !{} =
    let clock : Acquisition = {start = 20.0, repetition = 0.0}
    let valid <- valid_acquisition(clock)
    return not valid

test "the acquisition rejects a nonpositive repetition time" [numbers=float64] =
    expect nonpositive_repetition_is_rejected()
```
