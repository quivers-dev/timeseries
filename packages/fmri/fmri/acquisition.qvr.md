# Scan times

An acquisition defines a first volume time $t_0$ and repetition time
$T_R$, both in seconds. A series has volume times $t_j=t_0+jT_R$. A unit
measured with offset $\delta_u$ has times $t_{j,u}=t_j+\delta_u$, so a
model can evaluate its prediction at each unit's times.

With $M$ microtime bins per volume, the grid contains $nM$ times at spacing
$T_R/M$. Its first bin in each volume falls on that volume's time.
Discarding $d$ volumes moves the first time to $t_0+dT_R$.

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

## Tests

An acquisition with 362 volumes starting at 20 seconds and repeating
every two seconds ends at 742 seconds. An offset of 0.5 seconds moves the
last measurement to 742.5 seconds. The same volume is bin 5776 of a
5792-bin microtime grid.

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
