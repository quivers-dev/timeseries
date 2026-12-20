---
title: "Clock maps"
description: "Checked affine and piecewise affine maps between metric clocks in one run, which can be evaluated, inverted, and composed."
---

A *clock map* converts readings of one metric clock into readings of another within one run. All of the maps in this module are strictly increasing, so they preserve the order of events, and they can be inverted and composed.

## Affine and piecewise affine maps

Two clocks that run at constant rates are related by an affine map

$$f(t) = a\,t + b, \qquad a > 0.$$

When the relative rate changes during a run, a piecewise affine map interpolates between knots $(x_0, y_0), \ldots, (x_n, y_n)$, with both coordinates strictly increasing:

$$f(t) = y_i + \frac{y_{i+1} - y_i}{x_{i+1} - x_i}\,(t - x_i), \qquad x_i \leq t < x_{i+1}.$$

Outside the knots, the map extends its first and last segments.

A piecewise map holds its knots in two columns of some length $k$ together with the number $c \le k$ of knots in use, which are the first $c$ rows. The constructors here fill both columns, so that $c = k$. Composition and segmentwise fits in [`clocks.sync`](sync.qvr.md) produce a number of knots that is known only at run time, and they hold it in columns of a fixed capacity, as `compact` and `filter` do for a run-time count. Since the length of the columns belongs to the constructor and not to the type, a map with any number of knots has the type `ClockMap[C0, C1]`.

The slope of a map is not free when both clocks keep physical time. If the source has a unit of $u$ seconds and the target a unit of $v$ seconds, then $a = u/v$ up to the relative drift of the two devices. The constructors thus take an optional tolerance $\epsilon \geq 0$ and require each slope to satisfy

$$\left|\frac{a\,v}{u} - 1\right| \leq \epsilon.$$

With the tolerance, a map in milliseconds cannot be mistaken for one in seconds. Without it, the slope need only be finite and positive, as suits a time warp whose target is not physical time.

```qvr
import clocks as C
import clocks.grids as G
import std.data as D
import std.math as Math

export family ClockMap[C0 : Type, C1 : Type] : Type
    constructor Affine : C.Clock[C0](C.Metric) * C.Clock[C1](C.Metric) * Real * Real -> ClockMap[C0, C1]
    constructor Piecewise[k : Nat] : C.Clock[C0](C.Metric) * C.Clock[C1](C.Metric) * Int * Real[Fin k] * Real[Fin k] -> ClockMap[C0, C1]

export define source_of[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : C.Clock[C0](C.Metric) !{} =
    case m
        Affine(source, _, _, _) =>
            return source
        Piecewise(source, _, _, _, _) =>
            return source

export define target_of[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : C.Clock[C1](C.Metric) !{} =
    case m
        Affine(_, target, _, _) =>
            return target
        Piecewise(_, target, _, _, _) =>
            return target
```

## Checked construction

`affine` and `piecewise` check that the clocks share a run, that all numbers are finite, that each slope is positive, and that each slope meets the tolerance if there is one. `piecewise` checks every adjacent pair of knots at once and reports the problem of the first pair that fails: a coordinate that is not finite or a slope that is not finite and positive is `InvalidClockMap`, coordinates that do not both increase are `NonIncreasingKnots`, and a slope outside the tolerance is `UnitMismatch`. `piecewise_prefix` builds a map from the first `used` rows of two knot columns, for callers that hold a run-time number of knots in columns of fixed capacity. `validate` repeats every check except the tolerance on a map that already exists. The constructors `Affine` and `Piecewise` are exported so that a program can match on them, and a map built with them directly should be validated before use, since `at` and `invert` assume its conditions.

```qvr
define valid_units(source : Real, target : Real) : Bool !{} =
    let source_finite <- C.finite(source)
    let target_finite <- C.finite(target)
    return source_finite && target_finite && source > 0.0 && target > 0.0

define slope_ok(slope : Real, source : Real, target : Real, tolerance : D.Option[Real]) : D.Result[C.Problem, Bool] !{} =
    let is_finite <- C.finite(slope)
    if not is_finite || slope <= 0.0 then
        return D.Err(C.InvalidClockMap)
    else
        case tolerance
            D.None =>
                return D.Ok(true)
            D.Some(bound) =>
                let valid <- C.finite(bound)
                if not valid || bound < 0.0 then
                    return D.Err(C.InvalidClockMap)
                else
                    if abs(slope * target / source - 1.0) <= bound then
                        return D.Ok(true)
                    else
                        return D.Err(C.UnitMismatch)

export define affine[C0 : Type, C1 : Type](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), scale : Real, offset : Real, drift_bound : D.Option[Real]) : D.Result[C.Problem, ClockMap[C0, C1]] !{} =
    let same <- C.same_run[C0, C1, C.Metric, C.Metric](source, target)
    let source_unit <- C.seconds_per_unit[C0](source)
    let target_unit <- C.seconds_per_unit[C1](target)
    let units <- valid_units(source_unit, target_unit)
    let origin <- C.finite(offset)
    if not same then
        return D.Err(C.WrongRun)
    else
        if not units || not origin then
            return D.Err(C.InvalidClockMap)
        else
            let checked <- slope_ok(scale, source_unit, target_unit, drift_bound)
            case checked
                D.Ok(_) =>
                    return D.Ok(Affine(source, target, scale, offset))
                D.Err(problem) =>
                    return D.Err(problem)

define check_knots[k : Nat](used : Int, xs : Real[Fin k], ys : Real[Fin k], source : Real, target : Real, tolerance : D.Option[Real]) : D.Result[C.Problem, Bool] !{} =
    let size <- G.count[k]()
    if used < 2 || used > size then
        return D.Err(C.NonIncreasingKnots)
    else
        let bound <- Math.inf()
        let limits <- tolerance_of(tolerance)
        let next = for j : Fin k. min(int(j) + 1, size - 1)
        let finite = for j : Fin k. -bound < xs[j] && xs[j] < bound && -bound < ys[j] && ys[j] < bound && -bound < xs[next[j]] && xs[next[j]] < bound && -bound < ys[next[j]] && ys[next[j]] < bound
        let increasing = for j : Fin k. xs[j] < xs[next[j]] && ys[j] < ys[next[j]]
        let gaps = for j : Fin k. xs[next[j]] - xs[j]
        let slopes = for j : Fin k. (ys[next[j]] - ys[j]) / select(gaps[j] != 0.0, gaps[j], 1.0)
        let positive = for j : Fin k. -bound < slopes[j] && slopes[j] < bound && slopes[j] > 0.0
        let within = for j : Fin k. not limits[0] || abs(slopes[j] * target / source - 1.0) <= limits[2]
        let code = for j : Fin k. select(int(j) >= used - 1, 0, select(not finite[j], 1, select(not increasing[j], 2, select(not positive[j] || not limits[1], 1, select(not within[j], 3, 0)))))
        if sum(code) == 0 then
            return D.Ok(true)
        else
            let first = argmax(for j : Fin k. real(int(code[j] > 0)))
            if code[first] == 2 then
                return D.Err(C.NonIncreasingKnots)
            else
                if code[first] == 3 then
                    return D.Err(C.UnitMismatch)
                else
                    return D.Err(C.InvalidClockMap)

# Whether a tolerance is given, whether it is valid, and its value.
define tolerance_of(tolerance : D.Option[Real]) : Bool * Bool * Real !{} =
    case tolerance
        D.None =>
            return (false, true, 0.0)
        D.Some(value) =>
            let valid <- C.finite(value)
            return (true, valid && value >= 0.0, select(valid, value, 0.0))

export define piecewise_prefix[C0 : Type, C1 : Type, k : Nat](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), used : Int, xs : Real[Fin k], ys : Real[Fin k], drift_bound : D.Option[Real]) : D.Result[C.Problem, ClockMap[C0, C1]] !{} =
    let same <- C.same_run[C0, C1, C.Metric, C.Metric](source, target)
    let source_unit <- C.seconds_per_unit[C0](source)
    let target_unit <- C.seconds_per_unit[C1](target)
    let units <- valid_units(source_unit, target_unit)
    if not same then
        return D.Err(C.WrongRun)
    else
        if not units then
            return D.Err(C.InvalidClockMap)
        else
            let checked <- check_knots[k](used, xs, ys, source_unit, target_unit, drift_bound)
            case checked
                D.Ok(_) =>
                    return D.Ok(Piecewise(source, target, used, xs, ys))
                D.Err(problem) =>
                    return D.Err(problem)

export define piecewise[C0 : Type, C1 : Type, k : Nat](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), xs : Real[Fin k], ys : Real[Fin k], drift_bound : D.Option[Real]) : D.Result[C.Problem, ClockMap[C0, C1]] !{} =
    let size <- G.count[k]()
    piecewise_prefix[C0, C1, k](source, target, size, xs, ys, drift_bound)

export define validate[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : D.Result[C.Problem, ClockMap[C0, C1]] !{} =
    case m
        Affine(source, target, scale, offset) =>
            affine[C0, C1](source, target, scale, offset, D.None)
        Piecewise[k](source, target, used, xs, ys) =>
            piecewise_prefix[C0, C1, k](source, target, used, xs, ys, D.None)
```

## Evaluation and inversion

`at` evaluates a map at a reading of its source clock. For a piecewise map, the segment that contains $t$ is found by counting the interior knots $x_1, \ldots, x_{c-2}$ that do not exceed $t$, which also selects the first or last segment for a reading outside the knots. `invert` gives the map in the other direction. The inverse of $t \mapsto a t + b$ has slope $1/a$ and offset $-b/a$, and the inverse of a piecewise map exchanges the coordinates of each knot. `shift` translates a clock by a constant.

```qvr
define segment[k : Nat](used : Int, xs : Real[Fin k], ys : Real[Fin k], x : Real) : Real !{} =
    let i = sum(for j : Fin k. int(int(j) >= 1 && int(j) <= used - 2 && xs[j] <= x))
    return ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i])

export define at[C0 : Type, C1 : Type](m : ClockMap[C0, C1], time : Real) : Real !{} =
    case m
        Affine(_, _, scale, offset) =>
            return scale * time + offset
        Piecewise[k](_, _, used, xs, ys) =>
            segment[k](used, xs, ys, time)

export define invert[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : ClockMap[C1, C0] !{} =
    case m
        Affine(source, target, scale, offset) =>
            return Affine(target, source, 1.0 / scale, -offset / scale)
        Piecewise[k](source, target, used, xs, ys) =>
            return Piecewise[C1, C0, k](target, source, used, ys, xs)

export define shift[C0 : Type](clock : C.Clock[C0](C.Metric), by : Real) : ClockMap[C0, C0] !{} =
    return Affine(clock, clock, 1.0, by)
```

## Examples

The test checks that a millisecond clock maps to a seconds clock with a slope of $0.001$, and that each kind of invalid map is refused with the corresponding problem.

```qvr
family Presentation : Type
    constructor Presentation : Presentation
family Acquisition : Type
    constructor Acquisition : Acquisition

define compact_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let other : C.Run = {session = "s", run = "2"}
    let ms = C.MetricClock(Presentation, run, "presentation", 0.001)
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let elsewhere = C.MetricClock(Acquisition, other, "acquisition", 1.0)
    let good <- affine[Presentation, Acquisition](ms, seconds, 0.001, 0.25, D.Some(0.0))
    let bad <- affine[Presentation, Acquisition](ms, seconds, 1.0, 0.25, D.Some(0.0))
    let reversed <- affine[Presentation, Acquisition](ms, seconds, -0.001, 0.25, D.None)
    let wrong <- affine[Presentation, Acquisition](ms, elsewhere, 0.001, 0.25, D.None)
    let nonincreasing <- piecewise[Acquisition, Acquisition, 2](seconds, seconds, [0.0, 0.0], [0.0, 1.0], D.None)
    case (good, bad, reversed, wrong, nonincreasing)
        (D.Ok(calibration), D.Err(C.UnitMismatch), D.Err(C.InvalidClockMap), D.Err(C.WrongRun), D.Err(C.NonIncreasingKnots)) =>
            let mapped <- at[Presentation, Acquisition](calibration, 500.0)
            return abs(mapped - 0.75) < 1.0e-12
        _ =>
            return false

test "a metric calibration validates units, range, and knots" [numbers=float64] =
    expect compact_tests()
```

[`clocks.composition`](composition.qvr.md) composes and compares maps, and [`clocks.sync`](sync.qvr.md) estimates maps from matched readings of two clocks.
