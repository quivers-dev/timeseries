---
title: "Clock maps"
description: "Checked affine and piecewise affine maps between metric clocks in one run, which can be evaluated, inverted, and composed."
---

A reading on one device can be compared with a reading on another only after it has been converted to the other's time base, and the conversion must allow for the two devices' different origins, units, and rates without reordering events. A clock map is such a conversion: it gives, for every reading of its source clock, what another metric clock in the same run reads at that moment. All of the maps in this module are strictly increasing, so they preserve the order of events and have inverses of the same kind.

## Affine and piecewise affine maps

Two clocks that run at constant rates are related by an affine map

$$f(t) = a\,t + b, \qquad a > 0.$$

When the relative rate changes during a run, a piecewise affine map interpolates linearly between knots $(x_0, y_0), \ldots, (x_n, y_n)$, with both coordinates strictly increasing:

$$f(t) = y_i + \frac{y_{i+1} - y_i}{x_{i+1} - x_i}\,(t - x_i), \qquad x_i \leq t < x_{i+1}.$$

Outside the knots the map extends its first and last segments, so that it is defined and increasing on every finite reading.

A piecewise map holds its knots in two columns of some length $k$, together with the number $c \le k$ of knots in use, which occupy the first $c$ rows. `piecewise` fills both columns, so that $c = k$. Composition and the segmentwise fits in [`clocks.sync`](sync.qvr.md) produce a number of knots that is known only when the program runs, and they hold it in columns of a fixed capacity, as the builtins `compact` and `filter` do for a count of that kind. Since the length of the columns belongs to the constructor and is absent from the type, a map with any number of knots has the type `ClockMap[C0, C1]`.

The slope of a map is constrained when both clocks keep physical time. If the source has a unit of $u$ seconds and the target a unit of $v$ seconds, then $a = u/v$ up to the relative drift of the two devices. The constructors thus take an optional tolerance $\epsilon \geq 0$ and require each slope to satisfy

$$\left|\frac{a\,v}{u} - 1\right| \leq \epsilon.$$

With a tolerance, a map whose slope was computed for milliseconds is refused between clocks whose units are seconds. Without one, the slope need only be finite and positive, which suits a time warp whose target does not keep physical time.

The definitions below declare the two kinds of map and the functions that read the source and target clocks of a map.

```qvr
import clocks as C
import clocks.grids as G
import std.data as D
import std.math as Math

export family ClockMap[C0 : Type, C1 : Type] : Type
    constructor Affine : C.Clock[C0](C.Metric), C.Clock[C1](C.Metric), Real, Real -> ClockMap[C0, C1]
    constructor Piecewise[k : Nat] : C.Clock[C0](C.Metric), C.Clock[C1](C.Metric), Int, Real[Fin k], Real[Fin k] -> ClockMap[C0, C1]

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

`affine` and `piecewise` return a map only when four conditions hold: the two clocks share a run, every number is finite, every slope is positive, and every slope meets the tolerance when one is given. `affine` checks these in a fixed order. Clocks from different runs give `WrongRun`; a unit that is not finite and positive, or an offset that is not finite, gives `InvalidClockMap`; and the slope is checked last, giving `InvalidClockMap` when it is not finite and positive or when the tolerance is negative or not finite, and `UnitMismatch` when it lies outside a valid tolerance.

`piecewise` makes the same checks of the run and the units as `affine`, with the same problems. It then checks every adjacent pair of knots in one pass and reports the problem of the first pair that fails. For that pair, a coordinate that is not finite is `InvalidClockMap`, coordinates that do not both increase are `NonIncreasingKnots`, a slope that overflows or a tolerance that is negative or not finite is again `InvalidClockMap`, and a slope outside a valid tolerance is `UnitMismatch`. A map with fewer than two knots in use, or with more knots in use than its columns hold, is also `NonIncreasingKnots`.

`piecewise_prefix` builds a map from the first `used` rows of two knot columns, for callers that hold a number of knots known only at run time in columns of fixed capacity. The rows after the first `used` are ignored by every check. `validate` repeats every check except the tolerance on a map that already exists.

The constructors `Affine` and `Piecewise` are exported so that a program can match on them. A map built with them directly should be passed through `validate` before use, since `at` and `invert` assume the conditions above and do not check them.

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
            let first = argmax(for j : Fin k. int(code[j] > 0))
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

`at` evaluates a map at a reading of its source clock. For a piecewise map, the index of the segment that contains $t$ is the number of interior knots $x_1, \ldots, x_{c-2}$ that do not exceed $t$. A reading below $x_1$ thus selects the first segment and a reading at or above $x_{c-2}$ the last, which gives the extension outside the knots without a separate case.

`invert` returns the map in the other direction. The inverse of $t \mapsto a t + b$ has slope $1/a$ and offset $-b/a$, and the inverse of a piecewise map exchanges the two coordinates of each knot. `shift` returns the map that adds a constant to every reading of a clock. Neither `invert` nor `shift` checks its result, so a shift by a value that is not finite yields a map that `validate` refuses.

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

The first test builds an affine map from a clock in milliseconds to a clock in seconds with a slope of $0.001$, an offset of $0.25$, and a tolerance of zero, and checks that $500$ maps to $0.75$ to within $10^{-12}$. It then checks that each of four invalid maps is refused with its own problem: a slope of $1$ between the same clocks under the zero tolerance (`UnitMismatch`), a negative slope (`InvalidClockMap`), a target in another run (`WrongRun`), and two knots with equal source coordinates (`NonIncreasingKnots`).

The second test evaluates a piecewise map with the knots $0, 1, 3$ and values $0, 2, 3$ inside and beyond its knots, giving $-2$ at $-1$, $1$ at $0.5$, $2.5$ at $2$, and $4$ at $5$. It accepts the map under a drift bound of $1.5$ and refuses it under $0.6$ with `UnitMismatch`, and it requires `InvalidClockMap` for an infinite knot. It also checks `validate`, which refuses target knots that decrease, a negative affine slope, and a shift by infinity, and which accepts a shift of $0.5$ seconds, under which $1$ maps to $1.5$.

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

define piecewise_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let infinite <- Math.inf()
    let warp <- piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, 1.0, 3.0], [0.0, 2.0, 3.0], D.Some(1.5))
    let narrow <- piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, 1.0, 3.0], [0.0, 2.0, 3.0], D.Some(0.6))
    let unbounded <- piecewise[Acquisition, Acquisition, 2](seconds, seconds, [0.0, infinite], [0.0, 1.0], D.None)
    let decreasing <- validate[Acquisition, Acquisition](Piecewise[Acquisition, Acquisition, 2](seconds, seconds, 2, [0.0, 1.0], [1.0, 0.0]))
    let reversed <- validate[Acquisition, Acquisition](Affine(seconds, seconds, -1.0, 0.0))
    let half <- shift[Acquisition](seconds, 0.5)
    let away <- shift[Acquisition](seconds, infinite)
    let moved <- validate[Acquisition, Acquisition](half)
    let escaped <- validate[Acquisition, Acquisition](away)
    case (warp, narrow, unbounded, decreasing, reversed, moved, escaped)
        (D.Ok(w), D.Err(C.UnitMismatch), D.Err(C.InvalidClockMap), D.Err(C.NonIncreasingKnots), D.Err(C.InvalidClockMap), D.Ok(s), D.Err(C.InvalidClockMap)) =>
            let before <- at[Acquisition, Acquisition](w, -1.0)
            let inside <- at[Acquisition, Acquisition](w, 0.5)
            let later <- at[Acquisition, Acquisition](w, 2.0)
            let after <- at[Acquisition, Acquisition](w, 5.0)
            let shifted <- at[Acquisition, Acquisition](s, 1.0)
            return abs(before + 2.0) < 1.0e-12 && abs(inside - 1.0) < 1.0e-12 && abs(later - 2.5) < 1.0e-12 && abs(after - 4.0) < 1.0e-12 && abs(shifted - 1.5) < 1.0e-12
        _ =>
            return false

test "piecewise maps evaluate inside and beyond their knots, and validation refuses invalid maps" [numbers=float64] =
    expect piecewise_tests()
```

No test in this module uses a prefix shorter than its columns. The tests in [`clocks.composition`](composition.qvr.md) and [`clocks.sync`](sync.qvr.md) do so: the former module composes and compares maps, and the latter estimates maps from matched readings of two clocks.

## Laws

The clock maps of one run compose and invert, and so they form a [groupoid](https://ncatlab.org/nlab/show/groupoid) whose objects are the clocks of the run. Its laws quantify over real slopes, offsets, and times, which no finite model of a theory can enumerate, and so this module and [`clocks.composition`](composition.qvr.md) state them as properties that `qvr test` evaluates at listed values.

The two properties below check that `invert` gives the inverse of a map at listed slopes, offsets, knots, and times. For an affine map, applying the map and then its inverse returns the original time, and inverting twice gives back a map with the original values, both to within $10^{-12}$ relative to the size of the times. The property runs at five slopes, three offsets, and four times (60 assignments).

For a piecewise map through three knots, the round trip returns the original time at points before the first knot, between the knots, and beyond the last one, where the map extends its first and last segments. This property runs at three values of each source gap, two of each target gap, and five times (180 assignments).

```qvr
define affine_round_trip(scale : Real, offset : Real, time : Real) : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let forward = Affine(seconds, seconds, scale, offset)
    let backward <- invert[Acquisition, Acquisition](forward)
    let image <- at[Acquisition, Acquisition](forward, time)
    let source <- at[Acquisition, Acquisition](backward, image)
    let twice <- invert[Acquisition, Acquisition](backward)
    let again <- at[Acquisition, Acquisition](twice, time)
    return abs(source - time) <= 1.0e-12 * (1.0 + abs(time) + abs(offset) / scale) && abs(again - image) <= 1.0e-12 * (1.0 + abs(image))

property "inverting an affine map undoes it, and inverting twice restores it" [numbers=float64] forall (scale : Real in [1/4, 1/2, 1, 2, 1000], offset : Real in [-3, 0, 5/2], time : Real in [-7, 0, 1/3, 12]) =
    expect affine_round_trip(scale, offset, time)

define piecewise_round_trip(first : Real, second : Real, rise : Real, climb : Real, time : Real) : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let built <- piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, first, first + second], [0.0, rise, rise + climb], D.None)
    case built
        D.Ok(forward) =>
            let backward <- invert[Acquisition, Acquisition](forward)
            let image <- at[Acquisition, Acquisition](forward, time)
            let source <- at[Acquisition, Acquisition](backward, image)
            return abs(source - time) <= 1.0e-12 * (1.0 + abs(time))
        D.Err(_) =>
            return false

property "inverting a piecewise map undoes it inside and beyond its knots" [numbers=float64] forall (first : Real in [1/2, 1, 3], second : Real in [1/2, 1, 3], rise : Real in [1/4, 2], climb : Real in [1/4, 2], time : Real in [-1, 0, 1/2, 2, 9]) =
    expect piecewise_round_trip(first, second, rise, climb, time)
```
