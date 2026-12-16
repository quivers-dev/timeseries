# Clock maps

A *clock map* converts readings on two metric clocks within one run. An affine map sends $t$ to $a t+b$ with $a>0$. A piecewise affine map interpolates between knots $(x_i,y_i)$, with both coordinate sequences increasing strictly. It extends its first and last segments outside the knots.

For source and target units $u$ and $v$, a unit-aware map requires each slope $a$ to satisfy $|av/u-1|\leq\epsilon$. A calibration that accounts for known rate drift provides a nonnegative tolerance $\epsilon$. A time warp can omit the tolerance while retaining the checks on finiteness and order.

Composition of affine maps sends $(a_2,b_2),(a_1,b_1)$ to $(a_2a_1,a_2b_1+b_2)$. In a piecewise composite, the first map's knots and the preimages of the second map's knots determine the output segments. Inversion swaps the two axes of each knot and replaces affine coefficients by $(1/a,-b/a)$.

```qvr
import clocks as C
import clocks.grids as G
import std.data as D

export family ClockMap[C0 : Type, C1 : Type] : Type
    constructor Affine : C.Clock[C0](C.Metric) * C.Clock[C1](C.Metric) * Real * Real -> ClockMap[C0, C1]
    constructor Piecewise : C.Clock[C0](C.Metric) * C.Clock[C1](C.Metric) * D.List[Real * Real] -> ClockMap[C0, C1]

export define source_of[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : C.Clock[C0](C.Metric) !{} =
    case m
        Affine(source, _, _, _) =>
            return source
        Piecewise(source, _, _) =>
            return source

export define target_of[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : C.Clock[C1](C.Metric) !{} =
    case m
        Affine(_, target, _, _) =>
            return target
        Piecewise(_, target, _) =>
            return target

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

define check_segments(previous : Real * Real, rest : D.List[Real * Real], source : Real, target : Real, bound : D.Option[Real]) : D.Result[C.Problem, Bool] !{} =
    case (previous, rest)
        (_, D.Nil) =>
            return D.Ok(true)
        ((x0, y0), D.Cons((x1, y1), tail)) =>
            let fx0 <- C.finite(x0)
            let fy0 <- C.finite(y0)
            let fx1 <- C.finite(x1)
            let fy1 <- C.finite(y1)
            if not (fx0 && fy0 && fx1 && fy1) then
                return D.Err(C.InvalidClockMap)
            else
                if x0 >= x1 || y0 >= y1 then
                    return D.Err(C.NonIncreasingKnots)
                else
                    let slope = (y1 - y0) / (x1 - x0)
                    let checked <- slope_ok(slope, source, target, bound)
                    case checked
                        D.Err(problem) =>
                            return D.Err(problem)
                        D.Ok(_) =>
                            check_segments((x1, y1), tail, source, target, bound)

export define piecewise[C0 : Type, C1 : Type](source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric), knots : D.List[Real * Real], drift_bound : D.Option[Real]) : D.Result[C.Problem, ClockMap[C0, C1]] !{} =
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
            case knots
                D.Cons(first, D.Cons(second, rest)) =>
                    let checked <- check_segments(first, D.Cons(second, rest), source_unit, target_unit, drift_bound)
                    case checked
                        D.Ok(_) =>
                            return D.Ok(Piecewise(source, target, knots))
                        D.Err(problem) =>
                            return D.Err(problem)
                _ =>
                    return D.Err(C.NonIncreasingKnots)

export define validate[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : D.Result[C.Problem, ClockMap[C0, C1]] !{} =
    case m
        Affine(source, target, scale, offset) =>
            affine[C0, C1](source, target, scale, offset, D.None)
        Piecewise(source, target, knots) =>
            piecewise[C0, C1](source, target, knots, D.None)

define segment(knots : D.List[Real * Real], x : Real) : Real !{} =
    case knots
        D.Cons((x0, y0), D.Cons((x1, y1), D.Nil)) =>
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        D.Cons((x0, y0), D.Cons((x1, y1), rest)) =>
            if x < x1 then
                return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            else
                segment(D.Cons((x1, y1), rest), x)
        _ =>
            return x

export define at[C0 : Type, C1 : Type](m : ClockMap[C0, C1], time : Real) : Real !{} =
    case m
        Affine(_, _, scale, offset) =>
            return scale * time + offset
        Piecewise(_, _, knots) =>
            segment(knots, time)

define swap_knots(knots : D.List[Real * Real]) : D.List[Real * Real] !{} =
    case knots
        D.Nil =>
            return D.Nil
        D.Cons((x, y), rest) =>
            let tail <- swap_knots(rest)
            return D.Cons((y, x), tail)

export define invert[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : ClockMap[C1, C0] !{} =
    case m
        Affine(source, target, scale, offset) =>
            return Affine(target, source, 1.0 / scale, -offset / scale)
        Piecewise(source, target, knots) =>
            let swapped <- swap_knots(knots)
            return Piecewise(target, source, swapped)

export define shift[C0 : Type](clock : C.Clock[C0](C.Metric), by : Real) : ClockMap[C0, C0] !{} =
    return Affine(clock, clock, 1.0, by)

define knots_of[C0 : Type, C1 : Type](m : ClockMap[C0, C1]) : D.List[Real * Real] !{} =
    case m
        Affine(_, _, _, _) =>
            return D.Nil
        Piecewise(_, _, knots) =>
            return knots

define knot_x(knots : D.List[Real * Real]) : D.List[Real] !{} =
    case knots
        D.Nil =>
            return D.Nil
        D.Cons((x, _), rest) =>
            let tail <- knot_x(rest)
            return D.Cons(x, tail)

define inverse_knots[C0 : Type, C1 : Type](inverse : ClockMap[C0, C1], knots : D.List[Real * Real], xs : D.List[Real]) : D.List[Real] !{} =
    case knots
        D.Nil =>
            return xs
        D.Cons((x, _), rest) =>
            let source <- at[C0, C1](inverse, x)
            inverse_knots[C0, C1](inverse, rest, D.Cons(source, xs))

define order_time(a : Real, b : Real) : Int !{} =
    if a < b then
        return -1
    else
        if a > b then
            return 1
        else
            return 0

define composed_knots[C0 : Type, C1 : Type, C2 : Type](g : ClockMap[C1, C2], f : ClockMap[C0, C1], times : D.List[Real]) : D.List[Real * Real] !{} =
    case times
        D.Nil =>
            return D.Nil
        D.Cons(x, rest) =>
            let tail <- composed_knots[C0, C1, C2](g, f, rest)
            let middle <- at[C0, C1](f, x)
            let y <- at[C1, C2](g, middle)
            case tail
                D.Cons((next, _), _) =>
                    if x == next then
                        return tail
                    else
                        return D.Cons((x, y), tail)
                D.Nil =>
                    return D.Cons((x, y), D.Nil)

export define compose[C0 : Type, C1 : Type, C2 : Type](g : ClockMap[C1, C2], f : ClockMap[C0, C1]) : D.Result[C.Problem, ClockMap[C0, C2]] !{} =
    let first <- validate[C0, C1](f)
    let second <- validate[C1, C2](g)
    case (first, second)
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)
        (D.Ok(_), D.Ok(_)) =>
            let middle <- target_of[C0, C1](f)
            let following <- source_of[C1, C2](g)
            let run <- C.same_run[C1, C1, C.Metric, C.Metric](middle, following)
            let matches <- C.same_metric[C1](middle, following)
            if not run then
                return D.Err(C.WrongRun)
            else
                if not matches then
                    return D.Err(C.UnitMismatch)
                else
                    case (f, g)
                        (Affine(source, _, a, b), Affine(_, target, c, d)) =>
                            affine[C0, C2](source, target, c * a, c * b + d, D.None)
                        _ =>
                            let source <- source_of[C0, C1](f)
                            let target <- target_of[C1, C2](g)
                            let inverse <- invert[C0, C1](f)
                            let f_knots <- knots_of[C0, C1](f)
                            let g_knots <- knots_of[C1, C2](g)
                            let f_x <- knot_x(f_knots)
                            let locations <- inverse_knots[C1, C0](inverse, g_knots, f_x)
                            let ordered <- D.sort[Real](order_time, locations)
                            let knots <- composed_knots[C0, C1, C2](g, f, ordered)
                            piecewise[C0, C2](source, target, knots, D.None)

define agree_over[C0 : Type, C1 : Type, n : Nat](f : ClockMap[C0, C1], g : ClockMap[C0, C1], times : Real[Fin n], position : Int, size : Int, tolerance : Real) : Bool !{} =
    if position == size then
        return true
    else
        let a <- at[C0, C1](f, times[position])
        let b <- at[C0, C1](g, times[position])
        if abs(a - b) <= tolerance then
            agree_over[C0, C1, n](f, g, times, position + 1, size, tolerance)
        else
            return false

export define agree[C0 : Type, C1 : Type, n : Nat](f : ClockMap[C0, C1], g : ClockMap[C0, C1], times : Real[Fin n], tolerance : Real) : Bool !{} =
    let size <- G.count[n]()
    agree_over[C0, C1, n](f, g, times, 0, size, tolerance)

```

The checked constructors and `validate` enforce the domain assumptions used by `at`, `invert`, and `shift`. The constructors also permit matching on the representation. A caller who accepts a map built directly should validate it before applying it to a recording.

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
    let nonincreasing <- piecewise[Acquisition, Acquisition](seconds, seconds, D.Cons((0.0, 0.0), D.Cons((0.0, 1.0), D.Nil)), D.None)
    case (good, bad, reversed, wrong, nonincreasing)
        (D.Ok(calibration), D.Err(C.UnitMismatch), D.Err(C.InvalidClockMap), D.Err(C.WrongRun), D.Err(C.NonIncreasingKnots)) =>
            let mapped <- at[Presentation, Acquisition](calibration, 500.0)
            return abs(mapped - 0.75) < 1.0e-12
        _ =>
            return false

define composed_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let a = Affine(seconds, seconds, 2.0, 1.0)
    let b = Affine(seconds, seconds, 0.5, 0.25)
    let knots = D.Cons((0.0, 0.0), D.Cons((1.0, 2.0), D.Cons((3.0, 3.0), D.Nil)))
    let warp <- piecewise[Acquisition, Acquisition](seconds, seconds, knots, D.None)
    let direct <- compose[Acquisition, Acquisition, Acquisition](b, a)
    case (warp, direct)
        (D.Ok(w), D.Ok(m)) =>
            let start <- at[Acquisition, Acquisition](m, 1.0)
            let end <- at[Acquisition, Acquisition](m, 3.0)
            let beyond <- at[Acquisition, Acquisition](w, 5.0)
            let inv <- invert[Acquisition, Acquisition](w)
            let original <- at[Acquisition, Acquisition](inv, 2.5)
            let comp <- compose[Acquisition, Acquisition, Acquisition](w, inv)
            case comp
                D.Ok(identity) =>
                    let check <- agree[Acquisition, Acquisition, 3](identity, Affine(seconds, seconds, 1.0, 0.0), [0.5, 2.0, 5.0], 1.0e-12)
                    return start == 1.75 && end == 3.75 && beyond == 4.0 && original == 2.0 && check
                D.Err(_) =>
                    return false
        _ =>
            return false

test "a metric calibration validates units, range, and knots" [numbers=float64] =
    expect compact_tests()

test "affine and piecewise maps compose and invert" [numbers=float64] =
    expect composed_tests()
```
