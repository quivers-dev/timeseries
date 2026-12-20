---
title: "Composing and comparing clock maps"
description: "Composes affine and piecewise affine clock maps through a shared intermediate clock, and checks whether two maps agree at given readings."
---

A study often relates more than two clocks. A presentation computer, an amplifier and an eye tracker may each be calibrated against a session clock, and a reading on one device's clock is then carried to another's through the session. This module composes [clock maps](maps.qvr.md) along such a chain and compares two maps at chosen readings.

## Composition

For $f : C_0 \to C_1$ and $g : C_1 \to C_2$, `compose(g, f)` is $g \circ f$. When both are affine with coefficients $(a, b)$ and $(c, d)$, the composite has coefficients $(ca,\ cb + d)$. Otherwise the composite is piecewise affine, and its slope can change only at a knot of $f$ or at a point that $f$ sends to a knot of $g$. Its knots are thus

$$\{x_i\} \cup \{f^{-1}(x'_j)\},$$

where the $x_i$ are the source coordinates of $f$'s knots and the $x'_j$ those of $g$'s. The two maps must agree on the run and the unit of the intermediate clock.

`compose` places the knots of $f$ and the preimages of the knots of $g$ in one column whose capacity is the sum of the capacities of their columns. An affine map contributes a column of one unused row. It sorts the column, keeps one entry from each run of equal readings, and moves the entries it keeps to the front with a second sort. The composite is then evaluated at each kept reading.

```qvr
import clocks as C
import clocks.maps as M
import std.data as D
import std.math as Math

define composed[C0 : Type, C1 : Type, C2 : Type, k1 : Nat, k2 : Nat](g : M.ClockMap[C1, C2], f : M.ClockMap[C0, C1], used_f : Int, fx : Real[Fin k1], used_g : Int, gx : Real[Fin k2]) : D.Result[C.Problem, M.ClockMap[C0, C2]] !{} =
    let source <- M.source_of[C0, C1](f)
    let target <- M.target_of[C1, C2](g)
    let bound <- Math.inf()
    let pulled <- traverse(gx, x -> preimage(x))
    let first = length(fx)
    let second = length(gx)
    let candidates = for i : Fin nat_add(k1, k2). select(int(i) < first, fx[min(int(i), first - 1)], pulled[min(max(int(i) - first, 0), second - 1)])
    let valid = for i : Fin nat_add(k1, k2). (int(i) < first && int(i) < used_f) || (int(i) >= first && int(i) - first < used_g)
    let ordered = sort(for i : Fin nat_add(k1, k2). select(valid[i], candidates[i], bound))
    let size = length(ordered)
    let keep = for i : Fin nat_add(k1, k2). ordered[i] < bound && (int(i) == size - 1 || ordered[i] != ordered[min(int(i) + 1, size - 1)])
    let packed = sort(for i : Fin nat_add(k1, k2). select(keep[i], ordered[i], bound))
    let used = sum(for i : Fin nat_add(k1, k2). int(keep[i]))
    let xs = for i : Fin nat_add(k1, k2). select(int(i) < used, packed[i], 0.0)
    let mapped <- traverse(xs, x -> through(x))
    let ys = for i : Fin nat_add(k1, k2). select(int(i) < used, mapped[i], 0.0)
    M.piecewise_prefix[C0, C2, nat_add(k1, k2)](source, target, used, xs, ys, D.None)
where
    define preimage(x : Real) : Real !{} =
        let inverse <- M.invert[C0, C1](f)
        M.at[C1, C0](inverse, x)
    define through(x : Real) : Real !{} =
        let middle <- M.at[C0, C1](f, x)
        M.at[C1, C2](g, middle)

export define compose[C0 : Type, C1 : Type, C2 : Type](g : M.ClockMap[C1, C2], f : M.ClockMap[C0, C1]) : D.Result[C.Problem, M.ClockMap[C0, C2]] !{} =
    let first <- M.validate[C0, C1](f)
    let second <- M.validate[C1, C2](g)
    case (first, second)
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)
        (D.Ok(_), D.Ok(_)) =>
            let middle <- M.target_of[C0, C1](f)
            let following <- M.source_of[C1, C2](g)
            let run <- C.same_run[C1, C1, C.Metric, C.Metric](middle, following)
            let matches <- C.same_metric[C1](middle, following)
            if not run then
                return D.Err(C.WrongRun)
            else
                if not matches then
                    return D.Err(C.UnitMismatch)
                else
                    case (f, g)
                        (M.Affine(source, _, a, b), M.Affine(_, target, c, d)) =>
                            M.affine[C0, C2](source, target, c * a, c * b + d, D.None)
                        (M.Affine(_, _, _, _), M.Piecewise[k](_, _, used, xs, _)) =>
                            composed[C0, C1, C2, 1, k](g, f, 0, [0.0], used, xs)
                        (M.Piecewise[k](_, _, used, xs, _), M.Affine(_, _, _, _)) =>
                            composed[C0, C1, C2, k, 1](g, f, used, xs, 0, [0.0])
                        (M.Piecewise[k1](_, _, used_f, fx, _), M.Piecewise[k2](_, _, used_g, gx, _)) =>
                            composed[C0, C1, C2, k1, k2](g, f, used_f, fx, used_g, gx)
```

## Comparing maps

`agree` checks whether two maps agree to within a tolerance at each of the given readings.

```qvr
export define agree[C0 : Type, C1 : Type, n : Nat](f : M.ClockMap[C0, C1], g : M.ClockMap[C0, C1], times : Real[Fin n], tolerance : Real) : Bool !{} =
    let a <- traverse(times, t -> at_f(t))
    let b <- traverse(times, t -> at_g(t))
    return sum(for i : Fin n. int(abs(a[i] - b[i]) <= tolerance)) == length(times)
where
    define at_f(t : Real) : Real !{} =
        M.at[C0, C1](f, t)
    define at_g(t : Real) : Real !{} =
        M.at[C0, C1](g, t)

```

## Examples

The first test composes two affine maps and inverts a map with three knots, checking that $f \circ f^{-1}$ is the identity at points inside and outside the knots. The second composes two piecewise maps whose knots partly coincide. The composite has the four distinct knots $0, 1, 2, 3$ in a column of capacity six, and it agrees with applying the two maps in turn.

```qvr
family Acquisition : Type
    constructor Acquisition : Acquisition

define composed_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let a = M.Affine(seconds, seconds, 2.0, 1.0)
    let b = M.Affine(seconds, seconds, 0.5, 0.25)
    let warp <- M.piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, 1.0, 3.0], [0.0, 2.0, 3.0], D.None)
    let direct <- compose[Acquisition, Acquisition, Acquisition](b, a)
    case (warp, direct)
        (D.Ok(w), D.Ok(m)) =>
            let start <- M.at[Acquisition, Acquisition](m, 1.0)
            let end <- M.at[Acquisition, Acquisition](m, 3.0)
            let beyond <- M.at[Acquisition, Acquisition](w, 5.0)
            let inv <- M.invert[Acquisition, Acquisition](w)
            let original <- M.at[Acquisition, Acquisition](inv, 2.5)
            let comp <- compose[Acquisition, Acquisition, Acquisition](w, inv)
            case comp
                D.Ok(identity) =>
                    let check <- agree[Acquisition, Acquisition, 3](identity, M.Affine(seconds, seconds, 1.0, 0.0), [0.5, 2.0, 5.0], 1.0e-12)
                    return start == 1.75 && end == 3.75 && beyond == 4.0 && original == 2.0 && check
                D.Err(_) =>
                    return false
        _ =>
            return false

define chained_tests() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let first <- M.piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, 1.0, 3.0], [0.0, 2.0, 3.0], D.None)
    let second <- M.piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, 2.5, 3.0], [0.0, 1.0, 4.0], D.None)
    case (first, second)
        (D.Ok(f), D.Ok(g)) =>
            let chained <- compose[Acquisition, Acquisition, Acquisition](g, f)
            let middle <- M.at[Acquisition, Acquisition](f, 1.5)
            let direct <- M.at[Acquisition, Acquisition](g, middle)
            let later <- M.at[Acquisition, Acquisition](f, 2.5)
            let other <- M.at[Acquisition, Acquisition](g, later)
            case chained
                D.Ok(h) =>
                    let at_middle <- M.at[Acquisition, Acquisition](h, 1.5)
                    let at_later <- M.at[Acquisition, Acquisition](h, 2.5)
                    case h
                        M.Piecewise(_, _, used, _, _) =>
                            return used == 4 && abs(at_middle - direct) < 1.0e-12 && abs(at_later - other) < 1.0e-12 && abs(direct - 0.9) < 1.0e-12 && abs(other - 2.5) < 1.0e-12
                        _ =>
                            return false
                D.Err(_) =>
                    return false
        _ =>
            return false

test "affine and piecewise maps compose and invert" [numbers=float64] =
    expect composed_tests()

test "composing piecewise maps keeps each distinct knot once" [numbers=float64] =
    expect chained_tests()
```
