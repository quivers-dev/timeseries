---
title: "Composing and comparing clock maps"
description: "Composes affine and piecewise affine clock maps through a shared intermediate clock, and checks whether two maps agree at given readings."
---

A reading must sometimes be converted between two devices that were never calibrated against each other. A study often relates more than two clocks: a presentation computer, an amplifier, and an eye tracker may each be calibrated against a session clock, and a reading on one device's clock can then be converted to another's only through the session clock. This module composes [clock maps](maps.qvr.md) along such a chain and compares two maps at chosen readings.

## Composition

For $f : C_0 \to C_1$ and $g : C_1 \to C_2$, `compose(g, f)` is $g \circ f$. When both are affine, with coefficients $(a, b)$ for $f$ and $(c, d)$ for $g$, the composite is affine with coefficients $(ca,\ cb + d)$. Otherwise the composite is piecewise affine, and its slope can change only at a knot of $f$ or at a point that $f$ sends to a knot of $g$. Its knots are thus

$$\{x_i\} \cup \{f^{-1}(x'_j)\},$$

where the $x_i$ are the source coordinates of the knots of $f$ and the $x'_j$ those of the knots of $g$. Beyond the outermost of these knots both maps are on their extended end segments, so the composite of the extensions is the extension of the composite.

`compose` first passes both maps through `validate` and returns the problem of $f$, or else that of $g$, when one fails. It then requires the target clock of $f$ and the source clock of $g$ to agree, returning `WrongRun` when their runs differ and `UnitMismatch` when their units do. The type checker already ensures that the two have the same domain, since both are clocks of type `C1`.

For a piecewise composite, `compose` places the knots of $f$ and the preimages of the knots of $g$ in one column whose capacity is the sum of the capacities of their columns, with an affine map contributing a column of one unused row. It sorts the column, keeps one entry from each run of equal readings, and moves the entries it keeps to the front with a second sort. The composite is then evaluated at each reading that was kept, and the resulting knots are checked by `piecewise_prefix` without a drift tolerance.

A candidate knot is dropped when the composite takes the same value at it as at the next candidate. A preimage that differs from a knot of $f$ by rounding is thus merged with that knot whenever the two have the same composite value. A preimage whose composite value differs from the knot's remains a separate candidate, and the composite then has a short segment between the two.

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
    let images <- traverse(ordered, x -> through(x))
    let keep = for i : Fin nat_add(k1, k2). ordered[i] < bound && (int(i) == size - 1 || (ordered[i] != ordered[min(int(i) + 1, size - 1)] && images[i] != images[min(int(i) + 1, size - 1)]))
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

`agree` holds when the values of two maps differ by at most the tolerance at every one of the given readings. It compares values of the target clock, so the tolerance is in the target's unit, and it holds vacuously of an empty vector of readings. A comparison that involves NaN fails. `agree` validates neither map and compares neither their clocks nor their runs, which the caller checks with `validate` and `same_metric`.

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

The first test composes two affine maps, $t \mapsto 2t + 1$ followed by $t \mapsto 0.5t + 0.25$, and checks the composite $t \mapsto t + 0.75$ exactly at two readings. It also inverts a map $f$ with the knots $0, 1, 3$ and values $0, 2, 3$, checks that $f$ gives exactly $4$ at $5$ and that $f^{-1}$ gives exactly $2$ at $2.5$, and checks that $f \circ f^{-1}$ agrees with the identity to within $10^{-12}$ at readings inside and outside the knots. The same test requires `agree` to fail for the maps $t \mapsto t$ and $t \mapsto t + 1$ at the reading $0$ under a tolerance of $0.5$ and to hold under a tolerance of $2$.

The second test composes two piecewise maps whose candidate knots partly coincide. The composite has the four distinct knots $0, 1, 2, 3$ in a column of capacity six, and at two readings it agrees to within $10^{-12}$ with applying the two maps in turn, whose values are also compared with the constants $0.9$ and $2.5$ that the knots give. The coincident knots in this test are exactly equal.

The third test bears on knots that differ by rounding. In it $f$ has the knots $0, 1, 3$ with values $0, 0.9, 2.5$, and $g$ has a knot at $0.7 + 0.2$, whose preimage $0.9999999999999999$ and the knot $1$ both have the composite value $2$. The composite must have three knots and the values $1$ at $0.5$ and $3$ at $2$ to within $10^{-12}$.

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
                    let tight <- agree[Acquisition, Acquisition, 1](M.Affine(seconds, seconds, 1.0, 0.0), M.Affine(seconds, seconds, 1.0, 1.0), [0.0], 0.5)
                    let loose <- agree[Acquisition, Acquisition, 1](M.Affine(seconds, seconds, 1.0, 0.0), M.Affine(seconds, seconds, 1.0, 1.0), [0.0], 2.0)
                    return start == 1.75 && end == 3.75 && beyond == 4.0 && original == 2.0 && check && not tight && loose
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

define rounded_preimage() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let first <- M.piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, 1.0, 3.0], [0.0, 0.9, 2.5], D.None)
    let second <- M.piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, 0.7 + 0.2, 2.5], [0.0, 2.0, 4.0], D.None)
    case (first, second)
        (D.Ok(f), D.Ok(g)) =>
            let chained <- compose[Acquisition, Acquisition, Acquisition](g, f)
            case chained
                D.Ok(h) =>
                    let early <- M.at[Acquisition, Acquisition](h, 0.5)
                    let late <- M.at[Acquisition, Acquisition](h, 2.0)
                    case h
                        M.Piecewise(_, _, used, _, _) =>
                            return used == 3 && abs(early - 1.0) < 1.0e-12 && abs(late - 3.0) < 1.0e-12
                        _ =>
                            return false
                D.Err(_) =>
                    return false
        _ =>
            return false

test "a preimage that differs from a knot by rounding is merged with it" [numbers=float64] =
    expect rounded_preimage()
```

## Laws

The property below checks two laws of `compose` for an affine map $f$, a piecewise map $g$ through three knots, and the affine map $h$ with the reciprocal scale and the negated offset of $f$. The first is that the composite applies its maps in turn, $(g \circ f)(t) = g(f(t))$, to within $10^{-12}$ relative to the value. The second is associativity, $h \circ (g \circ f) = (h \circ g) \circ f$, which is one of the groupoid laws that [`clocks.maps`](maps.qvr.md#laws) introduces and which is checked with `agree` at the same time to within $10^{-9}$ relative to it.

The property runs at three scales, three offsets, two positions of the middle knot, two of its values, and five times (180 assignments), and $f$ sends these times inside, onto, and beyond the knots of $g$. It composes one affine and one piecewise map in each order, and no assignment composes two piecewise maps, which the second and third tests above do. The property thus supports the two laws at these listed maps and times only.

```qvr
define in_turn(scale : Real, offset : Real, first : Real, rise : Real, time : Real) : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let seconds = C.MetricClock(Acquisition, run, "acquisition", 1.0)
    let f = M.Affine(seconds, seconds, scale, offset)
    let built <- M.piecewise[Acquisition, Acquisition, 3](seconds, seconds, [0.0, first, first + 1.0], [0.0, rise, rise + 2.0], D.None)
    case built
        D.Ok(g) =>
            let h = M.Affine(seconds, seconds, 1.0 / scale, -offset)
            let gf <- compose[Acquisition, Acquisition, Acquisition](g, f)
            let hg <- compose[Acquisition, Acquisition, Acquisition](h, g)
            case (gf, hg)
                (D.Ok(inner), D.Ok(outer)) =>
                    let left <- compose[Acquisition, Acquisition, Acquisition](h, inner)
                    let right <- compose[Acquisition, Acquisition, Acquisition](outer, f)
                    let middle <- M.at[Acquisition, Acquisition](f, time)
                    let direct <- M.at[Acquisition, Acquisition](g, middle)
                    let composite <- M.at[Acquisition, Acquisition](inner, time)
                    case (left, right)
                        (D.Ok(a), D.Ok(b)) =>
                            let associative <- agree[Acquisition, Acquisition, 1](a, b, [time], 1.0e-9 * (1.0 + abs(time)))
                            return associative && abs(composite - direct) <= 1.0e-12 * (1.0 + abs(direct))
                        _ =>
                            return false
                _ =>
                    return false
        D.Err(_) =>
            return false

property "a composite applies its maps in turn, and composition is associative" [numbers=float64] forall (scale : Real in [1/2, 1, 4], offset : Real in [-1, 0, 3/2], first : Real in [1/2, 2], rise : Real in [1/4, 3], time : Real in [-2, 0, 1/3, 1, 5]) =
    expect in_turn(scale, offset, first, rise, time)
```
