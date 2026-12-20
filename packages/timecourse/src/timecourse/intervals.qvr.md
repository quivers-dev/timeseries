---
title: "Intervals and windows"
description: "Allen's thirteen interval relations, interval intersection, and two ways to restrict a stream to a time window."
---

This module compares intervals and restricts streams to a window. The comparison uses the thirteen relations of [Allen (1983)](https://doi.org/10.1145/182.358434), which are mutually exclusive and cover every pair of nonempty intervals.

## Relations between intervals

For $a = [a_0, a_1)$ and $b = [b_0, b_1)$, seven of the relations are defined as follows.

| Relation | Condition |
|---|---|
| $a$ before $b$ | $a_1 < b_0$ |
| $a$ meets $b$ | $a_1 = b_0$ |
| $a$ overlaps $b$ | $a_0 < b_0 < a_1 < b_1$ |
| $a$ starts $b$ | $a_0 = b_0$ and $a_1 < b_1$ |
| $a$ during $b$ | $b_0 < a_0$ and $a_1 < b_1$ |
| $a$ finishes $b$ | $b_0 < a_0$ and $a_1 = b_1$ |
| $a$ equals $b$ | $a_0 = b_0$ and $a_1 = b_1$ |

The other six are the converses of all but the last, obtained by exchanging $a$ and $b$. `relate` returns the relation between two intervals, and `converse` returns the relation in the other direction, so that $\mathsf{relate}(b, a) = \mathsf{converse}(\mathsf{relate}(a, b))$.

```qvr
import clocks as C
import std.data as D
import timecourse as T

export family Relation : Type deriving (Eq)
    constructor Before : Relation
    constructor Meets : Relation
    constructor Overlaps : Relation
    constructor Starts : Relation
    constructor During : Relation
    constructor Finishes : Relation
    constructor Equals : Relation
    constructor After : Relation
    constructor MetBy : Relation
    constructor OverlappedBy : Relation
    constructor StartedBy : Relation
    constructor Contains : Relation
    constructor FinishedBy : Relation

export define converse(r : Relation) : Relation !{} =
    case r
        Before =>
            return After
        After =>
            return Before
        Meets =>
            return MetBy
        MetBy =>
            return Meets
        Overlaps =>
            return OverlappedBy
        OverlappedBy =>
            return Overlaps
        Starts =>
            return StartedBy
        StartedBy =>
            return Starts
        During =>
            return Contains
        Contains =>
            return During
        Finishes =>
            return FinishedBy
        FinishedBy =>
            return Finishes
        Equals =>
            return Equals

define valid(a : Real * Real) : Bool !{} =
    case a
        (start, stop) =>
            let first <- C.finite(start)
            let last <- C.finite(stop)
            return first && last && start < stop

define by_end(a0 : Real, a1 : Real, b0 : Real, b1 : Real) : Relation !{} =
    if a1 < b0 then
        return Before
    else
        if a1 == b0 then
            return Meets
        else
            if a0 == b0 then
                if a1 < b1 then
                    return Starts
                else
                    if a1 == b1 then
                        return Equals
                    else
                        return StartedBy
            else
                if a1 < b1 then
                    return Overlaps
                else
                    if a1 == b1 then
                        return FinishedBy
                    else
                        return Contains

export define relate(a : Real * Real, b : Real * Real) : D.Result[T.Problem, Relation] !{} =
    let first <- valid(a)
    let second <- valid(b)
    if not first || not second then
        return D.Err(T.InvalidInterval)
    else
        case (a, b)
            ((a0, a1), (b0, b1)) =>
                if a0 <= b0 then
                    let relation <- by_end(a0, a1, b0, b1)
                    return D.Ok(relation)
                else
                    let reverse <- by_end(b0, b1, a0, a1)
                    let relation <- converse(reverse)
                    return D.Ok(relation)
```

## Intersections and windows

Two intervals intersect in

$$a \cap b = [\max(a_0, b_0),\ \min(a_1, b_1)),$$

which exists when its first endpoint is less than its second. Intervals that only meet thus have no intersection.

A window $w$ restricts a stream in one of two ways. `clip` applies to held values and keeps the part of each interval that lies in $w$, so that the values at every moment of the window are unchanged. `within` applies to any stream and keeps the entries that lie wholly in $w$, as when an analysis excludes fixations that cross the edge of a trial. Both restrict a declared extent to $w$ as well.

```qvr
export define intersect(a : Real * Real, b : Real * Real) : D.Option[Real * Real] !{} =
    let first <- valid(a)
    let second <- valid(b)
    if not first || not second then
        return D.None
    else
        case (a, b)
            ((a0, a1), (b0, b1)) =>
                let start = max(a0, b0)
                let stop = min(a1, b1)
                if start < stop then
                    return D.Some((start, stop))
                else
                    return D.None

define restrict_extent(extent : T.Extent, window : Real * Real) : T.Extent !{} =
    case extent
        T.Undeclared =>
            return T.Undeclared
        T.Declared(a, b) =>
            let shared <- intersect((a, b), window)
            case shared
                D.Some((start, stop)) =>
                    return T.Declared(start, stop)
                D.None =>
                    return T.Undeclared

export define clip[P : Type, C0 : Type](source : T.Stream[P, C0, T.Interval], window : Real * Real) : T.Stream[P, C0, T.Interval] !{} =
    case source
        T.Stream(clock, extent, entries) =>
            let clipped <- D.filter_map[T.Timed[P](T.Interval), T.Timed[P](T.Interval)](crop, entries)
            let range <- restrict_extent(extent, window)
            return T.Stream(clock, range, clipped)
where
    define crop(entry : T.Timed[P](T.Interval)) : D.Option[T.Timed[P](T.Interval)] !{} =
        case entry
            T.Held(a, b, payload) =>
                let overlap <- intersect((a, b), window)
                case overlap
                    D.Some((start, stop)) =>
                        return D.Some(T.Held(start, stop, payload))
                    D.None =>
                        return D.None

export define within[P : Type, C0 : Type, s : T.Support](source : T.Stream[P, C0, s], window : Real * Real) : T.Stream[P, C0, s] !{} =
    case source
        T.Stream(clock, extent, entries) =>
            let is_valid <- valid(window)
            if is_valid then
                let kept <- D.filter[T.Timed[P](s)](keep, entries)
                let range <- restrict_extent(extent, window)
                return T.Stream(clock, range, kept)
            else
                return T.Stream[P, C0, s](clock, T.Undeclared, D.Nil)
where
    define keep(entry : T.Timed[P](s)) : Bool !{} =
        case (entry, window)
            (T.Event(time, _), (start, stop)) =>
                return start <= time && time < stop
            (T.Sample(time, _), (start, stop)) =>
                return start <= time && time < stop
            (T.Held(a, b, _), (start, stop)) =>
                return start <= a && b <= stop
```

## Example

The test checks seven pairs, each in both directions, and the intersections of two intervals that overlap and of two that meet.

```qvr
define relation_is(a : Real * Real, b : Real * Real, expected : Relation) : Bool !{} =
    let forward <- relate(a, b)
    let backward <- relate(b, a)
    let converse_expected <- converse(expected)
    case (forward, backward)
        (D.Ok(f), D.Ok(g)) =>
            return f == expected && g == converse_expected
        _ =>
            return false

define relation_checks() : Bool !{} =
    let before <- relation_is((1.0, 2.0), (3.0, 4.0), Before)
    let meets <- relation_is((1.0, 3.0), (3.0, 5.0), Meets)
    let crosses <- relation_is((1.0, 3.0), (2.0, 5.0), Overlaps)
    let starts <- relation_is((1.0, 3.0), (1.0, 5.0), Starts)
    let contains <- relation_is((1.0, 4.0), (2.0, 3.0), Contains)
    let finishes <- relation_is((2.0, 4.0), (1.0, 4.0), Finishes)
    let equals <- relation_is((1.0, 3.0), (1.0, 3.0), Equals)
    let nonempty <- intersect((1.0, 3.0), (2.0, 5.0))
    let empty <- intersect((1.0, 3.0), (3.0, 5.0))
    case (nonempty, empty)
        (D.Some((a, b)), D.None) =>
            return before && meets && crosses && starts && contains && finishes && equals && a == 2.0 && b == 3.0
        _ =>
            return false

test "interval relations enumerate all thirteen cases up to converse" [numbers=float64] =
    expect relation_checks()
```

## Laws

Two of the claims above hold for every input, and the compiler checks both. First, `converse` is an [involution](https://en.wikipedia.org/wiki/Involution_(mathematics)) on the thirteen relations. The theory `Involution` states the law, and the model `AllenConverse` interprets it by `Relation` and `converse`, so that the law is checked at each of the thirteen relations when the module is compiled. Second, $\mathsf{relate}(b, a) = \mathsf{converse}(\mathsf{relate}(a, b))$. Endpoints range over the reals, which no model can enumerate, and so this law is a property, checked at every assignment of the endpoints $0, 1, 2, 3$. These 256 assignments include every relation, every pair with an empty or reversed interval, and every coincidence of endpoints that the conditions above distinguish.

```qvr
theory Involution
    sorts S
    operations
        inverse : S -> S
    equations
        involutive : inverse(inverse(x)) = x

model AllenConverse of Involution
    S = Relation
    inverse = converse

define converse_result(result : D.Result[T.Problem, Relation]) : D.Result[T.Problem, Relation] !{} =
    case result
        D.Ok(relation) =>
            let flipped <- converse(relation)
            return D.Ok(flipped)
        D.Err(problem) =>
            return D.Err(problem)

define exchanged(a0 : Real, a1 : Real, b0 : Real, b1 : Real) : Bool !{} =
    let forward <- relate((a0, a1), (b0, b1))
    let backward <- relate((b0, b1), (a0, a1))
    let expected <- converse_result(forward)
    case (backward, expected)
        (D.Ok(r), D.Ok(s)) =>
            return r == s
        (D.Err(T.InvalidInterval), D.Err(T.InvalidInterval)) =>
            return true
        _ =>
            return false

property "exchanging two intervals gives the converse relation" [numbers=float64] forall (a0 : Real in [0, 1, 2, 3], a1 : Real in [0, 1, 2, 3], b0 : Real in [0, 1, 2, 3], b1 : Real in [0, 1, 2, 3]) =
    expect exchanged(a0, a1, b0, b1)
```

## References

- Allen, J. F. (1983). Maintaining knowledge about temporal intervals. *Communications of the ACM*, 26(11), 832–843. [doi:10.1145/182.358434](https://doi.org/10.1145/182.358434)
