---
title: "Intervals and windows"
description: "Allen's thirteen interval relations and their composition, interval intersection, and two ways to restrict a stream to a time window."
---

An analysis of timed data needs to know how two intervals are related in time and which entries of a stream fall inside a window. For the first, this module gives the thirteen relations of [Allen (1983, Figure 2)](https://doi.org/10.1145/182.358434), which are mutually exclusive and which together cover every pair of intervals of positive length. It answers the second with the intersection of two intervals and with two restrictions of a stream to a window.

## Relations between intervals

An interval is represented here by a pair of finite endpoints and is read as half-open, $a = [a_0, a_1)$ with $a_0 < a_1$. For $a$ and $b = [b_0, b_1)$, the table below gives the endpoint conditions that define seven of the relations.

| Relation | Condition |
|---|---|
| $a$ before $b$ | $a_1 < b_0$ |
| $a$ meets $b$ | $a_1 = b_0$ |
| $a$ overlaps $b$ | $a_0 < b_0 < a_1 < b_1$ |
| $a$ starts $b$ | $a_0 = b_0$ and $a_1 < b_1$ |
| $a$ during $b$ | $b_0 < a_0$ and $a_1 < b_1$ |
| $a$ finishes $b$ | $b_0 < a_0$ and $a_1 = b_1$ |
| $a$ equals $b$ | $a_0 = b_0$ and $a_1 = b_1$ |

The other six relations are the converses of all but the last, obtained by exchanging $a$ and $b$. `relate` returns the relation between two intervals, and it returns `InvalidInterval` when either argument has an endpoint that is not finite or fails $a_0 < a_1$. `converse` returns the relation in the other direction, so that $\mathsf{relate}(b, a) = \mathsf{converse}(\mathsf{relate}(a, b))$. The section on laws below says how this identity is checked.

Once it has checked both intervals, `relate` works in two steps, both of which are exported. `configuration` compares each endpoint of $a$ with each endpoint of $b$ and returns the four results, each an `Order` of `Lt`, `Same`, or `Gt`, in the sequence $a_0$ with $b_0$, $a_0$ with $b_1$, $a_1$ with $b_0$, and $a_1$ with $b_1$. `classify` then reads the relation from that `Configuration`.

Thirteen of the 81 configurations are those of two valid intervals, one for each relation, and `classify` returns `Unordered` for the other 68, which no pair of valid intervals produces. Neither function checks its argument. `relate` reads its real endpoints in two places: the unexported `valid` requires the endpoints of each interval to be finite and to satisfy $a_0 < a_1$, and `configuration` compares the endpoints of one interval with those of the other.

```qvr
import clocks as C
import std.data as D
import std.semiring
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

export family Order : Type deriving (Eq)
    constructor Lt : Order
    constructor Same : Order
    constructor Gt : Order

# The comparisons of a0 with b0, a0 with b1, a1 with b0, and a1 with b1.
export family Configuration : Type deriving (Eq)
    constructor Configuration : Order, Order, Order, Order -> Configuration

export family Reading : Type deriving (Eq)
    constructor Related : Relation -> Reading
    constructor Unordered : Reading

define compare(x : Real, y : Real) : Order !{} =
    if x < y then
        return Lt
    else
        if x == y then
            return Same
        else
            return Gt

export define configuration(a : Real * Real, b : Real * Real) : Configuration !{} =
    case (a, b)
        ((a0, a1), (b0, b1)) =>
            let s <- compare(a0, b0)
            let t <- compare(a0, b1)
            let u <- compare(a1, b0)
            let v <- compare(a1, b1)
            return Configuration(s, t, u, v)

export define classify(c : Configuration) : Reading !{} =
    case c
        Configuration(Lt, Lt, Lt, Lt) =>
            return Related(Before)
        Configuration(Lt, Lt, Same, Lt) =>
            return Related(Meets)
        Configuration(Lt, Lt, Gt, Lt) =>
            return Related(Overlaps)
        Configuration(Same, Lt, Gt, Lt) =>
            return Related(Starts)
        Configuration(Gt, Lt, Gt, Lt) =>
            return Related(During)
        Configuration(Gt, Lt, Gt, Same) =>
            return Related(Finishes)
        Configuration(Same, Lt, Gt, Same) =>
            return Related(Equals)
        Configuration(Gt, Gt, Gt, Gt) =>
            return Related(After)
        Configuration(Gt, Same, Gt, Gt) =>
            return Related(MetBy)
        Configuration(Gt, Lt, Gt, Gt) =>
            return Related(OverlappedBy)
        Configuration(Same, Lt, Gt, Gt) =>
            return Related(StartedBy)
        Configuration(Lt, Lt, Gt, Gt) =>
            return Related(Contains)
        Configuration(Lt, Lt, Gt, Same) =>
            return Related(FinishedBy)
        _ =>
            return Unordered

export define relate(a : Real * Real, b : Real * Real) : D.Result[T.Problem, Relation] !{} =
    let first <- valid(a)
    let second <- valid(b)
    if not first || not second then
        return D.Err(T.InvalidInterval)
    else
        let order <- configuration(a, b)
        let reading <- classify(order)
        case reading
            Related(relation) =>
                return D.Ok(relation)
            Unordered =>
                return D.Err(T.InvalidInterval)
```

## Intersections and windows

Two intervals intersect in

$$a \cap b = [\max(a_0, b_0),\ \min(a_1, b_1)),$$

which exists when its first endpoint is less than its second. Intervals that only meet thus have no intersection. `intersect` returns `D.None` for them, and it returns `D.None` as well when either argument is not a valid interval.

A window $w$ restricts a stream in one of two ways. `clip` applies to held values. It keeps the part of each interval that lies in $w$ and drops the intervals that do not intersect $w$, so that the value at every moment of the window is unchanged. `within` applies to a stream of any support and keeps the entries that lie wholly in $w = [w_0, w_1)$, as when an analysis excludes fixations that cross the edge of a trial. An event or a sample at $t$ is kept when $w_0 \leq t < w_1$, and a held interval $[t, t')$ is kept when $w_0 \leq t$ and $t' \leq w_1$.

Both operations restrict a declared extent to its intersection with $w$. When that intersection is empty, or when the window is not a valid interval, the extent of the result is undeclared and no entry is kept, since an extent must have positive length. Neither operation validates the stream, and neither can fail.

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

The first test below checks seven pairs of intervals, one for each of `Before`, `Meets`, `Overlaps`, `Starts`, `Contains`, `Finishes`, and `Equals`, and it checks each pair in both directions. Every one of the thirteen relations is thus returned at least once. The test also checks that $[1, 3)$ and $[2, 5)$ intersect in $[2, 3)$ and that $[1, 3)$ and $[3, 5)$, which only meet, have no intersection.

The second test restricts two streams whose extent is $[0, 1)$. Clipping the held values $[0, 0.4)$, $[0.3, 0.9)$, and $[0.95, 1)$ to $[0.2, 0.6)$ gives $[0.2, 0.4)$ and $[0.3, 0.6)$ with their payloads and drops the third, and `within` on $[0, 0.5)$ keeps only the first. Of events at 0.1, 0.2, and 0.6, `within` on $[0.2, 0.6)$ keeps the one at 0.2, since the window is closed below and open above.

Each of these three results has the window as its extent. A window that misses the extent, or one whose ends are reversed, leaves no entry and an undeclared extent.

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

family Trial : Type
    constructor Trial : Trial

# The starts, stops and payloads of the held entries of a stream, in order.
define held_rows(entries : D.List[T.Timed[Int](T.Interval)]) : D.List[Real * Real * Int] !{} =
    D.List.map[T.Timed[Int](T.Interval), Real * Real * Int](row, entries)
where
    define row(entry : T.Timed[Int](T.Interval)) : Real * Real * Int !{} =
        case entry
            T.Held(a, b, payload) =>
                return (a, b, payload)

define window_checks() : Bool !{} =
    let run : C.Run = {session = "s", run = "1"}
    let clock = C.MetricClock(Trial, run, "trial", 1.0)
    let held = T.Stream(clock, T.Declared(0.0, 1.0), D.Cons(T.Held(0.0, 0.4, 1), D.Cons(T.Held(0.3, 0.9, 2), D.Cons(T.Held(0.95, 1.0, 3), D.Nil))))
    let events = T.Stream(clock, T.Declared(0.0, 1.0), D.Cons(T.Event(0.1, 1), D.Cons(T.Event(0.2, 2), D.Cons(T.Event(0.6, 3), D.Nil))))
    let clipped <- clip[Int, Trial](held, (0.2, 0.6))
    let inside <- within[Int, Trial, T.Interval](held, (0.0, 0.5))
    let points <- within[Int, Trial, T.Point](events, (0.2, 0.6))
    let disjoint <- within[Int, Trial, T.Point](events, (2.0, 3.0))
    let inverted <- within[Int, Trial, T.Point](events, (0.6, 0.2))
    case (clipped, inside, points, disjoint, inverted)
        (T.Stream(_, T.Declared(c0, c1), clipped_entries), T.Stream(_, T.Declared(i0, i1), inside_entries), T.Stream(_, T.Declared(p0, p1), D.Cons(T.Event(time, payload), D.Nil)), T.Stream(_, T.Undeclared, D.Nil), T.Stream(_, T.Undeclared, D.Nil)) =>
            let crop <- held_rows(clipped_entries)
            let kept <- held_rows(inside_entries)
            case (crop, kept)
                (D.Cons((a0, a1, first), D.Cons((b0, b1, second), D.Nil)), D.Cons((k0, k1, only), D.Nil)) =>
                    let cropped = a0 == 0.2 && a1 == 0.4 && first == 1 && b0 == 0.3 && b1 == 0.6 && second == 2
                    let whole = k0 == 0.0 && k1 == 0.4 && only == 1
                    let extents = c0 == 0.2 && c1 == 0.6 && i0 == 0.0 && i1 == 0.5 && p0 == 0.2 && p1 == 0.6
                    return cropped && whole && extents && time == 0.2 && payload == 2
                _ =>
                    return false
        _ =>
            return false

test "clip crops held values to a window and within keeps the entries that lie wholly in it" [numbers=float64] =
    expect window_checks()
```

## Laws

Two of the claims above are checked beyond single cases. The first is that `converse` is an [involution](https://en.wikipedia.org/wiki/Involution_(mathematics)) on the thirteen relations. The theory `Involution` states the law, and the model `AllenConverse` interprets it by `Relation` and `converse`.

The second claim is that $\mathsf{relate}(b, a) = \mathsf{converse}(\mathsf{relate}(a, b))$, where the two sides also refuse together when an interval is invalid. It is checked in two parts, of which the first concerns `classify` alone. Exchanging the two intervals sends a configuration to the one that `exchange` computes, which swaps the two middle comparisons and reverses all four with `flip`.

The theory `ConverseClassification` states that this exchange is an involution and that classifying an exchanged configuration gives the converse reading, where `converse_reading` applies `converse` to a relation and leaves `Unordered` as it is. The model `AllenClassification` interprets the theory by `Configuration`, `Reading`, `exchange`, `converse_reading`, and `classify`.

The carriers of both models are finite, and the loader of Quivers checks every equation of a model at every assignment of its carriers when it builds the theory layer of a module. Since `qvr test` does not build that layer, the host check `checks/test_theory_models.py` of this package loads the module with the loader. The last property below states the three equations again and checks them at all thirteen relations and all 81 configurations (1053 assignments), so that `qvr test` checks them as well.

The second part concerns `relate` as a whole. Endpoints range over the reals, which no model can enumerate, and so the law for `relate` is stated as a property and checked at every assignment of the endpoints from $0, 1, 2, 3$. These 256 assignments include every relation and every pair with an empty or reversed interval.

On finite endpoints, `relate` depends only on comparisons, those of `valid` within each interval and those of `configuration` between the two, and every weak ordering of four endpoints occurs among the 256 assignments. We thus take the property to cover every pair of intervals with finite endpoints, though this argument is ours and the checker does not verify it. The property generates no endpoint that is not finite. And it checks only that the two directions agree, so that the test above is what checks that `relate` returns the intended relation.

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

define flip(o : Order) : Order !{} =
    case o
        Lt =>
            return Gt
        Same =>
            return Same
        Gt =>
            return Lt

define exchange(c : Configuration) : Configuration !{} =
    case c
        Configuration(s, t, u, v) =>
            let s1 <- flip(s)
            let t1 <- flip(u)
            let u1 <- flip(t)
            let v1 <- flip(v)
            return Configuration(s1, t1, u1, v1)

define converse_reading(r : Reading) : Reading !{} =
    case r
        Related(relation) =>
            let flipped <- converse(relation)
            return Related(flipped)
        Unordered =>
            return Unordered

theory ConverseClassification
    sorts Config, Answer
    operations
        swap : Config -> Config
        opposite : Answer -> Answer
        read : Config -> Answer
    equations
        swap_involutive : swap(swap(c)) = c
        read_exchange : read(swap(c)) = opposite(read(c))

model AllenClassification of ConverseClassification
    Config = Configuration
    Answer = Reading
    swap = exchange
    opposite = converse_reading
    read = classify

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

# The equations of the two models, at one relation and one configuration.
define model_laws(r : Relation, s : Order, t : Order, u : Order, v : Order) : Bool !{} =
    let once <- converse(r)
    let twice <- converse(once)
    let c = Configuration(s, t, u, v)
    let swapped <- exchange(c)
    let restored <- exchange(swapped)
    let read_swapped <- classify(swapped)
    let read <- classify(c)
    let opposite <- converse_reading(read)
    return twice == r && restored == c && read_swapped == opposite

property "converse is an involution, exchange is an involution, and classifying an exchanged configuration gives the converse reading" forall (r : Relation, s : Order, t : Order, u : Order, v : Order) =
    expect model_laws(r, s, t, u, v)
```

## Composition

If $a$ stands in relation $r$ to $b$ and $b$ in $s$ to $c$, the relations in which $a$ can then stand to $c$ form the composition $r \circ s$, which [Allen (1983, Figure 4)](https://doi.org/10.1145/182.358434) tabulates as the transitivity table for the twelve relations other than equality. This module does not state the entries of that table. It derives each entry from the order of the endpoints of three intervals, with the deduction `Allen` over the Boolean semiring.

The deduction first reads the relation of two intervals whose endpoints are integer points. The rules `lower`, `level`, and `higher` compare two points, and `read` joins the four comparisons of a pair of intervals with a `table` fact, deriving `holds` for the pair and the relation that the fact gives. The `table` facts are the thirteen readings of `classify`, so that the relations are stated once, in `classify`, and the deduction derives `holds` from them. The rule `compose` then derives `composes(r, s, t)`, that is $t \in r \circ s$, whenever three intervals among the facts realize $r$, $s$, and $t$.

`facts` supplies the points $0, \ldots, 5$, the fifteen intervals between them, and the table. Three intervals have six endpoints, and so six points suffice to realize any order of the endpoints of three intervals. `facts` builds the table from the 81 configurations, each of which `configuration_of` reads from a number below 81 as four base-3 digits that `digit` takes from integer remainders.

`composes` reads an entry of the composition by a search for a certificate over these facts. The search has three outcomes, which `composes` returns as a `Verdict`. The verdict is `Holds` when the search finds a certificate, `Fails` when it refutes the entry, and `Undecided`, with the reason, when it stops at its limit on items or work before either.

`composes` sets those limits to 100000 items and 10000000 units of work. The unexported `composes_in` takes the facts and the limits as arguments, which lets the tests below starve a search and read the whole table from facts that are built once.

```qvr
object Point : FinSet 1

deduction Allen[W = std.semiring.Boolean] : Point -> Point [start=composes]
    atoms before, meets, overlaps, starts, during, finishes, equals, after, met_by, overlapped_by, started_by, contains, finished_by, lt, same, gt, point, interval, order, table, holds, composes
    constructor at : Int -> Item
    constructor iv : Int, Int -> Item
    rule lower : point(at(X)), point(at(Y)) |- order(at(X), at(Y), lt) when X < Y
    rule level : point(at(X)), point(at(Y)) |- order(at(X), at(Y), same) when X == Y
    rule higher : point(at(X)), point(at(Y)) |- order(at(X), at(Y), gt) when Y < X
    rule read : interval(iv(A0, A1)), interval(iv(B0, B1)), order(at(A0), at(B0), S), order(at(A0), at(B1), T), order(at(A1), at(B0), U), order(at(A1), at(B1), V), table(S, T, U, V, R) |- holds(iv(A0, A1), iv(B0, B1), R)
    rule compose : holds(X, Y, R), holds(Y, Z, S), holds(X, Z, T) |- composes(R, S, T)

define atom(r : Relation) : Allen.Item !{} =
    case r
        Before =>
            return Allen.before
        Meets =>
            return Allen.meets
        Overlaps =>
            return Allen.overlaps
        Starts =>
            return Allen.starts
        During =>
            return Allen.during
        Finishes =>
            return Allen.finishes
        Equals =>
            return Allen.equals
        After =>
            return Allen.after
        MetBy =>
            return Allen.met_by
        OverlappedBy =>
            return Allen.overlapped_by
        StartedBy =>
            return Allen.started_by
        Contains =>
            return Allen.contains
        FinishedBy =>
            return Allen.finished_by

# Every interval with endpoints among the six points, enough for any three intervals.
define grid() : Allen.WeightedItems !{} =
    return Allen.weighted_cons(Allen.interval(Allen.iv(0, 1)), true, Allen.weighted_cons(Allen.interval(Allen.iv(0, 2)), true, Allen.weighted_cons(Allen.interval(Allen.iv(0, 3)), true, Allen.weighted_cons(Allen.interval(Allen.iv(0, 4)), true, Allen.weighted_cons(Allen.interval(Allen.iv(0, 5)), true, Allen.weighted_cons(Allen.interval(Allen.iv(1, 2)), true, Allen.weighted_cons(Allen.interval(Allen.iv(1, 3)), true, Allen.weighted_cons(Allen.interval(Allen.iv(1, 4)), true, Allen.weighted_cons(Allen.interval(Allen.iv(1, 5)), true, Allen.weighted_cons(Allen.interval(Allen.iv(2, 3)), true, Allen.weighted_cons(Allen.interval(Allen.iv(2, 4)), true, Allen.weighted_cons(Allen.interval(Allen.iv(2, 5)), true, Allen.weighted_cons(Allen.interval(Allen.iv(3, 4)), true, Allen.weighted_cons(Allen.interval(Allen.iv(3, 5)), true, Allen.weighted_cons(Allen.interval(Allen.iv(4, 5)), true, Allen.weighted_nil)))))))))))))))

define order_atom(o : Order) : Allen.Item !{} =
    case o
        Lt =>
            return Allen.lt
        Same =>
            return Allen.same
        Gt =>
            return Allen.gt

define order_of(k : Int) : Order !{} =
    if k == 0 then
        return Lt
    else
        if k == 1 then
            return Same
        else
            return Gt

# The base-3 digit of k at the given place value, from integer remainders.
define digit(k : Int, place : Int) : Int !{} =
    let rest = k % (3 * place)
    return select(rest >= 2 * place, 2, select(rest >= place, 1, 0))

# Configuration k of the 81, read as four base-3 digits.
define configuration_of(k : Int) : Configuration !{} =
    let d0 <- digit(k, 1)
    let d1 <- digit(k, 3)
    let d2 <- digit(k, 9)
    let d3 <- digit(k, 27)
    let s <- order_of(d0)
    let t <- order_of(d1)
    let u <- order_of(d2)
    let v <- order_of(d3)
    return Configuration(s, t, u, v)

define add_reading(facts : Allen.WeightedItems, k : Int) : Allen.WeightedItems !{} =
    let c <- configuration_of(k)
    let reading <- classify(c)
    case (reading, c)
        (Related(r), Configuration(s, t, u, v)) =>
            let rs <- order_atom(s)
            let rt <- order_atom(t)
            let ru <- order_atom(u)
            let rv <- order_atom(v)
            let rr <- atom(r)
            return Allen.weighted_cons(Allen.table(rs, rt, ru, rv, rr), true, facts)
        _ =>
            return facts

define add_point(facts : Allen.WeightedItems, k : Int) : Allen.WeightedItems !{} =
    return Allen.weighted_cons(Allen.point(Allen.at(k)), true, facts)

# The classification table, the six points 0 to 5, and every interval between them.
define facts() : Allen.WeightedItems !{} =
    let intervals <- grid()
    let points <- D.range(0, 6)
    let configurations <- D.range(0, 81)
    let with_points <- D.fold_left(add_point, intervals, points)
    D.fold_left(add_reading, with_points, configurations)

# The outcome of a search for a derivation: it holds, it is refuted, or the
# search stopped first and says why.
export family Verdict : Type deriving (Eq)
    constructor Holds : Verdict
    constructor Fails : Verdict
    constructor Undecided : String -> Verdict

# The verdict of a search result. A malformed query is undecided, with the
# reason the search gives. The two verdicts of a certificate check, which a
# search does not return, are undecided as well, each with its reason.
define verdict_of(found : Allen.WitnessResult) : Verdict !{} =
    case found
        Allen.WitnessResult.Proved(_) =>
            return Holds
        Allen.WitnessResult.Refuted =>
            return Fails
        Allen.WitnessResult.Incomplete(reason) =>
            return Undecided(reason)
        Allen.WitnessResult.Invalid_query(reason) =>
            return Undecided(reason)
        Allen.WitnessResult.Valid =>
            return Undecided("a certificate check, not a search, answered")
        Allen.WitnessResult.Invalid_certificate(_, reason) =>
            return Undecided(reason)

define composes_in(known : Allen.WeightedItems, first : Relation, second : Relation, result : Relation, items : Int, work : Int) : Verdict !{} =
    let r <- atom(first)
    let s <- atom(second)
    let t <- atom(result)
    let found <- Allen.Certificate.search(known, Allen.composes(r, s, t), items, work, Allen.SearchOrder.Earliest)
    verdict_of(found)

export define composes(first : Relation, second : Relation, result : Relation) : Verdict !{} =
    let known <- facts()
    composes_in(known, first, second, result, 100000, 10000000)
```

The first test of the block below checks, for one witness pair of each relation, that `relate` returns the relation, that the deduction derives it and derives the converse for the exchanged pair, and that it derives no other relation for the pair. The second checks the converse law of composition, $(r \circ s)^{\smile} = s^{\smile} \circ r^{\smile}$, at seven entries.

The third test checks eleven entries of the table, of which it requires `Holds` at six and `Fails` at five. Two of its pairs of entries exchange $r$ and $s$, as in `Before` composed with `During` and `During` composed with `Before`, and have different answers, so that the test would fail for a table that was symmetric in its arguments. The fourth starves the search, once of work for an entry that holds and once of items for one that fails, and requires `Undecided` for both.

The fifth test compares the whole derived table with one computed independently. For each of the 169 pairs of relations, `realized` enumerates the 28 intervals with endpoints among $0, \ldots, 7$, reads the relation of every pair of them from the endpoint conditions in the table at the top of this module, without `classify` or the deduction, and marks each relation that some three of the intervals realize. The test requires `table_wrong() == 0`, that is, that `composes_in` returns `Holds` at every realized entry and `Fails` at every other. Since eight points are more than the six that `facts` supplies, agreement also checks that six points suffice.

The fifth test thus establishes that the deduction and the direct enumeration give the same 169 rows. Allen's figure has a cell for each of the 144 pairs of relations other than equality, and the 25 rows in which $r$ or $s$ is equality are derived here in the same way as the others. The test does not compare the deduction or the enumeration with the cells that Allen prints, and the eleven entries of the third test are the only ones written in this module as constants.

```qvr
define proves_holds(known : Allen.WeightedItems, a0 : Int, a1 : Int, b0 : Int, b1 : Int, r : Relation) : Verdict !{} =
    let item <- atom(r)
    let found <- Allen.Certificate.search(known, Allen.holds(Allen.iv(a0, a1), Allen.iv(b0, b1), item), 100000, 10000000, Allen.SearchOrder.Earliest)
    verdict_of(found)

define every_relation() : D.List[Relation] !{} =
    return D.Cons(Before, D.Cons(Meets, D.Cons(Overlaps, D.Cons(Starts, D.Cons(During, D.Cons(Finishes, D.Cons(Equals, D.Cons(After, D.Cons(MetBy, D.Cons(OverlappedBy, D.Cons(StartedBy, D.Cons(Contains, D.Cons(FinishedBy, D.Nil)))))))))))))

# The deduction derives r for the witness and the converse of r for the exchanged
# witness, and exactly one relation for the witness.
define only_relation(r : Relation, a0 : Int, a1 : Int, b0 : Int, b1 : Int) : Bool !{} =
    let known <- facts()
    only_relation_in(known, r, a0, a1, b0, b1)

define only_relation_in(known : Allen.WeightedItems, r : Relation, a0 : Int, a1 : Int, b0 : Int, b1 : Int) : Bool !{} =
    let backward <- converse(r)
    let forward_ok <- proves_holds(known, a0, a1, b0, b1, r)
    let backward_ok <- proves_holds(known, b0, b1, a0, a1, backward)
    let relations <- every_relation()
    let derived <- D.fold_left[Relation, Int](count_derived, 0, relations)
    let read <- relate((real(a0), real(a1)), (real(b0), real(b1)))
    case read
        D.Ok(found) =>
            return forward_ok == Holds && backward_ok == Holds && derived == 1 && found == r
        D.Err(_) =>
            return false
where
    define count_derived(count : Int, other : Relation) : Int !{} =
        let proved <- proves_holds(known, a0, a1, b0, b1, other)
        case proved
            Holds =>
                return count + 1
            Fails =>
                return count
            Undecided(_) =>
                return count + 100

test "each relation and its converse are derived from the endpoint order, and no other relation is" =
    expect only_relation(Before, 0, 1, 2, 3)
    expect only_relation(Meets, 0, 1, 1, 2)
    expect only_relation(Overlaps, 0, 2, 1, 3)
    expect only_relation(Starts, 0, 1, 0, 2)
    expect only_relation(During, 1, 2, 0, 3)
    expect only_relation(Finishes, 1, 2, 0, 2)
    expect only_relation(Equals, 0, 1, 0, 1)
    expect only_relation(After, 2, 3, 0, 1)
    expect only_relation(MetBy, 1, 2, 0, 1)
    expect only_relation(OverlappedBy, 1, 3, 0, 2)
    expect only_relation(StartedBy, 0, 2, 0, 1)
    expect only_relation(Contains, 0, 3, 1, 2)
    expect only_relation(FinishedBy, 0, 2, 1, 2)

define converse_law(r : Relation, s : Relation, t : Relation) : Bool !{} =
    let forward <- composes(r, s, t)
    let cr <- converse(r)
    let cs <- converse(s)
    let ct <- converse(t)
    let backward <- composes(cs, cr, ct)
    case forward
        Undecided(_) =>
            return false
        _ =>
            return forward == backward

test "composition respects converses" =
    expect converse_law(Before, Meets, Before)
    expect converse_law(Overlaps, During, Overlaps)
    expect converse_law(Overlaps, During, During)
    expect converse_law(Starts, FinishedBy, Before)
    expect converse_law(During, Finishes, During)
    expect converse_law(Meets, Overlaps, Before)
    expect converse_law(StartedBy, Overlaps, Overlaps)

test "the composition table follows from endpoint order" =
    expect composes(Before, Before, Before) == Holds
    expect composes(Before, Before, After) == Fails
    expect composes(Meets, Meets, Before) == Holds
    expect composes(Meets, Meets, Meets) == Fails
    expect composes(During, Contains, Equals) == Holds
    expect composes(During, Contains, Overlaps) == Holds
    expect composes(Starts, Starts, During) == Fails
    expect composes(Before, During, Overlaps) == Holds
    expect composes(During, Before, Overlaps) == Fails
    expect composes(Starts, FinishedBy, Before) == Holds
    expect composes(FinishedBy, Starts, Before) == Fails

define starved() : Bool !{} =
    let known <- facts()
    let short <- composes_in(known, Before, Before, Before, 100000, 10)
    let few <- composes_in(known, Before, Before, After, 10, 10000000)
    case (short, few)
        (Undecided(_), Undecided(_)) =>
            return true
        _ =>
            return false

test "a search that runs out of budget is undecided, whether or not the entry holds" =
    expect starved()

define position(r : Relation) : Int !{} =
    case r
        Before =>
            return 0
        Meets =>
            return 1
        Overlaps =>
            return 2
        Starts =>
            return 3
        During =>
            return 4
        Finishes =>
            return 5
        Equals =>
            return 6
        After =>
            return 7
        MetBy =>
            return 8
        OverlappedBy =>
            return 9
        StartedBy =>
            return 10
        Contains =>
            return 11
        FinishedBy =>
            return 12

# Every t such that three intervals a, b, c with endpoints among 0 to 7 have
# a r b, b s c and a t c. The relation of each pair is read from the endpoint
# definitions at the top of this module, not from `classify`, and numbered as
# `position` numbers it. Eight points are more than the six of the deduction's
# facts, so agreement also checks that six suffice.
define realized(r : Relation, s : Relation) : Bool[Fin 13] !{} =
    let spans : Int[Fin 28, Fin 2] = [[0, 1], [0, 2], [0, 3], [0, 4], [0, 5], [0, 6], [0, 7], [1, 2], [1, 3], [1, 4], [1, 5], [1, 6], [1, 7], [2, 3], [2, 4], [2, 5], [2, 6], [2, 7], [3, 4], [3, 5], [3, 6], [3, 7], [4, 5], [4, 6], [4, 7], [5, 6], [5, 7], [6, 7]]
    let lo = for a : Fin 28. spans[a, 0]
    let hi = for a : Fin 28. spans[a, 1]
    let relations = for a : Fin 28, b : Fin 28. select(hi[a] < lo[b], 0, select(hi[a] == lo[b], 1, select(hi[b] < lo[a], 7, select(hi[b] == lo[a], 8, select(lo[a] == lo[b], select(hi[a] == hi[b], 6, select(hi[a] < hi[b], 3, 10)), select(hi[a] == hi[b], select(lo[b] < lo[a], 5, 12), select(lo[b] < lo[a], select(hi[a] < hi[b], 4, 9), select(hi[b] < hi[a], 11, 2))))))))
    let first <- position(r)
    let second <- position(s)
    let linked = for a : Fin 28, c : Fin 28. (sum over b : Fin 28. select(relations[a, b] == first && relations[b, c] == second, 1, 0)) > 0
    return for t : Fin 13. (sum over a : Fin 28. sum over c : Fin 28. select(linked[a, c] && relations[a, c] == int(t), 1, 0)) > 0

# The number of relations t of the list for which the derived entry (r, s, t)
# differs from the realized one.
define count_wrong(known : Allen.WeightedItems, r : Relation, s : Relation, expected : Bool[Fin 13], relations : D.List[Relation]) : Int !{} =
    case relations
        D.Nil =>
            return 0
        D.Cons(t, rest) =>
            let derived <- composes_in(known, r, s, t, 100000, 10000000)
            let k <- position(t)
            let later <- count_wrong(known, r, s, expected, rest)
            if expected[k] then
                return later + select(derived == Holds, 0, 1)
            else
                return later + select(derived == Fails, 0, 1)

# The number of entries of row (r, s) of the derived table, for every s of the
# list, that differ from the realized ones.
define row_wrong(known : Allen.WeightedItems, r : Relation, relations : D.List[Relation]) : Int !{} =
    D.fold_left[Relation, Int](by_second, 0, relations)
where
    define by_second(total : Int, s : Relation) : Int !{} =
        let expected <- realized(r, s)
        let wrong <- count_wrong(known, r, s, expected, relations)
        return total + wrong

# The number of entries of the whole derived table that differ from the
# realized one, with the facts built once for all 169 rows.
define table_wrong() : Int !{} =
    let known <- facts()
    let relations <- every_relation()
    rows_wrong(known, relations)

define rows_wrong(known : Allen.WeightedItems, relations : D.List[Relation]) : Int !{} =
    D.fold_left[Relation, Int](by_first, 0, relations)
where
    define by_first(total : Int, r : Relation) : Int !{} =
        let row <- row_wrong(known, r, relations)
        return total + row

test "the deduction derives exactly the compositions that three intervals realize" [fuel=4000000000] =
    expect table_wrong() == 0
```

## References

- Allen, J. F. (1983). Maintaining knowledge about temporal intervals. *Communications of the ACM*, 26(11), 832–843. [doi:10.1145/182.358434](https://doi.org/10.1145/182.358434)
