# Intervals and windows

Two nonempty intervals have exactly one of thirteen relations determined by the order of their endpoints. If $a_1<b_0$ then $a$ is before $b$. Equality $a_1=b_0$ means that $a$ meets $b$. If the starts are equal, their endpoints distinguish starts, equals, and started by. Different starts and endings distinguish the overlap, containment, and finishing relations. Converse exchanges the arguments of the relation.

An intersection has endpoints $\max(a_0,b_0)$ and $\min(a_1,b_1)$ and exists when the first is strictly less than the second. `clip` intersects a stream of held values with a window. `within` keeps points and samples inside the window and held values wholly inside it. Both operations restrict a declared extent by the same window.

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
