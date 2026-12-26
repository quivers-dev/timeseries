---
title: "Aligning Layers tokens"
description: "Derives equal-share anchors from a checked Layers token alignment and a table of acquisition times."
---

A parser and a recording may tokenize the same text differently, and a parser measure must still be placed at recorded times. The parser may read *don't* as one token where a forced aligner timed *do* and *n't* separately, and the times that are available belong to the recording's tokens. Placing a parser measure in time thus takes two tables, one that says which recording tokens correspond to each parser token and one that says when each recording token was acquired.

This module derives [anchors](alignment.qvr.md) from those two tables. The correspondence comes from a [Layers](https://layers.pub) token alignment that [`std.layers`](https://quivers.dev/reference/stdlib/layers.qvr/) has already checked against the tokenizations it names, and the times come from the caller, on the acquisition clock of the study. `equally` composes the two and gives each matched recording token an equal share of the measure. The sections below define the composition, show that its output satisfies the constraint that [allocation](alignment.qvr.md#anchors-and-shares) imposes, and list the ways in which the two tables can fail to agree.

## From matches and times to anchors

A token space is a tokenization of one text in a pinned snapshot, with positions $0, \ldots, N - 1$. A checked alignment $\lambda$ between a source space $X$ and a target space $Y$ determines, for each source position $i$, the sequence of distinct target positions matched to it,

$$
R_\lambda(i) = \langle j_1, \ldots, j_n \rangle, \qquad n \ge 0, \tag{1}
$$

in the order in which they first appear in the alignment's links. This is the result of [`token_matches`](https://quivers.dev/reference/stdlib/layers.qvr/#token_matches-computation), which also verifies that the space passed as the source is the alignment's own source, with the same snapshot and tokenization, and that $i$ is a position in it.

The acquisition-time table has two columns, target positions and times, so that row $r$ pairs position $p_r$ with time $t_r$. The type of `equally` gives both columns the same static length, and so the type checker establishes that they agree. We say that the table is *determinate at* $j$ if exactly one row has $p_r = j$ and its time is finite, and we then write $\tau(j)$ for that time. For a source position $i$ with occurrence identifier $o$, `equally` returns the anchors

$$
\mathrm{equally}(\lambda, i, o, \tau) = \Bigl\langle \bigl(o,\ \tau(j_k),\ \tfrac{1}{n}\bigr) \Bigr\rangle_{k=1}^{n}, \tag{2}
$$

which are defined when the table is determinate at every position in $R_\lambda(i)$. The anchors appear in the order of (1). For each matched position $j$, `equally` counts the rows with $p_r = j$ and selects their time in one masked reduction over the table. Rows at positions that $i$ does not match do not affect the result, and so a table may cover a whole recording while one call uses a few of its rows.

The shares in (2) sum to one, since

$$
\sum_{k=1}^{n} \frac{1}{n} = 1 \qquad \text{for } n \ge 1, \tag{3}
$$

and so the anchors satisfy the constraint of `place` whenever any exist. In floating point the sum of $n$ copies of the rounded quotient differs from one by an amount on the order of $n \cdot 2^{-53}$, which stays inside the tolerance of $10^{-9}$ as long as $n$ is below several million.

When $n = 0$, (2) is the empty sequence, and `equally` returns it without a problem. Whether an unmatched token is an error depends on the analysis, since a study may drop a measure at a token that the recording does not contain or may require every token to be placed. The decision is thus left to the caller, and `place` reports a missing anchor for the occurrence if a mark is later allocated against the empty list.

The result is a `Projection`, which pairs the anchors with the identifier of the alignment record and the target token space. An analysis can thus state which correspondence, in which snapshot, produced each time that it used.

## Refusals

`equally` returns a problem when the two tables cannot be composed. The table below gives the problem for each such case. Each problem other than `TokenLink` holds the target position at which the composition failed.

| Condition | Problem |
|---|---|
| `token_matches` rejects the source space or the position | `TokenLink(p)`, with $p$ the problem from `std.layers` |
| no pair in the table has the matched position $j$ | `MissingTime(j)` |
| more than one pair in the table has the matched position $j$ | `DuplicateTime(j)` |
| the one time for the matched position $j$ is not finite | `InvalidTime(j)` |

The matched positions are examined in the order of (1), and the first failure is returned. A duplicate is refused even when the repeated times agree, since a table with two rows for one token tends to indicate that rows from two runs or two tokenizations were concatenated.

Equal shares are a substantive assumption. When one parser token corresponds to two recording tokens of unequal duration, one might instead divide the measure in proportion to duration, or place all of it at the first onset. While (2) is one choice among these, the allocation does not depend on it. `equally` only constructs anchors, and a caller who prefers another division can construct its own from $R_\lambda(i)$ and pass them to `place`, which enforces the constraint on the sum for any shares. We have not compared the alternatives empirically, and we offer the equal division only as a default.

```qvr
import clocks as C
import std.data as D
import std.layers as L
import std.math as Math
import timecourse as T
import timecourse.alignment as A

export family Problem : Type
    constructor TokenLink : L.AlignmentProblem -> Problem
    constructor MissingTime : Int -> Problem
    constructor DuplicateTime : Int -> Problem
    constructor InvalidTime : Int -> Problem

export record Projection {uri : String, target : L.TokenSpace, anchors : D.List[A.Anchor]}

# For each source mark, split its mass equally across the distinct checked matches.
# Target times are provided in the study's named acquisition clock.
export define equally[r : Nat](
    link : L.TokenAlignment, source : L.TokenSpace, index : Int, occurrence : String,
    target_positions : Int[Fin r], target_times : Real[Fin r],
) : D.Result[Problem, Projection] !{} =
    let found <- L.token_matches(link, source, index)
    case found
        D.Err(problem) =>
            return D.Err(TokenLink(problem))
        D.Ok(matches) =>
            let uri <- L.alignment_uri(link)
            let target <- L.alignment_target(link)
            let n <- D.length[Int](matches)
            if n == 0 then
                return D.Ok({uri = uri, target = target, anchors = D.Nil})
            else
                let share = 1.0 / real(n)
                let empty : D.List[A.Anchor] = D.Nil
                let none : D.Result[Problem, D.List[A.Anchor]] = D.Ok(empty)
                let start : Real * D.Result[Problem, D.List[A.Anchor]] = (share, none)
                let stamped <- D.fold_left[Int, Real * D.Result[Problem, D.List[A.Anchor]]](stamp, start, matches)
                case stamped
                    (_, D.Err(problem)) =>
                        return D.Err(problem)
                    (_, D.Ok(reversed)) =>
                        let points <- D.reverse[A.Anchor](reversed)
                        return D.Ok({uri = uri, target = target, anchors = points})
where
    define stamp(state : Real * D.Result[Problem, D.List[A.Anchor]], position : Int) : Real * D.Result[Problem, D.List[A.Anchor]] !{} =
        case state
            (_, D.Err(_)) =>
                return state
            (share, D.Ok(anchors)) =>
                let rows = for i : Fin r. target_positions[i] == position
                let count = sum(for i : Fin r. int(rows[i]))
                if count == 0 then
                    return (share, D.Err[Problem, D.List[A.Anchor]](MissingTime(position)))
                else
                    if count > 1 then
                        return (share, D.Err[Problem, D.List[A.Anchor]](DuplicateTime(position)))
                    else
                        let at = sum(for i : Fin r. select(rows[i], target_times[i], 0.0))
                        let valid <- C.finite(at)
                        if valid then
                            return (share, D.Ok[Problem, D.List[A.Anchor]](D.Cons({occurrence = occurrence, time = at, share = share}, anchors)))
                        else
                            return (share, D.Err[Problem, D.List[A.Anchor]](InvalidTime(position)))
```

## Tests

The fixture is an alignment in which the one source token corresponds to the target positions 0 and 1. The first test checks (2) on this fixture. With times 0.1 and 0.2 for the two positions, the projection keeps the alignment's identifier and has two anchors at those times, each with share one half. The test then repeats the call with the row for position 1 removed and expects `MissingTime(1)`.

```qvr
define fixture_source() : L.TokenSpace !{} =
    return {snapshot = "fixture", record_id = "text", tokenization = "source", expression = "text", size = 1}

define fixture_link(forward : L.FieldsByName) : L.TokenAlignment !{} =
    let source <- fixture_source()
    let target : L.TokenSpace = {snapshot = "fixture", record_id = "recording", tokenization = "target", expression = "audio", size = 2}
    return L.ResolvedTokenAlignment("alignment", source, target, forward, L.FieldsEmpty)

define projects_layer() : Bool !{} =
    let source : L.TokenSpace = {snapshot = "fixture", record_id = "text", tokenization = "source", expression = "text", size = 1}
    let target : L.TokenSpace = {snapshot = "fixture", record_id = "recording", tokenization = "target", expression = "audio", size = 2}
    let indices = L.ElementsSplit(1, L.ElementsOne(L.Integer(0)), L.ElementsOne(L.Integer(1)))
    let link = L.ResolvedTokenAlignment("alignment", source, target, L.FieldEntry("0", L.Array(indices), L.FieldsEmpty, L.FieldsEmpty), L.FieldsEmpty)
    let good <- equally[2](link, source, 0, "first", [0, 1], [0.1, 0.2])
    let bad <- equally[1](link, source, 0, "first", [0], [0.1])
    case (good, bad)
        (D.Ok(projection), D.Err(MissingTime(1))) =>
            case projection.anchors
                D.Cons(first, D.Cons(second, D.Nil)) =>
                    return projection.uri == "alignment" && first.time == 0.1 && second.time == 0.2 && first.share == 0.5 && second.share == 0.5
                _ =>
                    return false
        _ =>
            return false

test "Layers projection preserves one-to-many matches and reports missing acquisition times" [numbers=float64] =
    expect projects_layer()
```

The second test checks two more refusals on the same alignment. A table with two rows for position 0, whose times 0.1 and 0.3 differ, is refused with `DuplicateTime(0)`, and the source position 4, which lies outside a source space of one token, is refused by `std.layers` and reported as a `TokenLink`. The third test gives position 1 an infinite acquisition time and expects `InvalidTime(1)`, the problem that holds that position.

```qvr
define two_matches() : L.FieldsByName !{} =
    let indices = L.ElementsSplit(1, L.ElementsOne(L.Integer(0)), L.ElementsOne(L.Integer(1)))
    return L.FieldEntry("0", L.Array(indices), L.FieldsEmpty, L.FieldsEmpty)

define refuses_tables() : Bool !{} =
    let source <- fixture_source()
    let forward <- two_matches()
    let link <- fixture_link(forward)
    let repeated <- equally[3](link, source, 0, "first", [0, 0, 1], [0.1, 0.3, 0.2])
    let outside <- equally[2](link, source, 4, "fifth", [0, 1], [0.1, 0.2])
    case (repeated, outside)
        (D.Err(DuplicateTime(0)), D.Err(TokenLink(_))) =>
            return true
        _ =>
            return false

test "Layers projection refuses repeated times and out-of-range positions" [numbers=float64] =
    expect refuses_tables()

define refuses_nonfinite_times() : Bool !{} =
    let source <- fixture_source()
    let forward <- two_matches()
    let link <- fixture_link(forward)
    let infinite <- Math.inf()
    let unbounded <- equally[2](link, source, 0, "first", [0, 1], [0.1, infinite])
    case unbounded
        D.Err(InvalidTime(1)) =>
            return true
        _ =>
            return false

test "Layers projection names the position whose acquisition time is not finite" [numbers=float64] =
    expect refuses_nonfinite_times()
```

The fourth test checks (3) through `place`. The two anchors derived for the source token divide a measure of eight into impulses of four and four. For an alignment in which the source token has no match, `equally` returns no anchors, and `place` then reports `MissingAnchor` for the occurrence.

```qvr
family EvidenceClock : Type
    constructor EvidenceClock : EvidenceClock

family AcquisitionClock : Type
    constructor AcquisitionClock : AcquisitionClock

define allocates() : Bool !{} =
    let source <- fixture_source()
    let forward <- two_matches()
    let matched <- fixture_link(forward)
    let unmatched <- fixture_link(L.FieldsEmpty)
    let positions = [0, 1]
    let times = [0.1, 0.2]
    let run : C.Run = {session = "fixture", run = "1"}
    let clock = C.MetricClock(AcquisitionClock, run, "acquisition", 1.0)
    let marks : D.List[T.Mark[Real, EvidenceClock]] = D.Cons({occurrence = "first", available = C.Tick[EvidenceClock](1), value = 8.0}, D.Nil)
    let full <- equally[2](matched, source, 0, "first", positions, times)
    let empty <- equally[2](unmatched, source, 0, "first", positions, times)
    case (full, empty)
        (D.Ok(projection), D.Ok(nothing)) =>
            let placed <- A.place[Real, EvidenceClock, AcquisitionClock](clock, marks, projection.anchors)
            let unplaced <- A.place[Real, EvidenceClock, AcquisitionClock](clock, marks, nothing.anchors)
            case (placed, nothing.anchors, unplaced)
                (D.Ok(series), D.Nil, D.Err(T.MissingAnchor("first"))) =>
                    let values <- A.amplitudes[EvidenceClock, AcquisitionClock](series)
                    case values
                        T.Stream(_, _, D.Cons(T.Event(_, a), D.Cons(T.Event(_, b), D.Nil))) =>
                            return a.value == 4.0 && b.value == 4.0
                        _ =>
                            return false
                _ =>
                    return false
        _ =>
            return false

test "derived anchors conserve a measure, and an unmatched token has none" [numbers=float64] =
    expect allocates()
```

[`timecourse.alignment`](alignment.qvr.md) states the constraint that these anchors satisfy, [`timecourse.conversion`](conversion.qvr.md) converts the allocated stream between clocks of one run, and [`timecourse.sessions`](sessions.qvr.md) reads times that Layers records directly.
