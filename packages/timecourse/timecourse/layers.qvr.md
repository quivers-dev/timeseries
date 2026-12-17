---
title: "Aligning Layers tokens"
description: "Derives equal-share anchors from a checked Layers token alignment, and reads Layers time spans and stream calibrations onto clocks."
---

A parser and a recording tend to tokenize the same text differently. The
parser may read *don't* as one token where a forced aligner timed *do* and
*n't* separately, and the times that we need belong to the recording's
tokens. To place a parser measure in time, we thus need two tables: one that
says which recording tokens correspond to each parser token, and one that
says when each recording token was acquired.

This module derives [anchors](alignment.qvr.md) from those two tables. The
correspondence comes from a [Layers](https://layers.pub) token alignment that
[`std.layers`](https://quivers.dev/reference/stdlib/layers.qvr/) has already
checked against the tokenizations it names, and the times come from the
caller, on the acquisition clock of the study. `equally` composes them and
gives each matched recording token an equal share of the measure. We define
the composition, show that its output satisfies the constraint that
[allocation](alignment.qvr.md#anchors-and-shares) imposes, and list the ways
in which the two tables can fail to agree.

## From matches and times to anchors

A token space is a tokenization of one text in a pinned snapshot, with
positions $0, \ldots, N - 1$. A checked alignment $\lambda$ between a source
space $X$ and a target space $Y$ determines, for each source position $i$,
the sequence of distinct target positions matched to it,

$$
R_\lambda(i) = \langle j_1, \ldots, j_n \rangle, \qquad n \ge 0, \tag{1}
$$

in the order in which they first appear in the alignment's links. This is
the result of
[`token_matches`](https://quivers.dev/reference/stdlib/layers.qvr/#token_matches-computation),
which also verifies that the space passed as the source is the alignment's
own source, with the same snapshot and tokenization, and that $i$ is a
position in it.

The acquisition-time table is a list of pairs $(j, t)$ of a target position
and a time. We say that the table is *determinate at* $j$ if exactly one
pair has first component $j$ and its time is finite, and we then write
$\tau(j)$ for that time. For a source position $i$ with occurrence
identifier $o$, `equally` returns the anchors

$$
\mathrm{equally}(\lambda, i, o, \tau) = \Bigl\langle \bigl(o,\ \tau(j_k),\ \tfrac{1}{n}\bigr) \Bigr\rangle_{k=1}^{n}, \tag{2}
$$

which are defined when the table is determinate at every position in
$R_\lambda(i)$. The anchors appear in the order of (1). Positions of the
table that $i$ does not match are not consulted, and so a table may cover a
whole recording while one call reads a few of its rows.

The shares in (2) sum to one, since

$$
\sum_{k=1}^{n} \frac{1}{n} = 1 \qquad \text{for } n \ge 1, \tag{3}
$$

and so the anchors satisfy the constraint of `place` whenever any exist. In
floating point the sum of $n$ copies of the rounded quotient differs from
one by an amount on the order of $n \cdot 2^{-53}$, which remains far inside
the tolerance of $10^{-9}$ for any number of matches that a tokenization
produces.

When $n = 0$, (2) is the empty sequence, and `equally` returns it without a
problem. Whether an unmatched token is an error depends on the analysis: a
study may drop a measure at a token that the recording does not contain, or
it may require every token to be placed. The decision is thus left to the
caller, and `place` reports a missing anchor for the occurrence if a mark is
later allocated against the empty list.

The result is a `Projection`, which pairs the anchors with the identifier of
the alignment record and the target token space. An analysis can thus state
which correspondence, in which snapshot, produced each time that it used.

## Refusals

`equally` returns a problem when the two tables cannot be composed. Each
problem other than `TokenLink` carries the target position at which the
composition failed.

| Condition | Problem |
|---|---|
| `token_matches` rejects the source space or the position | `TokenLink(p)`, with $p$ the problem from `std.layers` |
| no pair in the table has the matched position $j$ | `MissingTime(j)` |
| more than one pair in the table has the matched position $j$ | `DuplicateTime(j)` |
| the one time for the matched position $j$ is not finite | `InvalidTime(j)` |

The matched positions are examined in the order of (1), and the first
failure is returned. A duplicate is refused even when the repeated times
agree, since a table with two rows for one token tends to indicate that rows
from two runs or two tokenizations were concatenated.

Equal shares are a substantive assumption. When one parser token corresponds
to two recording tokens of unequal duration, one might instead divide the
measure in proportion to duration, or place all of it at the first onset.
While (2) is one choice among these, it is not
built into the allocation: `equally` only constructs anchors, and a caller
who prefers another division can construct its own from $R_\lambda(i)$ and
pass them to `place`, which enforces (3) for any shares. We have not
compared the alternatives empirically, and so the equal division should be
read as a default and not as a claim about how a measure is distributed in
time.

```qvr
import clocks as C
import clocks.maps as M
import clocks.sync as Sync
import std.data as D
import std.layers as L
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
export define equally(
    link : L.TokenAlignment, source : L.TokenSpace, index : Int, occurrence : String,
    target_times : D.List[Int * Real],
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
                let anchors <- stamp(matches, occurrence, 1.0 / real(n), target_times)
                case anchors
                    D.Err(problem) =>
                        return D.Err(problem)
                    D.Ok(points) =>
                        return D.Ok({uri = uri, target = target, anchors = points})

define stamp(
    indices : D.List[Int], occurrence : String, share : Real, times : D.List[Int * Real],
) : D.Result[Problem, D.List[A.Anchor]] !{} =
    case indices
        D.Nil =>
            return D.Ok(D.Nil)
        D.Cons(index, tail) =>
            let found <- matches_at(times, index, D.Nil)
            case found
                D.Nil =>
                    return D.Err(MissingTime(index))
                D.Cons(at, D.Nil) =>
                    let valid <- C.finite(at)
                    if valid then
                        let rest <- stamp(tail, occurrence, share, times)
                        case rest
                            D.Err(problem) =>
                                return D.Err(problem)
                            D.Ok(anchors) =>
                                return D.Ok(D.Cons({occurrence = occurrence, time = at, share = share}, anchors))
                    else
                        return D.Err(InvalidTime(index))
                _ =>
                    return D.Err(DuplicateTime(index))

define matches_at(times : D.List[Int * Real], index : Int, found : D.List[Real]) : D.List[Real] !{} =
    case times
        D.Nil =>
            return found
        D.Cons((token, at), rest) =>
            if token == index then
                matches_at(rest, index, D.Cons(at, found))
            else
                matches_at(rest, index, found)
```

## Tests

The fixture is an alignment in which the one source token corresponds to the
target positions 0 and 1. The first test checks (2): with times 0.1 and 0.2
for the two positions, the projection keeps the alignment's identifier and
has two anchors at those times, each with share one half. It then repeats the
call with the time for position 1 removed and expects the problem to name
that position.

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
    let good <- equally(link, source, 0, "first", D.Cons((0, 0.1), D.Cons((1, 0.2), D.Nil)))
    let bad <- equally(link, source, 0, "first", D.Cons((0, 0.1), D.Nil))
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

The second test checks the remaining refusals on the same alignment. A table
with two times for position 0 is refused at that position, and a source
position outside the source space is refused by `std.layers`.

```qvr
define two_matches() : L.FieldsByName !{} =
    let indices = L.ElementsSplit(1, L.ElementsOne(L.Integer(0)), L.ElementsOne(L.Integer(1)))
    return L.FieldEntry("0", L.Array(indices), L.FieldsEmpty, L.FieldsEmpty)

define refuses_tables() : Bool !{} =
    let source <- fixture_source()
    let forward <- two_matches()
    let link <- fixture_link(forward)
    let repeated <- equally(link, source, 0, "first", D.Cons((0, 0.1), D.Cons((0, 0.3), D.Cons((1, 0.2), D.Nil))))
    let outside <- equally(link, source, 4, "fifth", D.Cons((0, 0.1), D.Cons((1, 0.2), D.Nil)))
    case (repeated, outside)
        (D.Err(DuplicateTime(0)), D.Err(TokenLink(_))) =>
            return true
        _ =>
            return false

test "Layers projection refuses repeated times and out-of-range positions" [numbers=float64] =
    expect refuses_tables()
```

The third test checks (3) through `place`. The two anchors derived for the
source token divide a measure of eight into impulses of four and four. For
an alignment in which the source token has no match, `equally` returns no
anchors, and `place` then names the occurrence as missing an anchor.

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
    let times : D.List[Int * Real] = D.Cons((0, 0.1), D.Cons((1, 0.2), D.Nil))
    let run : C.Run = {session = "fixture", run = "1"}
    let clock = C.MetricClock(AcquisitionClock, run, "acquisition", 1.0)
    let marks : D.List[T.Mark[Real, EvidenceClock]] = D.Cons({occurrence = "first", available = C.Tick[EvidenceClock](1), value = 8.0}, D.Nil)
    let full <- equally(matched, source, 0, "first", times)
    let empty <- equally(unmatched, source, 0, "first", times)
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

[Event allocation](alignment.qvr.md) states the constraint that these
anchors satisfy, and the [clock operations](../timecourse.qvr.md) convert the
allocated stream between clocks of one run.

## Annotations on a session clock

Layers can also record times directly. An annotation may have a [temporal span](https://docs.layers.pub/lexicons/defs/#temporalspan) on the clock of a recording session, as a word interval from a forced aligner does.

`spans` reads the spans of one [annotation layer](https://docs.layers.pub/lexicons/annotation/) into a stream of held strings. The string is the annotation's text or, if it has none, its label. A span gives its endpoints in nanoseconds, in milliseconds, or both, and the nanosecond fields are used when they are present. On a clock with a unit of $u$ seconds, an endpoint of $n$ nanoseconds is at $10^{-9} n / u$. Where the layer or a span names its session, that session must be the clock's `Run.session`.

## Calibrated streams

A session can contain several [streams](https://docs.layers.pub/lexicons/acquisition/#stream), each recorded by a device with its own clock. `stream_map` finds a stream by its UUID and builds the clock map from its recorded [offset and drift](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/clocks/sync.qvr.md#recorded-offsets-and-drift). It also returns the recorded uncertainty of the alignment in nanoseconds, if there is one. A missing offset or drift is reported as a problem and is not read as zero.

```qvr
export family RecordingProblem : Type
    constructor MissingRecord : String -> RecordingProblem
    constructor MissingField : String -> RecordingProblem
    constructor InvalidField : String -> RecordingProblem
    constructor WrongSession : String -> RecordingProblem
    constructor UnknownStream : String -> RecordingProblem
    constructor InvalidMap : C.Problem -> RecordingProblem
    constructor InvalidStream : T.Problem -> RecordingProblem

define text_field(value : L.Value, name : String) : D.Option[String] !{} =
    let found <- L.field(value, name)
    case found
        D.Some(field) =>
            L.text(field)
        D.None =>
            return D.None

define scoped(value : L.Value, name : String, expected : String) : D.Result[RecordingProblem, Bool] !{} =
    let recorded <- L.field(value, name)
    case recorded
        D.None =>
            return D.Ok(true)
        D.Some(L.Text(session)) =>
            if session == expected then
                return D.Ok(true)
            else
                return D.Err(WrongSession(session))
        D.Some(_) =>
            return D.Err(InvalidField(name))

define read_time(span : L.Value, precise : String, rounded : String, seconds : Real) : D.Result[RecordingProblem, Real] !{} =
    let nanos <- L.field(span, precise)
    case nanos
        D.Some(L.Integer(value)) =>
            return D.Ok(real(value) * 1.0e-9 / seconds)
        D.Some(_) =>
            return D.Err(InvalidField(precise))
        D.None =>
            let millis <- L.field(span, rounded)
            case millis
                D.Some(L.Integer(value)) =>
                    return D.Ok(real(value) * 1.0e-3 / seconds)
                D.Some(_) =>
                    return D.Err(InvalidField(rounded))
                D.None =>
                    return D.Err(MissingField(rounded))

define read_span(annotation : L.Value, span : L.Value, session : String, seconds : Real) : D.Result[RecordingProblem, T.Timed[String](T.Interval)] !{} =
    let start <- read_time(span, "startNanos", "start", seconds)
    let stop <- read_time(span, "endingNanos", "ending", seconds)
    let scope <- L.field(span, "scope")
    let text <- text_field(annotation, "text")
    let label <- text_field(annotation, "label")
    let checked <- span_scope(scope, session)
    case (start, stop, checked)
        (D.Err(problem), _, _) =>
            return D.Err(problem)
        (_, D.Err(problem), _) =>
            return D.Err(problem)
        (_, _, D.Err(problem)) =>
            return D.Err(problem)
        (D.Ok(a), D.Ok(b), D.Ok(_)) =>
            case (text, label)
                (D.Some(value), _) =>
                    return D.Ok(T.Held(a, b, value))
                (D.None, D.Some(value)) =>
                    return D.Ok(T.Held(a, b, value))
                (D.None, D.None) =>
                    return D.Ok(T.Held(a, b, ""))

define span_scope(scope : D.Option[L.Value], session : String) : D.Result[RecordingProblem, Bool] !{} =
    case scope
        D.None =>
            return D.Ok(true)
        D.Some(L.Fields(fields)) =>
            scoped(L.Fields(fields), "sessionRef", session)
        D.Some(_) =>
            return D.Err(InvalidField("scope"))

define temporal_anchor(annotation : L.Value) : D.Option[L.Value] !{} =
    let anchor <- L.field(annotation, "anchor")
    case anchor
        D.None =>
            return D.None
        D.Some(value) =>
            L.field(value, "temporalSpan")

define span_entries(annotations : L.Value, index : Int, session : String, seconds : Real, reversed : D.List[T.Timed[String](T.Interval)]) : D.Result[RecordingProblem, D.List[T.Timed[String](T.Interval)]] !{} =
    let entry <- L.at(annotations, index)
    case entry
        D.None =>
            let result <- D.reverse[T.Timed[String](T.Interval)](reversed)
            return D.Ok(result)
        D.Some(annotation) =>
            let found <- temporal_anchor(annotation)
            case found
                D.None =>
                    span_entries(annotations, index + 1, session, seconds, reversed)
                D.Some(span) =>
                    let item <- read_span(annotation, span, session, seconds)
                    case item
                        D.Err(problem) =>
                            return D.Err(problem)
                        D.Ok(value) =>
                            span_entries(annotations, index + 1, session, seconds, D.Cons(value, reversed))

export define spans[C0 : Type](snapshot : L.Snapshot, layer : String, clock : C.Clock[C0](C.Metric)) : D.Result[RecordingProblem, T.Stream[String, C0, T.Interval]] !{} =
    let record <- L.record_at(snapshot, layer)
    let run <- C.run_of[C0, C.Metric](clock)
    let seconds <- C.seconds_per_unit[C0](clock)
    case record
        D.None =>
            return D.Err(MissingRecord(layer))
        D.Some(annotation_layer) =>
            let session <- scoped(annotation_layer, "sessionRef", run.session)
            let annotations <- L.field(annotation_layer, "annotations")
            case (session, annotations)
                (D.Err(problem), _) =>
                    return D.Err(problem)
                (D.Ok(_), D.None) =>
                    return D.Err(MissingField("annotations"))
                (D.Ok(_), D.Some(L.Array(values))) =>
                    let found <- span_entries(L.Array(values), 0, run.session, seconds, D.Nil)
                    case found
                        D.Err(problem) =>
                            return D.Err(problem)
                        D.Ok(entries) =>
                            let valid <- T.validate[String, C0, T.Interval](T.Stream(clock, T.Undeclared, entries))
                            case valid
                                D.Ok(projected) =>
                                    return D.Ok(projected)
                                D.Err(problem) =>
                                    return D.Err(InvalidStream(problem))
                (D.Ok(_), D.Some(_)) =>
                    return D.Err(InvalidField("annotations"))

define stream_by_uuid(streams : L.Value, uuid : String, index : Int) : D.Result[RecordingProblem, L.Value] !{} =
    let entry <- L.at(streams, index)
    case entry
        D.None =>
            return D.Err(UnknownStream(uuid))
        D.Some(value) =>
            let identity <- text_field(value, "uuid")
            case identity
                D.Some(id) =>
                    if id == uuid then
                        return D.Ok(value)
                    else
                        stream_by_uuid(streams, uuid, index + 1)
                D.None =>
                    return D.Err(InvalidField("uuid"))

define synchronization(value : L.Value) : D.Result[RecordingProblem, Int * Int * D.Option[Int]] !{} =
    let offset <- L.field(value, "offsetNanos")
    let drift <- L.field(value, "driftPartsPerBillion")
    let uncertainty <- L.field(value, "syncUncertaintyNanos")
    case (offset, drift, uncertainty)
        (D.None, _, _) =>
            return D.Err(MissingField("offsetNanos"))
        (_, D.None, _) =>
            return D.Err(MissingField("driftPartsPerBillion"))
        (D.Some(L.Integer(first)), D.Some(L.Integer(second)), D.None) =>
            let unreported : D.Option[Int] = D.None
            return D.Ok((first, second, unreported))
        (D.Some(L.Integer(first)), D.Some(L.Integer(second)), D.Some(L.Integer(uncertain))) =>
            if uncertain >= 0 then
                return D.Ok((first, second, D.Some(uncertain)))
            else
                return D.Err(InvalidField("syncUncertaintyNanos"))
        (D.Some(L.Integer(_)), D.Some(L.Integer(_)), D.Some(_)) =>
            return D.Err(InvalidField("syncUncertaintyNanos"))
        (D.Some(L.Integer(_)), D.Some(_), _) =>
            return D.Err(InvalidField("driftPartsPerBillion"))
        (D.Some(_), _, _) =>
            return D.Err(InvalidField("offsetNanos"))

export define stream_map[C0 : Type, C1 : Type](snapshot : L.Snapshot, session : String, stream : String, source : C.Clock[C0](C.Metric), target : C.Clock[C1](C.Metric)) : D.Result[RecordingProblem, M.ClockMap[C0, C1] * D.Option[Int]] !{} =
    let record <- L.record_at(snapshot, session)
    let run <- C.run_of[C1, C.Metric](target)
    if run.session != session then
        return D.Err(WrongSession(session))
    else
        case record
            D.None =>
                return D.Err(MissingRecord(session))
            D.Some(value) =>
                let found <- L.field(value, "streams")
                case found
                    D.None =>
                        return D.Err(MissingField("streams"))
                    D.Some(L.Array(streams)) =>
                        let selected <- stream_by_uuid(L.Array(streams), stream, 0)
                        case selected
                            D.Err(problem) =>
                                return D.Err(problem)
                            D.Ok(specification) =>
                                let settings <- synchronization(specification)
                                case settings
                                    D.Err(problem) =>
                                        return D.Err(problem)
                                    D.Ok((offset, drift, uncertainty)) =>
                                        let calibrated <- Sync.from_drift[C0, C1](source, target, offset, drift)
                                        case calibrated
                                            D.Err(problem) =>
                                                return D.Err(InvalidMap(problem))
                                            D.Ok(mapping) =>
                                                return D.Ok((mapping, uncertainty))
                    D.Some(_) =>
                        return D.Err(InvalidField("streams"))
```

The first test below reads two spans and refuses a layer in which one span names another session. The second builds the map for a stream with an offset of 0.25 s and a drift of 100 parts per billion.

```qvr
family SessionClock : Type
    constructor SessionClock : SessionClock
family StreamClock : Type
    constructor StreamClock : StreamClock

define temporal_fixture(session : String, value : String, start : Int, end : Int) : L.Value !{} =
    let scope = L.Fields(L.FieldEntry("sessionRef", L.Text(session), L.FieldsEmpty, L.FieldsEmpty))
    let left = L.FieldEntry("scope", scope, L.FieldEntry("endingNanos", L.Integer(end), L.FieldsEmpty, L.FieldsEmpty), L.FieldEntry("start", L.Integer(100), L.FieldsEmpty, L.FieldsEmpty))
    let span = L.Fields(L.FieldEntry("startNanos", L.Integer(start), left, L.FieldsEmpty))
    let anchor = L.Fields(L.FieldEntry("temporalSpan", span, L.FieldsEmpty, L.FieldsEmpty))
    return L.Fields(L.FieldEntry("anchor", anchor, L.FieldsEmpty, L.FieldEntry("text", L.Text(value), L.FieldsEmpty, L.FieldsEmpty)))

define layer_fixture(session : String, other : String) : L.Snapshot !{} =
    let first <- temporal_fixture(session, "first", 250000000, 500000000)
    let second <- temporal_fixture(other, "second", 500000000, 750000000)
    let entries = L.Array(L.ElementsSplit(1, L.ElementsOne(first), L.ElementsOne(second)))
    let layer = L.Fields(L.FieldEntry("annotations", entries, L.FieldsEmpty, L.FieldsEmpty))
    return L.BoundSnapshot("pin", "schema", D.None, L.FieldEntry("layer", layer, L.FieldsEmpty, L.FieldsEmpty))

define span_checks() : Bool !{} =
    let run : C.Run = {session = "session", run = "r"}
    let clock = C.MetricClock(SessionClock, run, "session", 1.0)
    let valid <- layer_fixture("session", "session")
    let wrong <- layer_fixture("session", "other")
    let projected <- spans[SessionClock](valid, "layer", clock)
    let refused <- spans[SessionClock](wrong, "layer", clock)
    case (projected, refused)
        (D.Ok(T.Stream(_, _, D.Cons(T.Held(a, b, "first"), D.Cons(T.Held(c, d, "second"), D.Nil)))), D.Err(WrongSession("other"))) =>
            return abs(a - 0.25) < 1.0e-12 && abs(b - 0.5) < 1.0e-12 && abs(c - 0.5) < 1.0e-12 && abs(d - 0.75) < 1.0e-12
        _ =>
            return false

define map_checks() : Bool !{} =
    let run : C.Run = {session = "session", run = "r"}
    let source = C.MetricClock(StreamClock, run, "source", 1.0)
    let target = C.MetricClock(SessionClock, run, "session", 1.0)
    let offset = L.FieldEntry("offsetNanos", L.Integer(250000000), L.FieldEntry("driftPartsPerBillion", L.Integer(100), L.FieldsEmpty, L.FieldsEmpty), L.FieldsEmpty)
    let keys = L.FieldEntry("uuid", L.Text("raw"), L.FieldsEmpty, L.FieldsEmpty)
    let stream = L.Fields(L.FieldEntry("syncUncertaintyNanos", L.Integer(20), offset, keys))
    let record = L.Fields(L.FieldEntry("streams", L.Array(L.ElementsOne(stream)), L.FieldsEmpty, L.FieldsEmpty))
    let snapshot = L.BoundSnapshot("pin", "schema", D.None, L.FieldEntry("session", record, L.FieldsEmpty, L.FieldsEmpty))
    let map <- stream_map[StreamClock, SessionClock](snapshot, "session", "raw", source, target)
    case map
        D.Ok((M.Affine(_, _, scale, delay), D.Some(20))) =>
            return abs(scale - 1.0000001) < 1.0e-12 && abs(delay - 0.25) < 1.0e-12
        _ =>
            return false

test "temporal anchors prefer nanoseconds and check session scope" [numbers=float64] =
    expect span_checks()

test "a session stream map preserves the calibrated alignment uncertainty" [numbers=float64] =
    expect map_checks()
```
