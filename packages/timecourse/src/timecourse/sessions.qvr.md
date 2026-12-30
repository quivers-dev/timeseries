---
title: "Layers session annotations and streams"
description: "Reads the temporal spans of a Layers annotation layer onto a session clock, and builds the clock map of a recorded stream from its offset and drift."
---

Some of the times that an analysis needs are already recorded in the session's own records, in integer nanoseconds or milliseconds and without a clock type, and they must be brought onto typed clocks before they can be compared with anything else. A [Layers](https://layers.pub) session records times in two ways that need no token alignment. An annotation can have a span on the session's clock, and a session can list the streams recorded by its devices, each with the offset and drift that relate its clock to the session's.

This module reads both onto the typed clocks of [`clocks`](../../../clocks/src/clocks.qvr.md). [`timecourse.layers`](layers.qvr.md) covers the other route, from a parser's tokens to the times of a recording's tokens.

## Annotations on a session clock

An annotation may have a [temporal span](https://docs.layers.pub/lexicons/defs/#temporalspan) on the clock of a recording session, as a word interval from a forced aligner does.

`spans` reads the spans of one [annotation layer](https://docs.layers.pub/lexicons/annotation/) into an interval stream of strings on the caller's clock, in the order of the layer's annotations and with an undeclared extent. An annotation without a temporal span is skipped. The string is the annotation's text or, if it has none, its label, and it is the empty string when the annotation has neither.

A span gives its endpoints in milliseconds, in the fields `start` and `ending`, and it may also give them in nanoseconds, in `startNanos` and `endingNanos`. Following the Layers definition, the nanosecond fields are used when they are present. On a clock with a unit of $u$ seconds, an endpoint of $n$ nanoseconds is at $10^{-9} n / u$ and one of $n$ milliseconds at $10^{-3} n / u$. Where the layer or the scope of a span gives its session, that session must be the clock's `Run.session`.

`spans` returns the first problem that it meets, as a constructor of this module's own `RecordingProblem`. `MissingRecord` holds the identifier of a layer for which the snapshot has no record, and `MissingField` and `InvalidField` hold the name of a field that is absent or has a value of the wrong kind. `WrongSession` holds the session that the record gives when it differs from the clock's. `InvalidStream` wraps the problem that `T.validate` reports for the assembled stream, as it does for a span whose end does not exceed its start.

## Calibrated streams

A session can contain several [streams](https://docs.layers.pub/lexicons/acquisition/#stream), each recorded by a device with its own clock. `stream_map` finds a stream by its UUID and builds the clock map from the stream's clock to the session's from the recorded [offset and drift](../../../clocks/src/clocks/sync.qvr.md#recorded-offsets-and-drift). It also returns the recorded uncertainty of the alignment in nanoseconds, if there is one. A missing offset or drift is reported as a problem, and neither is read as zero.

`stream_map` first refuses a target clock whose run belongs to a session other than the one requested, with a `WrongSession` that holds the session of that clock. It then refuses a session without a record (`MissingRecord`) and a UUID that no stream has (`UnknownStream`).

`MissingField` and `InvalidField` hold the name of the field at fault, one of `streams`, `uuid`, `offsetNanos`, `driftPartsPerBillion`, and `syncUncertaintyNanos`, where an uncertainty must be a nonnegative integer. Every stream of the session must give its `uuid` as text, and a session in which two streams have the requested UUID is refused with `InvalidField("uuid")`. `InvalidMap` wraps the problem that `Sync.from_drift` reports for the offset and drift.

Both operations read the elements of a Layers array in order. `std.layers` stores an array as a balanced tree of elements and exports no traversal of it, and so `array_values` lists the leaves from left to right by structural recursion over that tree. A fold over the list then reads each entry once.

```qvr
import clocks as C
import clocks.maps as M
import clocks.sync as Sync
import std.data as D
import std.layers as L
import timecourse as T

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

# The leaves of a Layers array in order. Structural recursion over the element tree that std.layers stores.
define elements(values : L.Elements, rest : D.List[L.Value]) : D.List[L.Value] !{} =
    case values
        L.ElementsEmpty =>
            return rest
        L.ElementsOne(value) =>
            return D.Cons(value, rest)
        L.ElementsSplit(_, left, right) =>
            let tail <- elements(right, rest)
            elements(left, tail)

define array_values(elements_of : L.Elements) : D.List[L.Value] !{} =
    elements(elements_of, D.Nil)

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
                    let annotation_values <- array_values(values)
                    let start : D.Result[RecordingProblem, D.List[T.Timed[String](T.Interval)]] = D.Ok(D.Nil)
                    let found <- D.fold_left[L.Value, D.Result[RecordingProblem, D.List[T.Timed[String](T.Interval)]]](read_entry, start, annotation_values)
                    case found
                        D.Err(problem) =>
                            return D.Err(problem)
                        D.Ok(reversed) =>
                            let entries <- D.reverse[T.Timed[String](T.Interval)](reversed)
                            let valid <- T.validate[String, C0, T.Interval](T.Stream(clock, T.Undeclared, entries))
                            case valid
                                D.Ok(projected) =>
                                    return D.Ok(projected)
                                D.Err(problem) =>
                                    return D.Err(InvalidStream(problem))
                (D.Ok(_), D.Some(_)) =>
                    return D.Err(InvalidField("annotations"))
where
    define read_entry(state : D.Result[RecordingProblem, D.List[T.Timed[String](T.Interval)]], annotation : L.Value) : D.Result[RecordingProblem, D.List[T.Timed[String](T.Interval)]] !{} =
        case state
            D.Err(_) =>
                return state
            D.Ok(reversed) =>
                let found <- temporal_anchor(annotation)
                case found
                    D.None =>
                        return state
                    D.Some(span) =>
                        let run <- C.run_of[C0, C.Metric](clock)
                        let seconds <- C.seconds_per_unit[C0](clock)
                        let item <- read_span(annotation, span, run.session, seconds)
                        case item
                            D.Err(problem) =>
                                return D.Err(problem)
                            D.Ok(value) =>
                                return D.Ok(D.Cons(value, reversed))

define stream_by_uuid(streams : L.Elements, uuid : String) : D.Result[RecordingProblem, L.Value] !{} =
    let entries <- array_values(streams)
    let start : D.Result[RecordingProblem, D.Option[L.Value]] = D.Ok(D.None)
    let found <- D.fold_left[L.Value, D.Result[RecordingProblem, D.Option[L.Value]]](select_stream, start, entries)
    case found
        D.Err(problem) =>
            return D.Err(problem)
        D.Ok(D.None) =>
            return D.Err(UnknownStream(uuid))
        D.Ok(D.Some(value)) =>
            return D.Ok(value)
where
    define select_stream(state : D.Result[RecordingProblem, D.Option[L.Value]], value : L.Value) : D.Result[RecordingProblem, D.Option[L.Value]] !{} =
        case state
            D.Err(_) =>
                return state
            D.Ok(found) =>
                let identity <- text_field(value, "uuid")
                case (identity, found)
                    (D.None, _) =>
                        return D.Err(InvalidField("uuid"))
                    (D.Some(id), D.None) =>
                        if id == uuid then
                            return D.Ok(D.Some(value))
                        else
                            return state
                    (D.Some(id), D.Some(_)) =>
                        if id == uuid then
                            return D.Err(InvalidField("uuid"))
                        else
                            return state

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
        return D.Err(WrongSession(run.session))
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
                        let selected <- stream_by_uuid(streams, stream)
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

## Examples

The first test below reads two spans, over $[0.25, 0.5)$ and $[0.5, 0.75)$ on a clock in seconds, and requires a layer in which one span gives another session to be refused with `WrongSession("other")`. Each span in the fixture gives a start of 100 milliseconds beside its start in nanoseconds, and the expected times are the nanosecond values, so that the test would fail if the millisecond field were read.

The second test reads a span that gives only the millisecond fields, with a start of 250 and an ending of 500. On a clock whose unit is a second it expects 0.25 and 0.5 to within $10^{-12}$, and on a clock whose unit is a millisecond it expects 250 and 500 to within $10^{-9}$.

The third test builds the map for a stream with an offset of 0.25 s and a drift of 100 parts per billion. It expects an affine map with scale $1 + 10^{-7}$ and offset 0.25, each to within $10^{-12}$, and a recorded uncertainty of 20 nanoseconds. The fourth test reads an annotation with neither text nor label and expects the empty string, and the fifth expects `InvalidField("uuid")` for a session with two streams of one UUID.

The sixth test requests a stream of the session `b` with a target clock whose run belongs to the session `a`, on a snapshot that has no records. It expects `WrongSession("a")`, and so this refusal comes before `MissingRecord`.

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

# A span that gives only the millisecond fields, read on clocks whose units are
# a second and a millisecond.
define millisecond_checks() : Bool !{} =
    let run : C.Run = {session = "session", run = "r"}
    let seconds = C.MetricClock(SessionClock, run, "session", 1.0)
    let millis = C.MetricClock(SessionClock, run, "session", 0.001)
    let scope = L.Fields(L.FieldEntry("sessionRef", L.Text("session"), L.FieldsEmpty, L.FieldsEmpty))
    let span = L.Fields(L.FieldEntry("scope", scope, L.FieldEntry("ending", L.Integer(500), L.FieldsEmpty, L.FieldsEmpty), L.FieldEntry("start", L.Integer(250), L.FieldsEmpty, L.FieldsEmpty)))
    let anchor = L.Fields(L.FieldEntry("temporalSpan", span, L.FieldsEmpty, L.FieldsEmpty))
    let annotation = L.Fields(L.FieldEntry("anchor", anchor, L.FieldsEmpty, L.FieldEntry("text", L.Text("rounded"), L.FieldsEmpty, L.FieldsEmpty)))
    let entries = L.Array(L.ElementsOne(annotation))
    let layer = L.Fields(L.FieldEntry("annotations", entries, L.FieldsEmpty, L.FieldsEmpty))
    let snapshot = L.BoundSnapshot("pin", "schema", D.None, L.FieldEntry("layer", layer, L.FieldsEmpty, L.FieldsEmpty))
    let in_seconds <- spans[SessionClock](snapshot, "layer", seconds)
    let in_millis <- spans[SessionClock](snapshot, "layer", millis)
    case (in_seconds, in_millis)
        (D.Ok(T.Stream(_, _, D.Cons(T.Held(a, b, "rounded"), D.Nil))), D.Ok(T.Stream(_, _, D.Cons(T.Held(c, d, "rounded"), D.Nil)))) =>
            return abs(a - 0.25) < 1.0e-12 && abs(b - 0.5) < 1.0e-12 && abs(c - 250.0) < 1.0e-9 && abs(d - 500.0) < 1.0e-9
        _ =>
            return false

test "a span with only millisecond fields is read in the clock's unit" [numbers=float64] =
    expect millisecond_checks()

test "a session stream map preserves the calibrated alignment uncertainty" [numbers=float64] =
    expect map_checks()

define untitled_span_checks() : Bool !{} =
    let run : C.Run = {session = "session", run = "r"}
    let clock = C.MetricClock(SessionClock, run, "session", 1.0)
    let span = L.Fields(L.FieldEntry("startNanos", L.Integer(250000000), L.FieldEntry("endingNanos", L.Integer(500000000), L.FieldsEmpty, L.FieldsEmpty), L.FieldsEmpty))
    let anchor = L.Fields(L.FieldEntry("temporalSpan", span, L.FieldsEmpty, L.FieldsEmpty))
    let bare = L.Fields(L.FieldEntry("anchor", anchor, L.FieldsEmpty, L.FieldsEmpty))
    let layer = L.Fields(L.FieldEntry("annotations", L.Array(L.ElementsOne(bare)), L.FieldsEmpty, L.FieldsEmpty))
    let snapshot = L.BoundSnapshot("pin", "schema", D.None, L.FieldEntry("layer", layer, L.FieldsEmpty, L.FieldsEmpty))
    let projected <- spans[SessionClock](snapshot, "layer", clock)
    case projected
        D.Ok(T.Stream(_, _, D.Cons(T.Held(a, b, ""), D.Nil))) =>
            return abs(a - 0.25) < 1.0e-12 && abs(b - 0.5) < 1.0e-12
        _ =>
            return false

define duplicate_stream_checks() : Bool !{} =
    let run : C.Run = {session = "session", run = "r"}
    let source = C.MetricClock(StreamClock, run, "source", 1.0)
    let target = C.MetricClock(SessionClock, run, "session", 1.0)
    let offset = L.FieldEntry("offsetNanos", L.Integer(250000000), L.FieldEntry("driftPartsPerBillion", L.Integer(100), L.FieldsEmpty, L.FieldsEmpty), L.FieldsEmpty)
    let keys = L.FieldEntry("uuid", L.Text("raw"), L.FieldsEmpty, L.FieldsEmpty)
    let stream = L.Fields(L.FieldEntry("syncUncertaintyNanos", L.Integer(20), offset, keys))
    let record = L.Fields(L.FieldEntry("streams", L.Array(L.ElementsSplit(1, L.ElementsOne(stream), L.ElementsOne(stream))), L.FieldsEmpty, L.FieldsEmpty))
    let snapshot = L.BoundSnapshot("pin", "schema", D.None, L.FieldEntry("session", record, L.FieldsEmpty, L.FieldsEmpty))
    let map <- stream_map[StreamClock, SessionClock](snapshot, "session", "raw", source, target)
    case map
        D.Err(InvalidField("uuid")) =>
            return true
        _ =>
            return false

test "an annotation with neither text nor label is held as the empty string" [numbers=float64] =
    expect untitled_span_checks()

test "a session with two streams of one UUID is refused" [numbers=float64] =
    expect duplicate_stream_checks()

define foreign_target_checks() : Bool !{} =
    let run : C.Run = {session = "a", run = "r"}
    let source = C.MetricClock(StreamClock, run, "source", 1.0)
    let target = C.MetricClock(SessionClock, run, "session", 1.0)
    let snapshot = L.BoundSnapshot("pin", "schema", D.None, L.FieldsEmpty)
    let map <- stream_map[StreamClock, SessionClock](snapshot, "b", "raw", source, target)
    case map
        D.Err(WrongSession(found)) =>
            return found == "a"
        _ =>
            return false

test "a target clock of another session is refused with the session of the clock" [numbers=float64] =
    expect foreign_target_checks()
```

## References

- *Layers acquisition lexicon*. Defines stream identifiers, offsets, drift, and synchronization uncertainty. [Layers acquisition stream](https://docs.layers.pub/lexicons/acquisition/#stream)
- *Layers annotation lexicon*. Defines annotation layers and the anchors that an annotation can carry. [Layers annotation layer](https://docs.layers.pub/lexicons/annotation/#annotationlayer)
- *Layers temporal spans*. Defines spans with signed endpoints relative to a session, in which the nanosecond fields are authoritative over the millisecond fields when both are present. [Layers temporal spans](https://docs.layers.pub/lexicons/defs/#temporalspan)
