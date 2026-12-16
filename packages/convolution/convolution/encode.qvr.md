# Event and interval encoding

An event with value $v$ at time $u$ contributes $v h_c(t-u)$ to component $c$ at the prediction time $t$. A held value on $[a,b)$ contributes $v[H_c(t-a)-H_c(t-b)]$, which integrates the response over the full interval. Clock units are converted to seconds before either kernel is evaluated, and the stream and prediction grid must describe the same metric clock.

The encoder builds a balanced tree over consecutive stream entries. Each branch records the earliest start and latest end in its subtree. A query skips branches whose lag bounds lie outside the basis support. Time-ordered events within the window form a contiguous range, so the work per query grows with the number of events in that range and logarithmically with the stream length. Contributions retain the order of the input stream.

```qvr
import clocks as C
import clocks.grids as G
import convolution as Cv
import std.data as D
import std.math as Math
import timecourse as T

export family Predictor[C0 : Type] : Type
    constructor Impulses : T.Stream[Real, C0, T.Point] -> Predictor[C0]
    constructor Spans : T.Stream[Real, C0, T.Interval] -> Predictor[C0]

define sample_at(entries : D.List[T.Timed[Real](T.Point)], kernel : Cv.Kernel, output : Real, total : Real) : Real !{} =
    case entries
        D.Nil =>
            return total
        D.Cons(T.Event(at, value), rest) =>
            let score <- kernel(output - at)
            sample_at(rest, kernel, output, total + value * score)

export define sample_points[n : Nat](entries : D.List[T.Timed[Real](T.Point)], times : Real[Fin n], kernel : Cv.Kernel) : Real[Fin n] !{} =
    let values <- traverse(times, at -> sample_at(entries, kernel, at, 0.0))
    return values

define finite_values[n : Nat](values : Real[Fin n]) : Bool !{} =
    let bound <- Math.inf()
    fold(values, true, valid -> value -> valid && -bound < value && value < bound)

define finite_entries[s : T.Support](entries : D.List[T.Timed[Real](s)]) : Bool !{} =
    case entries
        D.Nil =>
            return true
        D.Cons(entry, rest) =>
            let bounds <- support_bounds[s](entry)
            let valid <- Math.finite(bounds.value)
            if valid then
                finite_entries[s](rest)
            else
                return false

define finite_row[K : Nat](ok : Bool, row : Real[Fin K]) : Bool !{} =
    let finite <- finite_values[K](row)
    return ok && finite

define checked_rows[n : Nat, K : Nat](rows : Real[Fin n, Fin K]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let valid <- fold(rows, true, ok -> row -> finite_row(ok, row))
    if valid then
        return D.Ok(rows)
    else
        return D.Err(Cv.NonFinite)

family SupportTree : Type
    constructor EmptySupport : SupportTree
    constructor SupportEntry : Real * Real * Real -> SupportTree
    constructor SupportBranch : Real * Real * SupportTree * SupportTree -> SupportTree

family SupportSplit[s : T.Support] : Type = {earliest : Real, latest : Real, tree : SupportTree, rest : D.List[T.Timed[Real](s)]}

record SupportBounds {start : Real, stop : Real, value : Real}

define support_bounds[s : T.Support](entry : T.Timed[Real](s)) : SupportBounds !{} =
    case entry
        T.Event(time, value) =>
            return {start = time, stop = time, value = value}
        T.Held(start, stop, value) =>
            return {start = start, stop = stop, value = value}
        T.Sample(time, value) =>
            return {start = time, stop = time, value = value}

define build_support[s : T.Support](entries : D.List[T.Timed[Real](s)], count : Int) : SupportSplit[s] !{} =
    if count > 1 then
        let middle = int(floor(real(count) / 2.0))
        let first <- build_support[s](entries, middle)
        let second <- build_support[s](first.rest, count - middle)
        let earliest = min(first.earliest, second.earliest)
        let latest = max(first.latest, second.latest)
        return {earliest = earliest, latest = latest, tree = SupportBranch(earliest, latest, first.tree, second.tree), rest = second.rest}
    else
        case entries
            D.Nil =>
                return {earliest = 0.0, latest = 0.0, tree = EmptySupport, rest = D.Nil}
            D.Cons(entry, rest) =>
                let bounds <- support_bounds[s](entry)
                return {earliest = bounds.start, latest = bounds.stop, tree = SupportEntry(bounds.start, bounds.stop, bounds.value), rest = rest}

define support_tree[s : T.Support](entries : D.List[T.Timed[Real](s)]) : SupportTree !{} =
    let count <- D.length[T.Timed[Real](s)](entries)
    let built <- build_support[s](entries, count)
    return built.tree

define window_row[K : Nat](basis : Cv.Basis[K], tree : SupportTree, at : Real, seconds : Real, total : Real[Fin K], add : Real * Real * Real * Real[Fin K] -> Real[Fin K] !{}) : Real[Fin K] !{} =
    case tree
        EmptySupport =>
            return total
        SupportEntry(start, stop, value) =>
            add((at - start) * seconds, (at - stop) * seconds, value, total)
        SupportBranch(earliest, latest, first, second) =>
            if (at - earliest) * seconds < basis.low || (at - latest) * seconds > basis.high then
                return total
            else
                let before <- window_row[K](basis, first, at, seconds, total, add)
                window_row[K](basis, second, at, seconds, before, add)

export define encode_points[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], x : T.Stream[Real, C0, T.Point], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- T.validate[Real, C0, T.Point](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(T.Stream(clock, _, entries)), G.Times(target, times)) =>
            let same <- C.same_metric[C0](clock, target)
            let times_ok <- finite_values[n](times)
            let values_ok <- finite_entries[T.Point](entries)
            if not same then
                return D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun)))
            else
                if not times_ok then
                    return D.Err(Cv.TimeProblem(T.InvalidTime))
                else
                    if values_ok then
                        let seconds <- C.seconds_per_unit[C0](clock)
                        let tree <- support_tree[T.Point](entries)
                        let zero = for k : Fin K. 0.0
                        let rows <- traverse(times, time -> point_row(basis, tree, time, seconds, zero))
                        checked_rows[n, K](rows)
                    else
                        return D.Err(Cv.NonFinite)

define point_row[K : Nat](basis : Cv.Basis[K], tree : SupportTree, at : Real, seconds : Real, initial : Real[Fin K]) : Real[Fin K] !{} =
    window_row[K](basis, tree, at, seconds, initial, add)
where
    define add(lag : Real, unused : Real, value : Real, total : Real[Fin K]) : Real[Fin K] !{} =
        if lag >= basis.low && lag <= basis.high then
            let response <- basis.values(lag)
            return total + value * response
        else
            return total

define interval_row[K : Nat](basis : Cv.Basis[K], tree : SupportTree, at : Real, seconds : Real, initial : Real[Fin K]) : Real[Fin K] !{} =
    window_row[K](basis, tree, at, seconds, initial, add)
where
    define add(upper : Real, lower : Real, value : Real, total : Real[Fin K]) : Real[Fin K] !{} =
        if upper > basis.low && lower < basis.high then
            let end <- basis.integrals(min(upper, basis.high))
            let begin <- basis.integrals(max(lower, basis.low))
            return total + value * (end - begin)
        else
            return total

export define encode_intervals[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], x : T.Stream[Real, C0, T.Interval], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- T.validate[Real, C0, T.Interval](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(T.Stream(clock, _, entries)), G.Times(target, times)) =>
            let same <- C.same_metric[C0](clock, target)
            let times_ok <- finite_values[n](times)
            let values_ok <- finite_entries[T.Interval](entries)
            if not same then
                return D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun)))
            else
                if not times_ok then
                    return D.Err(Cv.TimeProblem(T.InvalidTime))
                else
                    if values_ok then
                        let seconds <- C.seconds_per_unit[C0](clock)
                        let tree <- support_tree[T.Interval](entries)
                        let zero = for k : Fin K. 0.0
                        let rows <- traverse(times, time -> interval_row(basis, tree, time, seconds, zero))
                        checked_rows[n, K](rows)
                    else
                        return D.Err(Cv.NonFinite)

export define encode[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], x : Predictor[C0], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    case x
        Impulses(points) =>
            encode_points[C0, n, K](basis, points, at)
        Spans(intervals) =>
            encode_intervals[C0, n, K](basis, intervals, at)
```

## Design arrays

`design` arranges the encoded predictors as an array whose axes are prediction time, predictor, and basis component. Its predictor extent must equal the length of the input list.

```qvr
define design_columns[C0 : Type, n : Nat, K : Nat](basis : Cv.Basis[K], xs : D.List[Predictor[C0]], at : G.Times[C0, n]) : D.Result[Cv.Problem, D.List[Real[Fin n, Fin K]]] !{} =
    case xs
        D.Nil =>
            return D.Ok(D.Nil)
        D.Cons(x, rest) =>
            let column <- encode[C0, n, K](basis, x, at)
            case column
                D.Err(issue) =>
                    return D.Err(issue)
                D.Ok(entries) =>
                    let tail <- design_columns[C0, n, K](basis, rest, at)
                    case tail
                        D.Err(issue) =>
                            return D.Err(issue)
                        D.Ok(columns) =>
                            return D.Ok(D.Cons(entries, columns))

define column_at[n : Nat, K : Nat](columns : D.List[Real[Fin n, Fin K]], position : Int) : Real[Fin n, Fin K] !{} =
    case columns
        D.Nil =>
            return for t : Fin n. for k : Fin K. 0.0
        D.Cons(column, tail) =>
            if position == 0 then
                return column
            else
                column_at[n, K](tail, position - 1)

export define design[C0 : Type, n : Nat, p : Nat, K : Nat](basis : Cv.Basis[K], xs : D.List[Predictor[C0]], at : G.Times[C0, n]) : D.Result[Cv.Problem, Real[Fin n, Fin p, Fin K]] !{} =
    let indices = for j : Fin p. j
    let count <- D.length[Predictor[C0]](xs)
    if count == length(indices) then
        let rendered <- design_columns[C0, n, K](basis, xs, at)
        case rendered
            D.Err(issue) =>
                return D.Err(issue)
            D.Ok(columns) =>
                let predictors <- traverse(indices, j -> column_at(columns, j))
                let output = for t : Fin n. for j : Fin p. for k : Fin K. predictors[j, t, k]
                return D.Ok(output)
    else
        return D.Err(Cv.InvalidParameters)
```

## History-dependent kernels

`history_points` generalizes impulse encoding by giving a response function the current event, its strictly earlier events in reverse stream order, and the lag at the prediction time. This represents a contextual prediction $Z_{tc}=\sum_{i:t_i\le t}g_c(e_i,\mathcal H_i,t-t_i)$, wherein $g_c$ computes the complete contribution of an event, including its value or mark. An event at the query time contributes at zero lag. Coincident events share the same history.

Histories inherit the payload type of the stream, so a response can read marks as well as times. The lag is in seconds. The history list retains the stream's time units, and `seconds_per_unit` gives the conversion for a response that compares two entries in that list.

```qvr
export family History[P : Type] : Type = {event : T.Timed[P](T.Point), earlier : D.List[T.Timed[P](T.Point)], lag : Real, seconds_per_unit : Real}

family EventHistory[P : Type] : Type = {event : T.Timed[P](T.Point), earlier : D.List[T.Timed[P](T.Point)]}

define strictly_earlier[P : Type](entries : D.List[T.Timed[P](T.Point)], cutoff : Real, previous : D.List[T.Timed[P](T.Point)]) : D.List[T.Timed[P](T.Point)] !{} =
    case entries
        D.Nil =>
            return previous
        D.Cons(T.Event(time, value), rest) =>
            if time < cutoff then
                strictly_earlier[P](rest, cutoff, D.Cons(T.Event(time, value), previous))
            else
                strictly_earlier[P](rest, cutoff, previous)

define histories[P : Type](entries : D.List[T.Timed[P](T.Point)], whole : D.List[T.Timed[P](T.Point)]) : D.List[EventHistory[P]] !{} =
    case entries
        D.Nil =>
            return D.Nil
        D.Cons(T.Event(time, value), rest) =>
            let previous <- strictly_earlier[P](whole, time, D.Nil)
            let tail <- histories[P](rest, whole)
            let entry : EventHistory[P] = {event = T.Event(time, value), earlier = previous}
            return D.Cons(entry, tail)

define ordered_events[P : Type](entries : D.List[T.Timed[P](T.Point)], previous : Real) : Bool !{} =
    case entries
        D.Nil =>
            return true
        D.Cons(T.Event(time, _), rest) =>
            if time >= previous then
                ordered_events[P](rest, time)
            else
                return false

define shared_histories[P : Type](entries : D.List[T.Timed[P](T.Point)], previous : Real, coincident : D.List[T.Timed[P](T.Point)], earlier : D.List[T.Timed[P](T.Point)]) : D.List[EventHistory[P]] !{} =
    case entries
        D.Nil =>
            return D.Nil
        D.Cons(T.Event(time, value), rest) =>
            let event : T.Timed[P](T.Point) = T.Event(time, value)
            if time == previous then
                let tail <- shared_histories[P](rest, time, D.Cons(event, coincident), earlier)
                let entry : EventHistory[P] = {event = event, earlier = earlier}
                return D.Cons(entry, tail)
            else
                let past <- D.append[T.Timed[P](T.Point)](coincident, earlier)
                let tail <- shared_histories[P](rest, time, D.Cons(event, D.Nil), past)
                let entry : EventHistory[P] = {event = event, earlier = past}
                return D.Cons(entry, tail)

define event_histories[P : Type](entries : D.List[T.Timed[P](T.Point)], ordered : Bool, start : Real) : D.List[EventHistory[P]] !{} =
    if ordered then
        shared_histories[P](entries, start, D.Nil, D.Nil)
    else
        histories[P](entries, entries)

define history_row[P : Type, K : Nat](entries : D.List[EventHistory[P]], response : History[P] -> Real[Fin K] !{}, at : Real, seconds : Real, ordered : Bool, total : Real[Fin K]) : Real[Fin K] !{} =
    case entries
        D.Nil =>
            return total
        D.Cons(entry, rest) =>
            case entry.event
                T.Event(time, _) =>
                    if time <= at then
                        let input : History[P] = {event = entry.event, earlier = entry.earlier, lag = (at - time) * seconds, seconds_per_unit = seconds}
                        let contribution <- response(input)
                        history_row[P, K](rest, response, at, seconds, ordered, total + contribution)
                    else
                        if ordered then
                            return total
                        else
                            history_row[P, K](rest, response, at, seconds, ordered, total)

export define history_points[P : Type, C0 : Type, n : Nat, K : Nat](x : T.Stream[P, C0, T.Point], at : G.Times[C0, n], response : History[P] -> Real[Fin K] !{}) : D.Result[Cv.Problem, Real[Fin n, Fin K]] !{} =
    let checked <- T.validate[P, C0, T.Point](x)
    case (checked, at)
        (D.Err(issue), _) =>
            return D.Err(Cv.TimeProblem(issue))
        (D.Ok(T.Stream(clock, _, entries)), G.Times(target, times)) =>
            let same <- C.same_metric[C0](clock, target)
            let times_ok <- finite_values[n](times)
            if not same then
                return D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun)))
            else
                if not times_ok then
                    return D.Err(Cv.TimeProblem(T.InvalidTime))
                else
                    let seconds <- C.seconds_per_unit[C0](clock)
                    let infinity <- Math.inf()
                    let ordered <- ordered_events[P](entries, -infinity)
                    let contextual <- event_histories[P](entries, ordered, -infinity)
                    let zero = for k : Fin K. 0.0
                    let rows <- traverse(times, time -> history_row(contextual, response, time, seconds, ordered, zero))
                    checked_rows[n, K](rows)
```

## Tests

An impulse of magnitude two at one second reaches the triangular kernel's peak at 1.5 seconds. A unit-height box applied to a value of two held from one to two seconds gives responses of zero, one, and 1.5 at the prediction times in the fixture. The same held input under the triangle gives 0.5 at 1.5 seconds, one at two seconds, and zero at three seconds.

```qvr
family Acquisition : Type
    constructor Acquisition : Acquisition

define clock(run : String, seconds : Real) : C.Clock[Acquisition](C.Metric) !{} =
    let key : C.Run = {session = "s", run = run}
    return C.MetricClock(Acquisition, key, "acquisition", seconds)

define point_and_span() : Bool !{} =
    let base <- clock("first", 0.001)
    let events : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(1000.0, 2.0), D.Nil)
    let loads : D.List[T.Timed[Real](T.Interval)] = D.Cons(T.Held(5000.0, 6000.0, 4.0), D.Cons(T.Held(-5000.0, -4000.0, 7.0), D.Cons(T.Held(1000.0, 2000.0, 2.0), D.Nil)))
    let impulse : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, events)
    let span : T.Stream[Real, Acquisition, T.Interval] = T.Stream(base, T.Undeclared, loads)
    let grid : G.Times[Acquisition, 3] = G.Times(base, [500.0, 1500.0, 2250.0])
    let held_grid : G.Times[Acquisition, 3] = G.Times(base, [1500.0, 2000.0, 3000.0])
    let pulse <- Cv.triangle(0.5, 1.0)
    let box <- Cv.box(0.0, 1.0)
    case (pulse, box)
        (D.Ok(t), D.Ok(b)) =>
            let point_values <- encode_points[Acquisition, 3, 1](t, impulse, grid)
            let box_values <- encode_intervals[Acquisition, 3, 1](b, span, grid)
            let held_values <- encode_intervals[Acquisition, 3, 1](t, span, held_grid)
            case (point_values, box_values, held_values)
                (D.Ok(z), D.Ok(h), D.Ok(w)) =>
                    return z[0, 0] == 0.0 && z[1, 0] == 2.0 && z[2, 0] == 0.0 && h[0, 0] == 0.0 && h[1, 0] == 1.0 && h[2, 0] == 1.5 && w[0, 0] == 0.5 && w[1, 0] == 1.0 && w[2, 0] == 0.0
                _ =>
                    return false
        _ =>
            return false

define direct_design() : Bool !{} =
    let base <- clock("first", 1.0)
    let other <- clock("second", 1.0)
    let events : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(0.0, 1.0), D.Cons(T.Event(1.0, 1.0), D.Nil))
    let stream : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, events)
    let predictors : D.List[Predictor[Acquisition]] = D.Cons(Impulses(stream), D.Nil)
    let schedule : G.Times[Acquisition, 3] = G.Times(base, [0.0, 1.0, 2.0])
    let wrong : G.Times[Acquisition, 3] = G.Times(other, [0.0, 1.0, 2.0])
    let taps <- Cv.fir[2](0.0, 1.0)
    case taps
        D.Ok(b) =>
            let calculated <- design[Acquisition, 3, 1, 2](b, predictors, schedule)
            let refused <- encode_points[Acquisition, 3, 2](b, stream, wrong)
            case (calculated, refused)
                (D.Ok(z), D.Err(Cv.TimeProblem(T.TimeProblem(C.WrongRun)))) =>
                    let predicted = for i : Fin 3. z[i, 0, 0] + 2.0 * z[i, 0, 1]
                    return predicted[0] == 1.0 && predicted[1] == 3.0 && predicted[2] == 2.0
                _ =>
                    return false
        D.Err(_) =>
            return false

test "impulse and held inputs use kernel values and differences of integrals" [numbers=float64] =
    expect point_and_span()

test "FIR design superposes two events and refuses another run" [numbers=float64] =
    expect direct_design()

define stationary_reduction(basis : Cv.Basis[1], stream : T.Stream[Real, Acquisition, T.Point], at : G.Times[Acquisition, 3]) : Bool !{} =
    let stationary <- encode_points[Acquisition, 3, 1](basis, stream, at)
    let contextual <- history_points[Real, Acquisition, 3, 1](stream, at, fixed)
    case (stationary, contextual)
        (D.Ok(a), D.Ok(b)) =>
            return a[0, 0] == b[0, 0] && a[1, 0] == b[1, 0] && a[2, 0] == b[2, 0]
        _ =>
            return false
where
    define fixed(h : History[Real]) : Real[Fin 1] !{} =
        case h.event
            T.Event(_, value) =>
                let response <- basis.values(h.lag)
                return value * response

family Evidence : Type
    constructor Evidence : Evidence

define amplification(h : History[T.Mark[Real, Evidence]]) : Real[Fin 1] !{} =
    case h.event
        T.Event(_, mark) =>
            let count <- D.length[T.Timed[T.Mark[Real, Evidence]](T.Point)](h.earlier)
            return [select(h.lag < 1.5, mark.value * (1.0 + real(count)), 0.0)]

define history_examples() : Bool !{} =
    let base <- clock("first", 0.001)
    let real_entries : D.List[T.Timed[Real](T.Point)] = D.Cons(T.Event(0.0, 2.0), D.Cons(T.Event(1000.0, 3.0), D.Cons(T.Event(1000.0, 5.0), D.Cons(T.Event(3000.0, 7.0), D.Nil))))
    let real_stream : T.Stream[Real, Acquisition, T.Point] = T.Stream(base, T.Undeclared, real_entries)
    let a : T.Mark[Real, Evidence] = {occurrence = "a", available = C.Tick[Evidence](0), value = 2.0}
    let b : T.Mark[Real, Evidence] = {occurrence = "b", available = C.Tick[Evidence](1), value = 3.0}
    let c : T.Mark[Real, Evidence] = {occurrence = "c", available = C.Tick[Evidence](1), value = 5.0}
    let d : T.Mark[Real, Evidence] = {occurrence = "d", available = C.Tick[Evidence](3), value = 7.0}
    let marked : D.List[T.Timed[T.Mark[Real, Evidence]](T.Point)] = D.Cons(T.Event(0.0, a), D.Cons(T.Event(1000.0, b), D.Cons(T.Event(1000.0, c), D.Cons(T.Event(3000.0, d), D.Nil))))
    let unordered : D.List[T.Timed[T.Mark[Real, Evidence]](T.Point)] = D.Cons(T.Event(3000.0, d), D.Cons(T.Event(1000.0, b), D.Cons(T.Event(0.0, a), D.Cons(T.Event(1000.0, c), D.Nil))))
    let stream : T.Stream[T.Mark[Real, Evidence], Acquisition, T.Point] = T.Stream(base, T.Undeclared, marked)
    let unsorted : T.Stream[T.Mark[Real, Evidence], Acquisition, T.Point] = T.Stream(base, T.Undeclared, unordered)
    let at : G.Times[Acquisition, 3] = G.Times(base, [0.0, 1000.0, 2000.0])
    let basis <- Cv.box(0.0, 1.5)
    let result <- history_points[T.Mark[Real, Evidence], Acquisition, 3, 1](stream, at, amplification)
    let reordered <- history_points[T.Mark[Real, Evidence], Acquisition, 3, 1](unsorted, at, amplification)
    case (basis, result, reordered)
        (D.Ok(fixed), D.Ok(values), D.Ok(others)) =>
            let reduced <- stationary_reduction(fixed, real_stream, at)
            let stationary <- encode_points[Acquisition, 3, 1](fixed, real_stream, at)
            case stationary
                D.Ok(z) =>
                    return reduced && z[0, 0] == 2.0 && z[1, 0] == 10.0 && z[2, 0] == 8.0 && values[0, 0] == 2.0 && values[1, 0] == 18.0 && values[2, 0] == 16.0 && others[0, 0] == 2.0 && others[1, 0] == 18.0 && others[2, 0] == 16.0
                D.Err(_) =>
                    return false
        _ =>
            return false

test "a fixed history kernel reduces exactly and marked history ignores coincident and future events" [numbers=float64] =
    expect history_examples()
```
