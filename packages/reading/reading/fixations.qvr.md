# Measures derived from fixations

A scanpath is a list of fixations in time order. Each fixation has a
duration and the identity of its region in reading order. For a given
region, the first pass starts at its first fixation before the eyes
advance beyond it. The first-fixation duration is that fixation alone,
and gaze duration includes every successive fixation in the region
before the first departure.

Go-past time includes all time from first entry until the eyes first
advance past the region, including time spent revisiting earlier regions.
Selective go-past counts only fixations in the region during that
interval. A trial that ends during the interval right-censors go-past
time at the accumulated duration. Total time counts every fixation in
the region, including refixations after later regions were seen.

## Increments of a regional measurement

The same path gives a set of increments for modeling its derived measurements
jointly. After the initial fixation, remaining time during the first pass
completes gaze duration. A return before the eyes advance contributes to
selective go-past, as does the first pass. Earlier regions visited during this
interval account for the remaining go-past time. Returns after advance add to
the total but belong to a different interval. An `advanced` flag indicates
whether the interval was completed in the observed path.

```qvr
import chronometry as C
import std.data as D

export record Fixation {region : Int, duration : Real}
export record Measures { first_fixation : C.Duration, gaze : C.Duration, go_past : C.Duration, selective_go_past : C.Duration, total : Real, regressions_in : Int, first_pass_regression : Bool}
export record Increments { first : Real, rest_of_gaze : Real, target_returns_before_advance : Real, earlier_before_advance : Real, target_returns_after_advance : Real, advanced : Bool}

record State { started : Bool, crossed : Bool, left : Bool, earlier : D.Option[Int], first : Real, gaze : Real, past : Real, selective : Real, total : Real, regressions : Int, regression : Bool}

define enter_from_later(previous : D.Option[Int], target : Int) : Bool !{} =
    case previous
        D.None =>
            return false
        D.Some(region) =>
            return region > target

define advance(acc : State, fix : Fixation, target : Int) : State !{} =
    let here = fix.region == target
    let later = fix.region > target
    let start = here && not acc.started && not acc.crossed
    let started = start || acc.started
    let in_past = started && not acc.crossed && not later
    let left = started && (acc.left || not here)
    let regression = acc.regression || (acc.started && not acc.left && fix.region < target)
    let from_later <- enter_from_later(acc.earlier, target)
    return { started = started, crossed = acc.crossed || later, left = left, earlier = D.Some(fix.region), first = select(start, fix.duration, acc.first), gaze = acc.gaze + select(in_past && here && not left, fix.duration, 0.0), past = acc.past + select(in_past, fix.duration, 0.0), selective = acc.selective + select(in_past && here, fix.duration, 0.0), total = acc.total + select(here, fix.duration, 0.0), regressions = acc.regressions + select(here && from_later, 1, 0), regression = regression}

define read(fixations : D.List[Fixation], target : Int, state : State) : State !{} =
    case fixations
        D.Nil =>
            return state
        D.Cons(fix, rest) =>
            let following <- advance(state, fix, target)
            read(rest, target, following)

define go_past(state : State) : C.Duration !{} =
    if state.crossed then
        return C.Time(state.past)
    else
        return C.AtLeast(state.past)

define summarize(fixations : D.List[Fixation], target : Int) : State !{} =
    let initial : State = { started = false, crossed = false, left = false, earlier = D.None, first = 0.0, gaze = 0.0, past = 0.0, selective = 0.0, total = 0.0, regressions = 0, regression = false}
    read(fixations, target, initial)

export define increments(fixations : D.List[Fixation], target : Int) : D.Option[Increments] !{} =
    let found <- summarize(fixations, target)
    if found.started then
        return D.Some({first = found.first, rest_of_gaze = found.gaze - found.first, target_returns_before_advance = found.selective - found.gaze, earlier_before_advance = found.past - found.selective, target_returns_after_advance = found.total - found.selective, advanced = found.crossed})
    else
        return D.None

export define measures(fixations : D.List[Fixation], target : Int) : Measures !{} =
    let found <- summarize(fixations, target)
    if not found.started then
        return { first_fixation = C.Missing, gaze = C.Missing, go_past = C.Missing, selective_go_past = C.Missing, total = found.total, regressions_in = found.regressions, first_pass_regression = found.regression}
    else
        let past <- go_past(found)
        return { first_fixation = C.Time(found.first), gaze = C.Time(found.gaze), go_past = past, selective_go_past = C.Time(found.selective), total = found.total, regressions_in = found.regressions, first_pass_regression = found.regression}
```

Consider region/duration pairs $(1,200),(2,250),(2,100),(4,300),(3,150),
(2,120),(4,200)$. For region 2, the first fixation is 250, gaze and
go-past are both 350, and total time is 470. Region 3 is skipped on
the first pass though it later receives 150. Region 4's go-past time is
at least 770, and its two visits give selective go-past and total time
of 500. The fourth region has 200 units of return time before advance and
270 units earlier in the path during the same interval. The second region's
120 units of return time occur after the eyes have advanced beyond it.

```qvr
define single(region : Int, duration : Real) : Fixation !{} =
    return {region = region, duration = duration}

define measures_fixture() : Bool !{} =
    let f1 <- single(1, 200.0)
    let f2 <- single(2, 250.0)
    let f3 <- single(2, 100.0)
    let f4 <- single(4, 300.0)
    let f5 <- single(3, 150.0)
    let f6 <- single(2, 120.0)
    let f7 <- single(4, 200.0)
    let path = D.Cons(f1, D.Cons(f2, D.Cons(f3, D.Cons(f4, D.Cons(f5, D.Cons(f6, D.Cons(f7, D.Nil)))))))
    let second <- measures(path, 2)
    let third <- measures(path, 3)
    let fourth <- measures(path, 4)
    case (second.first_fixation, second.gaze, second.go_past, third.gaze, fourth.go_past, fourth.selective_go_past)
        (C.Time(first), C.Time(gaze), C.Time(past), C.Missing, C.AtLeast(censored), C.Time(selective)) =>
            return first == 250.0 && gaze == 350.0 && past == 350.0 && second.total == 470.0 && second.regressions_in == 1 && third.total == 150.0 && censored == 770.0 && selective == 500.0 && fourth.total == 500.0 && fourth.first_pass_regression
        _ =>
            return false

test "refixations, first-pass skipping, and trial end affect distinct measures" =
    expect measures_fixture()

define increments_fixture() : Bool !{} =
    let path : D.List[Fixation] = D.Cons({region = 2, duration = 250.0}, D.Cons({region = 2, duration = 100.0}, D.Cons({region = 4, duration = 300.0}, D.Cons({region = 3, duration = 150.0}, D.Cons({region = 2, duration = 120.0}, D.Cons({region = 4, duration = 200.0}, D.Nil))))))
    let second <- increments(path, 2)
    let third <- increments(path, 3)
    let fourth <- increments(path, 4)
    case (second, third, fourth)
        (D.Some(a), D.None, D.Some(b)) =>
            return a.first == 250.0 && a.rest_of_gaze == 100.0 && a.target_returns_before_advance == 0.0 && a.earlier_before_advance == 0.0 && a.target_returns_after_advance == 120.0 && a.advanced && b.first == 300.0 && b.rest_of_gaze == 0.0 && b.target_returns_before_advance == 200.0 && b.earlier_before_advance == 270.0 && b.target_returns_after_advance == 0.0 && not b.advanced
        _ =>
            return false

test "joint increments retain the phase of refixations and incomplete advance" =
    expect increments_fixture()
```
