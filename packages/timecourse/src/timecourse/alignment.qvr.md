---
title: "Allocating events to times"
description: "Places a parser measure at one or more onsets through anchors whose shares sum to one, conserving its mass."
---

A measure computed at a word must enter a model of a recording at some time, even when the word has two recorded onsets or none. A parser reports a measure at an occurrence, such as a token of a word, but an occurrence need not have exactly one time on the recording clock. A word that the parser treats as one token may be presented as two, each with its own onset, and a word whose onset was never recorded has no time at all. In the first case some rule must say how much of the measure each onset receives, and in the second the measure must not be treated as though it had been placed.

This module handles both cases with a list of *anchors*, each of which assigns a share of the measure at one occurrence to one time, with the shares for an occurrence constrained to sum to one. The sections below define the allocation that a list of anchors determines, state the sense in which it conserves the measure, and list the inputs that it refuses.

## Anchors and shares

An anchor is a triple $(o, t, \pi)$ of an occurrence, a time on the target [clock](../timecourse.qvr.md), and a share. For a list of anchors and a [mark](../timecourse.qvr.md) $m = (o, a, v)$, let $(t_1, \pi_1), \ldots, (t_J, \pi_J)$ be the times and shares of the anchors whose occurrence is $o$, in list order. The allocation of $m$ is defined when

$$
J \ge 1, \qquad t_j \text{ finite}, \qquad 0 \le \pi_j \le 1, \qquad \Bigl|\sum_{j=1}^{J} \pi_j - 1\Bigr| \le 10^{-9}, \tag{1}
$$

and it is then the sequence of events

$$
\mathrm{place}(m) = \bigl\langle \mathrm{Event}\bigl(t_j,\ (o,\ a,\ (v, \pi_j))\bigr) \bigr\rangle_{j=1}^{J}. \tag{2}
$$

Each event keeps the occurrence and the availability of the mark, and its value is an `Allocated` record that pairs the original value with the share. The pair is kept apart because $v$ may have any type, while a product of the two is defined only for values that can be scaled. `place` concatenates (2) over the marks in the order given, labels the result with the caller's clock, gives it an undeclared extent, and passes it through `T.validate`.

For real values, `amplitudes` multiplies each value by its share. In terms of the [Dirac measures](https://en.wikipedia.org/wiki/Dirac_measure) that a point stream denotes, the mark $m$ is thus sent to

$$
\mu_m = \sum_{j=1}^{J} \pi_j\, v\, \delta_{t_j}. \tag{3}
$$

## Conservation

The constraint on the shares in (1) makes the allocation conserve the measure. The total mass of (3) is

$$
\mu_m(\mathbb{R}) = v \sum_{j=1}^{J} \pi_j, \qquad \text{and so} \qquad \bigl|\mu_m(\mathbb{R}) - v\bigr| \le 10^{-9}\, |v|, \tag{4}
$$

with equality to $v$ when the shares sum to one exactly. The number of anchors thus does not affect how much of a measure enters a model, and a word with two onsets contributes the same total as a word with one.

Since the shares are nonnegative, (3) is $v$ times a [convex combination](https://en.wikipedia.org/wiki/Convex_combination) of unit impulses, and any linear readout inherits the weights. Against a response kernel $h$, for instance, the mark contributes

$$
(h \ast \mu_m)(t) = v \sum_{j=1}^{J} \pi_j\, h(t - t_j) \tag{5}
$$

to the prediction at $t$, which is the form that [`convolution.encode`](../../../convolution/src/convolution/encode.qvr.md) computes from the output of `amplitudes`.

Availability is conserved in a second sense. Every event in (2) has the availability $a$ of its mark, and so an [evidence cut](../timecourse.qvr.md) keeps either all of the events allocated from a mark or none of them. A cut thus cannot admit part of a measure.

These statements follow from (1) and (2) in exact arithmetic. The tests below check them on single allocations, and the property in the section on laws checks the bound in (4) at 36 combinations of a value and two shares.

## Refusals

`place` returns a problem in place of a stream when (1) fails for some mark. It examines the marks in order and, for each mark, the anchors in order, and it returns the first problem that it meets. The table below gives the problem reported for each way in which (1) can fail for a mark with occurrence $o$.

| Condition | Problem |
|---|---|
| a matching anchor has a time that is not finite | `InvalidTime` |
| a matching anchor has a share that is not finite or lies outside $[0, 1]$ | `InvalidAllocation(o)` |
| no anchor matches the occurrence | `MissingAnchor(o)` |
| the matching shares differ from one by more than $10^{-9}$ in sum | `InvalidAllocation(o)` |

The first two conditions are checked as each anchor is read, and the last two once the anchors are exhausted. Both `MissingAnchor` and `InvalidAllocation` hold the occurrence, so that the caller knows whose time remains to be established. An anchor whose occurrence matches no mark is ignored, and two marks with the same occurrence are each allocated to all of that occurrence's anchors.

Once every mark has been allocated, `T.validate` can add one refusal, `TimeProblem(C.InvalidTime)` for a clock whose unit is not finite and positive.

A potential worry about (1) is that requiring the shares to sum to one is stricter than necessary, since `place` could divide each share by the sum. While normalizing would accept more inputs, it would also conceal the error that the constraint exists to catch. If one of two onsets for a word is lost, the remaining anchor has share one half, and normalization would move the whole measure to it without a report. Under (1), the loss is reported at the occurrence where it happened.

The tolerance in (1) is absolute and small. Shares computed as $1/J$ in floating point thus pass, though shares that were rounded to a few decimal places before being stored, such as three shares of $0.333$, do not.

```qvr
import clocks as C
import std.data as D
import std.math as Math
import timecourse as T

export record Anchor {occurrence : String, time : Real, share : Real}
export family Allocated[A : Type] : Type = {value : A, share : Real}

# Several anchors can share a mark. Their shares, rather than their number, determine its total mass.
export define place[A : Type, V : Type, C0 : Type](
    clock : C.Clock[C0](C.Metric), marks : D.List[T.Mark[A, V]], anchors : D.List[Anchor],
) : D.Result[T.Problem, T.Stream[T.Mark[Allocated[A], V], C0, T.Point]] !{} =
    let start : D.Result[T.Problem, D.List[T.Timed[T.Mark[Allocated[A], V]](T.Point)]] = D.Ok(D.Nil)
    let events <- D.fold_left[T.Mark[A, V], D.Result[T.Problem, D.List[T.Timed[T.Mark[Allocated[A], V]](T.Point)]]](allocate, start, marks)
    case events
        D.Err(problem) =>
            return D.Err(problem)
        D.Ok(reversed) =>
            let entries <- D.reverse[T.Timed[T.Mark[Allocated[A], V]](T.Point)](reversed)
            T.validate[T.Mark[Allocated[A], V], C0, T.Point](T.Stream(clock, T.Undeclared, entries))
where
    define allocate(state : D.Result[T.Problem, D.List[T.Timed[T.Mark[Allocated[A], V]](T.Point)]], mark : T.Mark[A, V]) : D.Result[T.Problem, D.List[T.Timed[T.Mark[Allocated[A], V]](T.Point)]] !{} =
        case state
            D.Err(_) =>
                return state
            D.Ok(reversed) =>
                let first : Share[A, V] = {mark = mark, status = D.Ok(false), mass = 0.0, reversed = reversed}
                let shared <- D.fold_left[Anchor, Share[A, V]](share_of, first, anchors)
                case shared.status
                    D.Err(problem) =>
                        return D.Err(problem)
                    D.Ok(false) =>
                        return D.Err(T.MissingAnchor(mark.occurrence))
                    D.Ok(true) =>
                        if abs(shared.mass - 1.0) > 1e-9 then
                            return D.Err(T.InvalidAllocation(mark.occurrence))
                        else
                            return D.Ok(shared.reversed)

# The anchors read so far for one mark: the first refusal or whether any matched, their total share, and the events in reverse order.
family Share[A : Type, V : Type] : Type = {mark : T.Mark[A, V], status : D.Result[T.Problem, Bool], mass : Real, reversed : D.List[T.Timed[T.Mark[Allocated[A], V]](T.Point)]}

define share_of[A : Type, V : Type](state : Share[A, V], anchor : Anchor) : Share[A, V] !{} =
    let mark = state.mark
    case state.status
        D.Err(_) =>
            return state
        D.Ok(_) =>
            if anchor.occurrence != mark.occurrence then
                return state
            else
                let valid_time <- C.finite(anchor.time)
                let valid_share <- C.finite(anchor.share)
                if not valid_time then
                    return {mark = mark, status = D.Err(T.InvalidTime), mass = state.mass, reversed = state.reversed}
                else
                    if not valid_share || anchor.share < 0.0 || anchor.share > 1.0 then
                        return {mark = mark, status = D.Err(T.InvalidAllocation(mark.occurrence)), mass = state.mass, reversed = state.reversed}
                    else
                        let payload = {occurrence = mark.occurrence, available = mark.available, value = {value = mark.value, share = anchor.share}}
                        let event = T.Event[T.Mark[Allocated[A], V]](anchor.time, payload)
                        return {mark = mark, status = D.Ok(true), mass = state.mass + anchor.share, reversed = D.Cons(event, state.reversed)}

export define amplitudes[V : Type, C0 : Type](source : T.Stream[T.Mark[Allocated[Real], V], C0, T.Point]) : T.Stream[T.Mark[Real, V], C0, T.Point] !{} =
    T.map_values[Allocated[Real], Real, V, C0, T.Point](apply_share, source)
where
    define apply_share(a : Allocated[Real]) : Real !{} =
        return a.share * a.value
```

## Tests

The first test checks (2) through (4) on one allocation. It divides a measure with value eight and availability three between two anchors with shares one quarter and three quarters. The resulting impulses lie at the two anchor times with amplitudes two and six, which sum to eight, and the second retains the availability of the mark. Both products are exact in binary floating point, and so the test compares them by equality.

```qvr
family Equipment : Type
    constructor Equipment : Equipment
family Evidence : Type
    constructor Evidence : Evidence

define example_clock() : C.Clock[Equipment](C.Metric) !{} =
    let run : C.Run = {session = "test", run = "1"}
    return C.MetricClock(Equipment, run, "equipment", 1.0)

define splits_mass() : Bool !{} =
    let clock <- example_clock()
    let marks : D.List[T.Mark[Real, Evidence]] = D.Cons({occurrence = "a", available = C.Tick[Evidence](3), value = 8.0}, D.Nil)
    let anchors : D.List[Anchor] = D.Cons({occurrence = "a", time = 1.0, share = 0.25}, D.Cons({occurrence = "a", time = 2.0, share = 0.75}, D.Nil))
    let aligned <- place[Real, Evidence, Equipment](clock, marks, anchors)
    case aligned
        D.Ok(series) =>
            let values <- amplitudes[Evidence, Equipment](series)
            case values
                T.Stream(_, _, D.Cons(T.Event(first, a), D.Cons(T.Event(second, b), D.Nil))) =>
                    let available <- C.tick_index[Evidence](b.available)
                    return first == 1.0 && second == 2.0 && a.value == 2.0 && b.value == 6.0 && available == 3
                _ =>
                    return false
        D.Err(_) =>
            return false

test "allocation preserves total event mass and the availability cut" [numbers=float64] =
    expect splits_mass()
```

The second test checks three of the refusals. A mark at the occurrence `b` has no anchor among anchors for `a`, and the problem holds `b`. Shares of one quarter and one half sum to three quarters, and a single share of one and a half lies outside the unit interval, and in both cases the problem holds `a`. The third test gives one anchor a time that is not finite, which is refused with `InvalidTime`, and another a share that is not a number, which is refused with `InvalidAllocation`.

```qvr
define refused(marks : D.List[T.Mark[Real, Evidence]], anchors : D.List[Anchor], expected : T.Problem) : Bool !{} =
    let clock <- example_clock()
    let aligned <- place[Real, Evidence, Equipment](clock, marks, anchors)
    case aligned
        D.Err(problem) =>
            T.Problem.eq(problem, expected)
        D.Ok(_) =>
            return false

define refusals() : Bool !{} =
    let at_a : D.List[T.Mark[Real, Evidence]] = D.Cons({occurrence = "a", available = C.Tick[Evidence](1), value = 8.0}, D.Nil)
    let at_b : D.List[T.Mark[Real, Evidence]] = D.Cons({occurrence = "b", available = C.Tick[Evidence](2), value = 8.0}, D.Nil)
    let whole : D.List[Anchor] = D.Cons({occurrence = "a", time = 1.0, share = 1.0}, D.Nil)
    let short : D.List[Anchor] = D.Cons({occurrence = "a", time = 1.0, share = 0.25}, D.Cons({occurrence = "a", time = 2.0, share = 0.5}, D.Nil))
    let excess : D.List[Anchor] = D.Cons({occurrence = "a", time = 1.0, share = 1.5}, D.Nil)
    let missing <- refused(at_b, whole, T.MissingAnchor("b"))
    let partial <- refused(at_a, short, T.InvalidAllocation("a"))
    let outside <- refused(at_a, excess, T.InvalidAllocation("a"))
    return missing && partial && outside

test "allocation names the occurrence with a missing anchor or shares that do not sum to one" [numbers=float64] =
    expect refusals()

define nonfinite_refusals() : Bool !{} =
    let infinite <- Math.inf()
    let undefined <- Math.nan()
    let at_a : D.List[T.Mark[Real, Evidence]] = D.Cons({occurrence = "a", available = C.Tick[Evidence](1), value = 8.0}, D.Nil)
    let unbounded : D.List[Anchor] = D.Cons({occurrence = "a", time = infinite, share = 1.0}, D.Nil)
    let unshared : D.List[Anchor] = D.Cons({occurrence = "a", time = 1.0, share = undefined}, D.Nil)
    let time <- refused(at_a, unbounded, T.InvalidTime)
    let share <- refused(at_a, unshared, T.InvalidAllocation("a"))
    return time && share

test "allocation refuses an anchor whose time or share is not finite" [numbers=float64] =
    expect nonfinite_refusals()
```

[`timecourse.layers`](layers.qvr.md) derives anchors with equal shares from a checked token correspondence, and [`timecourse.conversion`](conversion.qvr.md) converts the resulting stream to another clock of the same run.

## Laws

The property below checks the conservation of mass, the bound in (4), at every combination of the listed values and shares. One mark is placed through three anchors whose shares are `first`, `second`, and the remainder $1 - \text{first} - \text{second}$, so that the shares sum to one by construction. `conserves` then requires the amplitudes of the three impulses, summed with `total_mass`, to equal the value of the mark to within $10^{-9}$ relative to it.

The property runs at four values and three settings of each of the first two shares (36 assignments). The cases include a zero share, which places an impulse of amplitude zero, and values of both signs and of different magnitudes.

```qvr
define total_mass(entries : D.List[T.Timed[T.Mark[Real, Evidence]](T.Point)]) : Real !{} =
    D.fold_left[T.Timed[T.Mark[Real, Evidence]](T.Point), Real](add_mass, 0.0, entries)
where
    define add_mass(total : Real, entry : T.Timed[T.Mark[Real, Evidence]](T.Point)) : Real !{} =
        case entry
            T.Event(_, mark) =>
                return total + mark.value

define conserves(value : Real, first : Real, second : Real) : Bool !{} =
    let clock <- example_clock()
    let marks : D.List[T.Mark[Real, Evidence]] = D.Cons({occurrence = "a", available = C.Tick[Evidence](2), value = value}, D.Nil)
    let third = 1.0 - first - second
    let anchors : D.List[Anchor] = D.Cons({occurrence = "a", time = 1.0, share = first}, D.Cons({occurrence = "a", time = 2.0, share = second}, D.Cons({occurrence = "a", time = 4.0, share = third}, D.Nil)))
    let aligned <- place[Real, Evidence, Equipment](clock, marks, anchors)
    case aligned
        D.Ok(series) =>
            let values <- amplitudes[Evidence, Equipment](series)
            let entries <- T.entries_of[T.Mark[Real, Evidence], Equipment, T.Point](values)
            let mass <- total_mass(entries)
            return abs(mass - value) <= 1e-9 * abs(value)
        D.Err(_) =>
            return false

property "an allocation conserves the mass of its measure" [numbers=float64] forall (value : Real in [-8, 1/3, 5, 1000], first : Real in [0, 1/4, 1/2], second : Real in [0, 1/8, 1/2]) =
    expect conserves(value, first, second)
```
