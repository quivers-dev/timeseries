---
title: "Independent latency races"
description: "Joint scores of the winning response and its time, or of a deadline, for a race of independent clocks."
---

When each possible response has its own clock, a choice and its latency have a joint likelihood. In a race model, the first clock to finish determines both the response and its latency, so the model gives a joint law of choice and time. This module scores that law for independent clocks with any latency laws.

Let clock $j$ have density $f_j$ and survival function $S_j(t) = P(T_j > t)$. If clock $i$ finishes first at time $t$, then every other clock is still running at $t$, and the joint density is

$$p(i, t) = f_i(t) \prod_{j \neq i} S_j(t).$$

If no clock has finished by a deadline $d$, the probability is $\prod_j S_j(d)$. Integrating $p(i, t)$ over $t \leq d$, summing over $i$, and adding this probability gives one, a property of the formulas that the test below does not check. The formulas assume that the $T_j$ are continuous, so that ties have probability zero.

`Finish(i, t)` records the winning clock, counted from zero, and its time, and `Deadline(d)` records that no clock had finished by $d$. The laws of a race need not belong to one family. An accumulator can race against an exponential clock that represents lapses of attention, for instance.

Since the laws may differ in family, `score` takes them as a list of distributions and not as a vector of parameters, and so it does not validate their parameters. It folds over this list once, carrying the position of the current clock and the running log score. A clock adds its log density if it is the winner and its log survival otherwise. A race with no clocks is reported as `NoAlternatives`, before the observation is examined. A winner beyond the last clock, a negative winner, or a time that is not positive and finite is an `InvalidObservation`.

```qvr
import chronometry as C
import observation as O
import std.data as D
import std.math as M

export family Record : Type
    constructor Finish : Int * Real -> Record
    constructor Deadline : Real -> Record

record Race {position : Int, total : Real}

# winner is the position of the winning clock, or -1 when the deadline passed.
define score_clocks(laws : D.List[Sampleable[Real]], time : Real, winner : Int) : Race !{} =
    let start : Race = {position = 0, total = 0.0}
    D.fold_left[Sampleable[Real], Race](add_clock, start, laws)
where
    define add_clock(race : Race, law : Sampleable[Real]) : Race !{} =
        if race.position == winner then
            let density = log_prob(law, time)
            return {position = race.position + 1, total = race.total + weight_value(density)}
        else
            let upper <- M.inf()
            let survival = log_mass(Restrict(base=law, low=time, high=upper))
            return {position = race.position + 1, total = race.total + weight_value(survival)}

export define score(
    laws : D.List[Sampleable[Real]], observation : Record,
) : D.Result[O.Problem, Real] !{} =
    case laws
        D.Nil =>
            return D.Err(O.NoAlternatives)
        D.Cons(_, _) =>
            case observation
                Deadline(time) =>
                    let valid <- C.positive(time)
                    if valid then
                        let race <- score_clocks(laws, time, -1)
                        return D.Ok(race.total)
                    else
                        return D.Err(O.InvalidObservation)
                Finish(index, time) =>
                    let valid <- C.positive(time)
                    if valid && index >= 0 then
                        let race <- score_clocks(laws, time, index)
                        if index < race.position then
                            return D.Ok(race.total)
                        else
                            return D.Err(O.InvalidObservation)
                    else
                        return D.Err(O.InvalidObservation)
```

## Example

For exponential clocks with rates $2$ and $3$, the joint density is $2 e^{-5t}$ when the first wins and $3 e^{-5t}$ when the second does, and a deadline at $t$ has probability $e^{-5t}$. The winner is thus independent of the time, a special property of exponential races. The test below checks the three log scores at $t = 0.7$ to within $10^{-12}$ and that a third clock, which the race does not have, is an invalid winner.

```qvr
define exponential_scores() : Bool !{} =
    let laws : D.List[Sampleable[Real]] = D.Cons(Exponential(rate=2.0), D.Cons(Exponential(rate=3.0), D.Nil))
    let first <- score(laws, Finish(0, 0.7))
    let second <- score(laws, Finish(1, 0.7))
    let censor <- score(laws, Deadline(0.7))
    let absent <- score(laws, Finish(2, 0.7))
    case (first, second, censor, absent)
        (D.Ok(a), D.Ok(b), D.Ok(c), D.Err(O.InvalidObservation)) =>
            return abs(a - (log(2.0) - 3.5)) < 1e-12 && abs(b - (log(3.0) - 3.5)) < 1e-12 && abs(c + 3.5) < 1e-12
        _ =>
            return false

test "the joint finish and deadline scores retain every clock's contribution" [numbers=float64] =
    expect exponential_scores()
```

The second test checks the refusals and a race between two families. A race with no clocks is refused with `NoAlternatives`, and a negative winner, a finish at time zero and an infinite deadline are each refused with `InvalidObservation`. An exponential clock of rate 2 then races a Weibull clock of shape 2 and scale 1 at $t = 0.7$, and the test compares the log score of each winner with its closed form.

```qvr
define refusals_and_mixed_race() : Bool !{} =
    let infinity <- M.inf()
    let none : D.List[Sampleable[Real]] = D.Nil
    let laws : D.List[Sampleable[Real]] = D.Cons(Exponential(rate=2.0), D.Cons(Weibull(concentration=2.0, scale=1.0), D.Nil))
    let empty <- score(none, Finish(0, -1.0))
    let negative <- score(laws, Finish(-1, 0.7))
    let zero <- score(laws, Finish(0, 0.0))
    let unbounded <- score(laws, Deadline(infinity))
    let weibull_wins <- score(laws, Finish(1, 0.7))
    let exponential_wins <- score(laws, Finish(0, 0.7))
    case (empty, negative, zero, unbounded, weibull_wins, exponential_wins)
        (D.Err(O.NoAlternatives), D.Err(O.InvalidObservation), D.Err(O.InvalidObservation), D.Err(O.InvalidObservation), D.Ok(a), D.Ok(b)) =>
            return abs(a - (log(2.0 * 0.7) - 0.49 - 1.4)) < 1e-12 && abs(b - (log(2.0) - 1.4 - 0.49)) < 1e-12
        _ =>
            return false

test "an empty race and an invalid record are refused, and laws of two families race" [numbers=float64] =
    expect refusals_and_mixed_race()
```
