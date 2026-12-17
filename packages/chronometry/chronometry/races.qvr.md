---
title: "Independent latency races"
description: "Joint scores of the winning response and its time, or of a deadline, for a race of independent clocks."
---

In a race model, each possible response has its own clock, and the first clock
to finish determines both the response and its latency. The model thus gives a
joint law of choice and time. This module scores it for independent clocks with
any latency laws.

Let clock $j$ have density $f_j$ and survival function $S_j(t) = P(T_j > t)$.
If clock $i$ finishes first at time $t$, then every other clock is still running
at $t$, and the joint density is

$$p(i, t) = f_i(t) \prod_{j \neq i} S_j(t).$$

If no clock has finished by a deadline $d$, the probability is
$\prod_j S_j(d)$. Integrating $p(i, t)$ over $t \leq d$, summing over $i$, and
adding this probability gives one. The formulas assume that the $T_j$ are
continuous, so that ties have probability zero.

`Finish(i, t)` records the winning clock, counted from zero, and its time, and
`Deadline(d)` records that no clock had finished. The laws of a race need not
belong to one family. An accumulator can race against an exponential clock
that represents lapses of attention, for instance.

```qvr
import chronometry as C
import observation as O
import std.data as D
import std.math as M

export family Record : Type
    constructor Finish : Int * Real -> Record
    constructor Deadline : Real -> Record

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
                        let upper <- M.inf()
                        score_clocks(laws, time, upper, D.None, 0.0)
                    else
                        return D.Err(O.InvalidObservation)
                Finish(index, time) =>
                    let valid <- C.positive(time)
                    if valid && index >= 0 then
                        let upper <- M.inf()
                        score_clocks(laws, time, upper, D.Some(index), 0.0)
                    else
                        return D.Err(O.InvalidObservation)

define score_clocks(
    laws : D.List[Sampleable[Real]], time : Real, upper : Real,
    winner : D.Option[Int], total : Real,
) : D.Result[O.Problem, Real] !{} =
    case (laws, winner)
        (D.Nil, D.None) =>
            return D.Ok(total)
        (D.Nil, D.Some(_)) =>
            return D.Err(O.InvalidObservation)
        (D.Cons(law, rest), D.None) =>
            let survival = log_mass(Restrict(base=law, low=time, high=upper))
            score_clocks(rest, time, upper, D.None, total + weight_value(survival))
        (D.Cons(law, rest), D.Some(index)) =>
            if index == 0 then
                let density = log_prob(law, time)
                score_clocks(rest, time, upper, D.None, total + weight_value(density))
            else
                let survival = log_mass(Restrict(base=law, low=time, high=upper))
                score_clocks(rest, time, upper, D.Some(index - 1), total + weight_value(survival))
```

## Example

For exponential clocks with rates $2$ and $3$, the joint density is
$2 e^{-5t}$ when the first wins and $3 e^{-5t}$ when the second does, and a
deadline at $t$ has probability $e^{-5t}$. The winner is thus independent of the
time, a special property of exponential races.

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
