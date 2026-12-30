---
title: "Independent latency races"
description: "Joint scores of the winning response and its time, or of a deadline, for a race of independent clocks."
---

When each possible response has its own clock, a choice and its latency have a joint likelihood. In a race model, the first clock to finish determines both the response and its latency, so the model gives a joint law of choice and time. This module scores that law for independent clocks with any latency laws.

Let clock $j$ have density $f_j$ and survival function $S_j(t) = P(T_j > t)$. If clock $i$ finishes first at time $t$, then every other clock is still running at $t$, and the joint density is

$$p(i, t) = f_i(t) \prod_{j \neq i} S_j(t).$$

If no clock has finished by a deadline $d$, the probability is $\prod_j S_j(d)$. Integrating $p(i, t)$ over $t \leq d$, summing over $i$, and adding this probability gives one, a property of the formulas that no test in this module checks. The formulas assume that the $T_j$ are continuous, so that ties have probability zero.

`Finish(i, t)` records the winning clock, counted from zero, and its time, and `Deadline(d)` records that no clock had finished by $d$. The laws of a race need not belong to one family. An accumulator can race against an exponential clock that represents lapses of attention, for instance.

Since the laws may differ in family, `score` takes them as a list of distributions, and so it does not validate their parameters. A race with no clocks is reported as `NoAlternatives`, before the observation is examined. A winner beyond the last clock, a negative winner, or a time that is not positive and finite is an `InvalidObservation`.

The program `clock`, of type `Trial -> Real 1`, observes the recorded time under the law of one clock. The observation is exact for the winner and right-censored for every other clock, so that the winner contributes $\log f_i(t)$ to the weight and each other clock contributes $\log S_j(t)$. The program `clocks`, of the same type, runs `clock` at every law of the list through the private `each`, a left fold whose state is the position of the current clock.

`score` returns the weight of `clocks`, which the private `clocks_run` reads by handling the score effect. For a deadline it passes a winner of $-1$, which is the position of no clock, and so every clock is then right-censored.

The functor `Race` states the race of several clocks that share one latency law and one parameter value. Its program `race[Clock]`, of type `Clock -> Real 1`, is a plate over the clocks, which observes a vector of times under the law with a vector of censoring codes, and its `run` returns the times with the weight of the plate. Neither `race` nor `run` checks the parameters, the times or the codes, and the section on [identical clocks](#a-race-of-identical-clocks-as-a-plate) compares this plate with `score`.

The functor `Races` states the race of clocks that share a latency law but have their own parameter values. It takes any `LatencyLaw`, and its `race` calls `law` on each record of a vector of parameters before it observes the plate. Its `race` and `run` otherwise have the types of those of `Race`, and they check nothing either. `PlatedRaces`, which the next section defines, is for a family that can construct the laws of all the clocks at once.

```qvr
import chronometry as C
import observation as O
import std.data as D
import std.math as M
import std.weights as weights
import chronometry.laws as L

export family Record : Type
    constructor Finish : Int, Real -> Record
    constructor Deadline : Real -> Record

instance score : Score

object Trial : FinSet 1

# One clock observed at the recorded time: code 0 marks the winner, whose time
# is exact, and 1 a clock still running, whose time is right-censored.
program clock(law : Sampleable[Real], time : Real, code : Int) : Trial -> Real 1
    observe time <- law [cens=code]
    return time

export clock

# The fold of std.data over the clocks; the step runs `clock` at the position
# it carries and returns the next position.
define each(laws : D.List[Sampleable[Real]], time : Real, winner : Int) : Int !{score} =
    D.fold_left[Sampleable[Real], Int](advance, 0, laws)
where
    define advance(position : Int, law : Sampleable[Real]) : Int !{score} =
        let observed <- clock(law, time, select(position == winner, 0, 1))
        return position + 1

# winner is the position of the winning clock, or -1 when the deadline passed.
program clocks(laws : D.List[Sampleable[Real]], time : Real, winner : Int) : Trial -> Real 1
    let count <- each(laws, time, winner)
    return time

export clocks

define clocks_run(laws : D.List[Sampleable[Real]], time : Real, winner : Int) : Real * LogWeight !{} =
    handle score with weights.weigh in
        clocks(laws, time, winner)

# Clocks of one law: code 0 marks the winner and 1 a clock still running at the
# recorded time.
export module Race(Law : C.LatencyLaw)
    program race[Clock : Nat](p : Law.Params, time : Real[Fin Clock], code : Int[Fin Clock]) : Clock -> Real 1
        let law <- Law.law(p)
        observe time : Clock <- law [cens=code]
        return time
    export race
    export define run[Clock : Nat](p : Law.Params, time : Real[Fin Clock], code : Int[Fin Clock]) : Real[Fin Clock] * LogWeight !{} =
        handle score with weights.weigh in
            race[Clock](p, time, code)

# Clocks of one law, each with its own parameter value: the law of clock i is
# Law.law(p[i]). Code 0 marks the winner and 1 a clock still running at the
# recorded time.
export module Races(Law : C.LatencyLaw)
    program race[Clock : Nat](p : Law.Params[Fin Clock], time : Real[Fin Clock], code : Int[Fin Clock]) : Clock -> Real 1
        let law <- traverse(p, q -> Law.law(q))
        observe time : Clock <- law [cens=code]
        return time
    export race
    export define run[Clock : Nat](p : Law.Params[Fin Clock], time : Real[Fin Clock], code : Int[Fin Clock]) : Real[Fin Clock] * LogWeight !{} =
        handle score with weights.weigh in
            race[Clock](p, time, code)
```

## A law for each clock

The signature `PlatedLatency` has a type `Params` of parameters and one operation. Given $n$ parameter records, `plate` returns one distribution on the real line for each clock. Its result type is `(Sampleable[Real])[Fin n]`, an array of $n$ laws on the real line, and not a single law on vectors of $n$ reals, since the race observes the time of each clock under that clock's own censoring code. The signature has no `valid`, and `plate` checks nothing.

The functor `PlatedRaces` takes a `PlatedLatency`, and its `race` and `run` have the types of those of `Races`. The same `Clock` indexes the parameters, the laws that `plate` returns, the times and the codes.

`GammaPlate` and `WeibullPlate` implement the signature with the parameter records of the [corresponding scalar laws](laws.qvr.md). `GammaPlate`, for instance, collects the shapes in one vector and the rates in another and passes both vectors to `Gamma`. A client can thus change how the laws are constructed, from `Races` to `PlatedRaces`, while the parameter records, the times and the codes stay as they are.

```qvr
signature PlatedLatency
    family Params : Type
    define plate[n : Nat](p : Params[Fin n]) : (Sampleable[Real])[Fin n] !{}

export PlatedLatency

module GammaPlate : PlatedLatency
    export family Params : Type = L.GammaLaw.Params
    export define plate[n : Nat](p : Params[Fin n]) : (Sampleable[Real])[Fin n] !{} =
        let shape = for i : Fin n. p[i].shape
        let rate = for i : Fin n. p[i].rate
        return Gamma(concentration=shape, rate=rate)

module WeibullPlate : PlatedLatency
    export family Params : Type = L.WeibullLaw.Params
    export define plate[n : Nat](p : Params[Fin n]) : (Sampleable[Real])[Fin n] !{} =
        let shape = for i : Fin n. p[i].shape
        let scale = for i : Fin n. p[i].scale
        return Weibull(concentration=shape, scale=scale)

export GammaPlate
export WeibullPlate

export module PlatedRaces(Law : PlatedLatency)
    program race[Clock : Nat](p : Law.Params[Fin Clock], time : Real[Fin Clock], code : Int[Fin Clock]) : Clock -> Real 1
        observe time : Clock <- Law.plate[Clock](p) [cens=code]
        return time
    export race
    export define run[Clock : Nat](p : Law.Params[Fin Clock], time : Real[Fin Clock], code : Int[Fin Clock]) : Real[Fin Clock] * LogWeight !{} =
        handle score with weights.weigh in
            race[Clock](p, time, code)
```

## A race of different families

When the clocks may differ in family, `score` takes their laws as a list. It checks the list and the record in the order that the opening section gives, and for a valid record it returns the weight of `clocks` inside `Ok`.

```qvr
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
                        let run <- clocks_run(laws, time, -1)
                        return D.Ok(weight_value(run[1]))
                    else
                        return D.Err(O.InvalidObservation)
                Finish(index, time) =>
                    let valid <- C.positive(time)
                    if valid && index >= 0 then
                        let count <- D.length(laws)
                        if index < count then
                            let run <- clocks_run(laws, time, index)
                            return D.Ok(weight_value(run[1]))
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

## A race of identical clocks as a plate

When every clock has the same law, the fold over a list and the plate of `Race` should give a record the same score. The property below checks this agreement for three gamma clocks with shape 2 and rate 3 and for three Weibull clocks with shape $1.5$ and scale $0.8$. At three times and four outcomes, a deadline and a win by each clock (12 assignments), the weight of `run` with code 0 for the winner and 1 for the others must equal the result of `score` on a list of three copies of the law, to within $10^{-12}$ relative to one plus its magnitude.

```qvr
module GammaRace = Race(L.GammaLaw)
module WeibullRace = Race(L.WeibullLaw)

define record_of(t : Real, winner : Int) : Record !{} =
    if winner < 0 then
        return Deadline(t)
    else
        return Finish(winner, t)

define plate_agrees(t : Real, winner : Int) : Bool !{} =
    let codes = [select(winner == 0, 0, 1), select(winner == 1, 0, 1), select(winner == 2, 0, 1)]
    let times = [t, t, t]
    let gamma_p : L.GammaLaw.Params = {shape = 2.0, rate = 3.0}
    let weibull_p : L.WeibullLaw.Params = {shape = 1.5, scale = 0.8}
    let gamma <- GammaRace.run[3](gamma_p, times, codes)
    let weibull <- WeibullRace.run[3](weibull_p, times, codes)
    let gamma_law <- L.GammaLaw.law(gamma_p)
    let weibull_law <- L.WeibullLaw.law(weibull_p)
    let gammas : D.List[Sampleable[Real]] = D.Cons(gamma_law, D.Cons(gamma_law, D.Cons(gamma_law, D.Nil)))
    let weibulls : D.List[Sampleable[Real]] = D.Cons(weibull_law, D.Cons(weibull_law, D.Cons(weibull_law, D.Nil)))
    let record <- record_of(t, winner)
    let listed_gamma <- score(gammas, record)
    let listed_weibull <- score(weibulls, record)
    case (listed_gamma, listed_weibull)
        (D.Ok(a), D.Ok(b)) =>
            let plated_a = weight_value(gamma[1])
            let plated_b = weight_value(weibull[1])
            return abs(plated_a - a) <= 1e-12 * (1.0 + abs(a)) && abs(plated_b - b) <= 1e-12 * (1.0 + abs(b))
        _ =>
            return false

property "a race of identical clocks is the plate of its censored clocks" [numbers=float64] forall (t : Real in [1/4, 7/10, 2], winner : Int in [-1, 0, 1, 2]) =
    expect plate_agrees(t, winner)
```

## A race with separate parameters

The first property below compares `Races` and `PlatedRaces` with `score` at the same three times and four outcomes (12 assignments), for three gamma clocks and three Weibull clocks whose parameters now differ within each family. The weight of each `run` must equal the result of `score` on the list of the three laws, to within $10^{-12}$ relative to one plus its magnitude.

The second property repeats one gamma parameter record three times and checks, at the same assignments, that `Races` and `PlatedRaces` then agree with `Race`. The time of its second clock is twice that of the others, so that the agreement is also checked where the clocks do not share a time.

The last test checks a race of 400 exponential clocks, stated as gamma laws of shape 1 with rates $1 + i/100$, against its closed form at the time $0.3$. When the clock at position 7 wins, the weight must be $\log 1.07$ less $0.3$ times the sum of the rates, and when every clock is still running at the deadline, it must be $-0.3$ times that sum. The test checks both `Races` and `PlatedRaces` at both records, to the same tolerance.

```qvr
module GammaRaces = Races(L.GammaLaw)
module WeibullRaces = Races(L.WeibullLaw)
module BatchedGamma = PlatedRaces(GammaPlate)
module BatchedWeibull = PlatedRaces(WeibullPlate)

define agrees_with(actual : LogWeight, reference : Real) : Bool !{} =
    return abs(weight_value(actual) - reference) <= 1e-12 * (1.0 + abs(reference))

define distinct_agree(t : Real, winner : Int) : Bool !{} =
    let codes = [select(winner == 0, 0, 1), select(winner == 1, 0, 1), select(winner == 2, 0, 1)]
    let times = [t, t, t]
    let gamma_p : L.GammaLaw.Params[Fin 3] = [{shape = 2.0, rate = 3.0}, {shape = 1.0, rate = 0.5}, {shape = 4.5, rate = 6.0}]
    let weibull_p : L.WeibullLaw.Params[Fin 3] = [{shape = 1.5, scale = 0.8}, {shape = 0.7, scale = 2.0}, {shape = 3.0, scale = 1.1}]
    let gamma <- GammaRaces.run[3](gamma_p, times, codes)
    let weibull <- WeibullRaces.run[3](weibull_p, times, codes)
    let batched_gamma <- BatchedGamma.run[3](gamma_p, times, codes)
    let batched_weibull <- BatchedWeibull.run[3](weibull_p, times, codes)
    let gamma_laws <- traverse(gamma_p, q -> L.GammaLaw.law(q))
    let weibull_laws <- traverse(weibull_p, q -> L.WeibullLaw.law(q))
    let gammas : D.List[Sampleable[Real]] = D.Cons(gamma_laws[0], D.Cons(gamma_laws[1], D.Cons(gamma_laws[2], D.Nil)))
    let weibulls : D.List[Sampleable[Real]] = D.Cons(weibull_laws[0], D.Cons(weibull_laws[1], D.Cons(weibull_laws[2], D.Nil)))
    let record <- record_of(t, winner)
    let listed_gamma <- score(gammas, record)
    let listed_weibull <- score(weibulls, record)
    case (listed_gamma, listed_weibull)
        (D.Ok(a), D.Ok(b)) =>
            let gamma_ok <- agrees_with(gamma[1], a)
            let weibull_ok <- agrees_with(weibull[1], b)
            let batched_gamma_ok <- agrees_with(batched_gamma[1], a)
            let batched_weibull_ok <- agrees_with(batched_weibull[1], b)
            return gamma_ok && weibull_ok && batched_gamma_ok && batched_weibull_ok
        _ =>
            return false

property "a race of clocks with their own parameters is the plate of its censored clocks" [numbers=float64] forall (t : Real in [1/4, 7/10, 2], winner : Int in [-1, 0, 1, 2]) =
    expect distinct_agree(t, winner)

define constant_agrees(t : Real, winner : Int) : Bool !{} =
    let codes = [select(winner == 0, 0, 1), select(winner == 1, 0, 1), select(winner == 2, 0, 1)]
    let times = [t, 2.0 * t, t]
    let gamma_p : L.GammaLaw.Params = {shape = 2.0, rate = 3.0}
    let shared <- GammaRace.run[3](gamma_p, times, codes)
    let records = [gamma_p, gamma_p, gamma_p]
    let each <- GammaRaces.run[3](records, times, codes)
    let batched <- BatchedGamma.run[3](records, times, codes)
    let each_ok <- agrees_with(each[1], weight_value(shared[1]))
    let batched_ok <- agrees_with(batched[1], weight_value(shared[1]))
    return each_ok && batched_ok

property "a race of clocks with one parameter value is the race of one law" [numbers=float64] forall (t : Real in [1/4, 7/10, 2], winner : Int in [-1, 0, 1, 2]) =
    expect constant_agrees(t, winner)

# 400 exponential clocks, gamma laws of shape 1 with rates 1 + i/100: clock 7
# winning at 0.3 scores log(1.07) - 0.3 times the sum of the rates, and a
# deadline at 0.3 scores -0.3 times that sum.
define many_clocks() : Bool !{} =
    let p : L.GammaLaw.Params[Fin 400] = for i : Fin 400. {shape = 1.0, rate = 1.0 + real(int(i)) / 100.0}
    let time = for i : Fin 400. 0.3
    let won = for i : Fin 400. select(int(i) == 7, 0, 1)
    let running = for i : Fin 400. 1
    let finish <- GammaRaces.run[400](p, time, won)
    let deadline <- GammaRaces.run[400](p, time, running)
    let batched_finish <- BatchedGamma.run[400](p, time, won)
    let batched_deadline <- BatchedGamma.run[400](p, time, running)
    let total = sum(for i : Fin 400. 1.0 + real(int(i)) / 100.0)
    let expected_finish = log(1.07) - 0.3 * total
    let expected_deadline = 0.0 - 0.3 * total
    let finish_ok <- agrees_with(finish[1], expected_finish)
    let deadline_ok <- agrees_with(deadline[1], expected_deadline)
    let batched_finish_ok <- agrees_with(batched_finish[1], expected_finish)
    let batched_deadline_ok <- agrees_with(batched_deadline[1], expected_deadline)
    return finish_ok && deadline_ok && batched_finish_ok && batched_deadline_ok

test "400 exponential clocks with their own rates score a win and a deadline" [numbers=float64] =
    expect many_clocks()
```
