---
title: "Model frequencies"
description: "Scores per-participant model evidences when each participant follows one of several models with unknown population frequencies."
---

Models are often compared by adding each one's log evidence over participants, which assumes that a single model describes everyone. This module allows participants to differ. Each is described by one of several models, and the quantity of interest is how common each model is in the population.

Let $\ell_{sm} = \log p(y_s \mid m)$ be the log evidence of model $m$ for participant $s$, and let $r_m$ be the frequency of the model in the population. Since the participant's model is unknown, the likelihood sums over the possibilities, and participants are independent given $r$:

$$\log p(y \mid r) = \sum_s \log \sum_m r_m\, e^{\ell_{sm}}.$$

`marginal` gives the term for one participant, and `score` the total. With a prior on $r$, the score defines a posterior distribution over the frequencies. If $r$ puts all its mass on one model, then the score is the sum of that model's log evidences.

The argument `log_frequency` gives the logarithms of the frequencies up to a constant, since the functions normalize them. A value of $-\infty$ excludes a model, and it is an error to exclude all of them. Row $s$ of `log_evidence` holds the log evidences of participant $s$, one column per model. `marginal` is the `mixture` of [`observation`](https://github.com/quivers-dev/timeseries/blob/main/packages/observation/src/observation.qvr.md) with the frequencies as weights, and it returns its errors. `score` folds `marginal` over the rows. It stops at the first participant whose term is a problem and returns that problem, so the problem reported is the one that the earliest participant raises. With no participants, the score is zero if the frequencies are valid, and otherwise the problem that they raise.

```qvr
import std.data as D
import std.math as Math
import observation as O

export define marginal[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Models],
) : D.Result[O.Problem, Real] !{} =
    O.mixture[Models](log_frequency, log_evidence)

define add_participant[Models : Nat](
    log_frequency : Real[Fin Models], total : D.Result[O.Problem, Real], log_evidence : Real[Fin Models],
) : D.Result[O.Problem, Real] !{} =
    case total
        D.Err(problem) =>
            return D.Err(problem)
        D.Ok(running) =>
            let term <- O.mixture(log_frequency, log_evidence)
            case term
                D.Err(problem) =>
                    return D.Err(problem)
                D.Ok(value) =>
                    return D.Ok(running + value)

export define score[Participants : Nat, Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Participants, Fin Models],
) : D.Result[O.Problem, Real] !{} =
    if length(log_evidence) == 0 then
        let empty = for m : Fin Models. 0.0
        O.mixture[Models](log_frequency, empty)
    else
        let start : D.Result[O.Problem, Real] = D.Ok(0.0)
        let total <- fold(log_evidence, start, running -> evidence -> add_participant(log_frequency, running, evidence))
        return total
```

## Examples

With a single model, the score is that model's log evidence whatever finite value `log_frequency` has. With frequencies $3/4$ and $1/4$, a participant with evidences $(0.8, 0.2)$ has likelihood $0.65$ and one with $(0.1, 0.7)$ has $0.25$, so the score is $\log(0.65 \times 0.25)$. With no participants, the score is zero, provided that some model has positive frequency.

```qvr
define single_model() : Bool !{} =
    let likelihood <- marginal[1]([log(2.0)], [log(0.25)])
    case likelihood
        D.Ok(value) =>
            return abs(exp(value) - 0.25) < 1e-12
        D.Err(_) =>
            return false

test "one model reduces to its evidence" [numbers=float64] =
    expect single_model()

define independent_models() : Bool !{} =
    let likelihood <- score[2, 2]([log(3.0), 0.0], [[log(0.8), log(0.2)], [log(0.1), log(0.7)]])
    case likelihood
        D.Ok(value) =>
            return abs(exp(value) - 0.65 * 0.25) < 1e-12
        D.Err(_) =>
            return false

test "model identities vary independently across participants" [numbers=float64] =
    expect independent_models()

define empty_controls() : Bool !{} =
    let infinity <- Math.inf()
    let nobody = for s : Fin 0. for m : Fin 1. 0.0
    let identity <- score[0, 1]([0.0], nobody)
    let invalid <- score[0, 1]([-infinity], nobody)
    case (identity, invalid)
        (D.Ok(value), D.Err(O.NoAlternatives)) =>
            return value == 0.0
        _ =>
            return false

test "the empty cohort has unit likelihood only with a valid model population" [numbers=float64] =
    expect empty_controls()
```

The first participant to raise a problem determines it. Below, the first participant's evidence is not a number and the second participant's frequencies would exclude every model, so the problem is the invalid parameter. A common shift of the log frequencies cancels in the normalization.

```qvr
define first_problem() : Bool !{} =
    let undefined <- Math.nan()
    let infinity <- Math.inf()
    let invalid_first <- score[2, 2]([0.0, 0.0], [[undefined, 0.0], [log(0.5), log(0.5)]])
    let excluded <- score[2, 2]([-infinity, -infinity], [[log(0.5), log(0.5)], [undefined, 0.0]])
    case (invalid_first, excluded)
        (D.Err(O.InvalidParameters), D.Err(O.NoAlternatives)) =>
            return true
        _ =>
            return false

test "the earliest participant's problem is reported" [numbers=float64] =
    expect first_problem()

define shift_gap(shift : Real) : Real !{} =
    let evidence = [[log(0.8), log(0.2)], [log(0.1), log(0.7)]]
    let base <- score[2, 2]([log(3.0), 0.0], evidence)
    let moved <- score[2, 2]([log(3.0) + shift, shift], evidence)
    case (base, moved)
        (D.Ok(a), D.Ok(b)) =>
            return abs(a - b)
        _ =>
            return 1.0

property "a common shift of the log frequencies cancels" [numbers=float64] forall (shift : Real in [-700, -3, 0, 1/2, 700]) =
    expect shift_gap(shift) < 1e-12
```
