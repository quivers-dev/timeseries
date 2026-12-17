---
title: "Model frequencies"
description: "Scores per-participant model evidences when each participant follows one of several models with unknown population frequencies."
---

Models are often compared by adding each one's log evidence over participants, which assumes that a single model describes everyone. This module allows participants to differ. Each is described by one of several models, and the quantity of interest is how common each model is in the population.

Let $\ell_{sm} = \log p(y_s \mid m)$ be the log evidence of model $m$ for participant $s$, and let $r_m$ be the frequency of the model in the population. Since the participant's model is unknown, the likelihood sums over the possibilities, and participants are independent given $r$:

$$\log p(y \mid r) = \sum_s \log \sum_m r_m\, e^{\ell_{sm}}.$$

`marginal` gives the term for one participant, and `score` the total. With a prior on $r$, the score defines a posterior distribution over the frequencies. If $r$ puts all its mass on one model, then the score is the sum of that model's log evidences.

The argument `log_frequency` gives the logarithms of the frequencies up to a constant, since the functions normalize them. A value of $-\infty$ excludes a model, and it is an error to exclude all of them. The functions use `mixture` from [`observation`](https://github.com/quivers-dev/timeseries/blob/main/packages/observation/observation.qvr.md) and return its errors.

```qvr
import std.data as D
import std.math as Math
import observation as O

define alternatives[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Models], index : Int,
) : D.List[O.Alternative] !{} =
    if index >= length(log_frequency) then
        return D.Nil
    else
        let rest <- alternatives[Models](log_frequency, log_evidence, index + 1)
        return D.Cons({log_weight = log_frequency[index], log_likelihood = log_evidence[index]}, rest)

export define marginal[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Models],
) : D.Result[O.Problem, Real] !{} =
    let terms <- alternatives[Models](log_frequency, log_evidence, 0)
    O.mixture(terms)

export define score[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : D.List[Real[Fin Models]],
) : D.Result[O.Problem, Real] !{} =
    case log_evidence
        D.Nil =>
            let empty = for m : Fin Models. 0.0
            marginal[Models](log_frequency, empty)
        D.Cons(evidence, rest) =>
            score_participants[Models](log_frequency, rest, evidence, 0.0)

define score_participants[Models : Nat](
    log_frequency : Real[Fin Models], rest : D.List[Real[Fin Models]],
    evidence : Real[Fin Models], total : Real,
) : D.Result[O.Problem, Real] !{} =
    let result <- marginal[Models](log_frequency, evidence)
    case result
        D.Err(problem) =>
            return D.Err(problem)
        D.Ok(value) =>
            let next = total + value
            case rest
                D.Nil =>
                    return D.Ok(next)
                D.Cons(following, tail) =>
                    score_participants[Models](log_frequency, tail, following, next)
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
    let evidence : D.List[Real[Fin 2]] = D.Cons([log(0.8), log(0.2)], D.Cons([log(0.1), log(0.7)], D.Nil))
    let likelihood <- score[2]([log(3.0), 0.0], evidence)
    case likelihood
        D.Ok(value) =>
            return abs(exp(value) - 0.65 * 0.25) < 1e-12
        D.Err(_) =>
            return false

test "model identities vary independently across participants" [numbers=float64] =
    expect independent_models()

define empty_controls() : Bool !{} =
    let infinity <- Math.inf()
    let identity <- score[1]([0.0], D.Nil)
    let invalid <- score[1]([-infinity], D.Nil)
    case (identity, invalid)
        (D.Ok(value), D.Err(O.NoAlternatives)) =>
            return value == 0.0
        _ =>
            return false

test "the empty cohort has unit likelihood only with a valid model population" [numbers=float64] =
    expect empty_controls()
```
