---
title: "Model frequencies"
description: "Scores per-participant model evidences when each participant follows one of several models with unknown population frequencies."
---

Different participants may be described by different models, and an analysis must then estimate how common each model is in the population. Adding each model's log evidence over participants assumes that a single model describes everyone. This module instead treats the model that describes a participant as an unobserved draw from population frequencies, and it gives the likelihood of those frequencies.

Let $\ell_{sm} = \log p(y_s \mid m)$ be the log evidence of model $m$ for participant $s$, and let $r_m$ be the frequency of model $m$ in the population. Since the participant's model is unobserved, the likelihood sums over the models, and participants are independent given $r$:

$$\log p(y \mid r) = \sum_s \log \sum_m r_m\, e^{\ell_{sm}}.$$

`marginal` gives the term for one participant, and `score` gives the total. With a prior on $r$, the score defines a posterior distribution over the frequencies, though the package supplies neither the prior nor the inference. If $r$ puts all of its mass on one model, then the score is the sum of that model's log evidences.

The argument `log_frequency` gives the logarithms of the frequencies up to an additive constant, since both functions normalize them. A value of $-\infty$ excludes a model. Row $s$ of `log_evidence` holds the log evidences of participant $s$, with one column per model.

`marginal` is the `mixture` of [`observation`](../../../observation/src/observation.qvr.md) with the frequencies as weights, and it returns that function's problems: `InvalidParameters` for an entry that is $+\infty$ or not a number, and `NoAlternatives` when every model is excluded.

`cohort` states the model as a program. It traverses the participants' rows, and for each row it runs `mixture_law` of `observation`, which marginalizes the participant's model under the frequencies and scores the chosen row entry, so that the weight of the program is $\log p(y \mid r)$. The private `cohort_run` handles the program's score effect with `weigh` of `std.weights`, and `score` returns the resulting weight once its checks pass.

`score` checks the frequencies and every row with array operations before it runs the program, and it returns the problem that scoring the participants in order would meet first. A log frequency that is $+\infty$ or not a number gives `InvalidParameters`. If the frequencies are valid but exclude every model, the result is `InvalidParameters` when the first participant's row has such an entry and `NoAlternatives` otherwise. If some model remains, a row with such an entry gives `InvalidParameters`, whichever participant it belongs to. With no participants, the score is zero when some model has positive frequency, and it is otherwise the problem that the frequencies raise.

The block below defines the two functions, the program, and its handled run.

```qvr
import std.data as D
import std.math as Math
import std.weights as weights
import observation as O

export define marginal[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Models],
) : D.Result[O.Problem, Real] !{} =
    O.mixture[Models](log_frequency, log_evidence)

family LogFrequencies[Models : Nat] : Type = Real[Fin Models]

program cohort[Participants : Nat, Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Participants, Fin Models],
) : Unit -> LogFrequencies[Models]
    let terms <- traverse(log_evidence, row -> O.mixture_law(log_frequency, row))
    return log_frequency

export cohort

define cohort_run[Participants : Nat, Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Participants, Fin Models],
) : Real[Fin Models] * LogWeight !{} =
    handle score with weights.weigh in
        cohort[Participants, Models](log_frequency, log_evidence)

export define score[Participants : Nat, Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Participants, Fin Models],
) : D.Result[O.Problem, Real] !{} =
    let bound <- Math.inf()
    let frequency_invalid = sum(select(log_frequency < bound, 0, 1)) > 0
    let row_invalid = for s : Fin Participants. sum(select(log_evidence[s] < bound, 0, 1)) > 0
    let first_flags = for s : Fin Participants. select(int(s) == 0 && row_invalid[s], 1, 0)
    let first_invalid = sum(first_flags) > 0
    let any_invalid = sum(select(row_invalid, 1, 0)) > 0
    let excluded = not (logsumexp(log_frequency) > -bound)
    if frequency_invalid || (excluded && first_invalid) then
        return D.Err(O.InvalidParameters)
    else
        if excluded then
            return D.Err(O.NoAlternatives)
        else
            if any_invalid then
                return D.Err(O.InvalidParameters)
            else
                let run <- cohort_run[Participants, Models](log_frequency, log_evidence)
                return D.Ok(weight_value(run[1]))
```

## Examples

The three tests below work one case each. With a single model, the term for a participant is that model's log evidence, whatever finite value `log_frequency` has. With frequencies $3/4$ and $1/4$, a participant with evidences $(0.8, 0.2)$ has likelihood $0.65$ and one with $(0.1, 0.7)$ has $0.25$, so the score is $\log(0.65 \times 0.25)$. With no participants, the score is zero for a finite log frequency and `NoAlternatives` when the only model is excluded. The numerical comparisons are made on the likelihood scale to within $10^{-12}$.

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

The next block checks the order of problems and the normalization. In the first call of its test, the first participant has a log evidence that is not a number, and the score is `InvalidParameters`. In the second call, every model is excluded and the invalid entry belongs to the second participant, and the score is `NoAlternatives`, the problem that the first participant's valid row meets. The three remaining calls check that a log frequency of $+\infty$, a log evidence of $+\infty$, and a log frequency that is not a number each give `InvalidParameters`.

The property then checks that a common shift of the log frequencies changes the score by less than $10^{-12}$ at each of the five listed shifts.

```qvr
define first_problem() : Bool !{} =
    let undefined <- Math.nan()
    let infinity <- Math.inf()
    let invalid_first <- score[2, 2]([0.0, 0.0], [[undefined, 0.0], [log(0.5), log(0.5)]])
    let excluded <- score[2, 2]([-infinity, -infinity], [[log(0.5), log(0.5)], [undefined, 0.0]])
    let infinite_frequency <- score[1, 1]([infinity], [[0.0]])
    let infinite_evidence <- score[1, 2]([0.0, 0.0], [[infinity, 0.0]])
    let undefined_frequency <- score[1, 2]([undefined, 0.0], [[0.0, 0.0]])
    case (invalid_first, excluded, infinite_frequency, infinite_evidence, undefined_frequency)
        (D.Err(O.InvalidParameters), D.Err(O.NoAlternatives), D.Err(O.InvalidParameters), D.Err(O.InvalidParameters), D.Err(O.InvalidParameters)) =>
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
