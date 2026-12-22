---
title: "Choice scores"
description: "Log probabilities of a choice among a varying number of logit-weighted alternatives, with numerically stable Bernoulli-logit scores for binary outcomes."
---

A model of choice must assign a probability to the response that a participant chose among the alternatives offered on a trial. If the alternatives have logits $\eta_1, \ldots, \eta_K$, then under the softmax rule the log probability of choosing $k$ is

$$\log P(k) = \eta_k - \log \sum_{j=1}^{K} e^{\eta_j}.$$

The logits are a vector whose length is a static argument, so the number of alternatives may differ from trial to trial, as when a reader chooses the next word to fixate. An alternative with a logit of $-\infty$ has probability zero. `choice` takes the logits and the position of the chosen alternative, counted from zero, and it computes the normalizer with the log-sum-exp reduction, which never exponentiates a large logit.

`choice` reports `InvalidObservation` if the selected position was not offered, then `InvalidParameters` if a logit is $+\infty$ or not a number, and then `NoAlternatives` if no alternative has positive probability. Selecting an excluded alternative while another has positive probability is no problem: the score is $-\infty$.

For two alternatives, `bernoulli_logit` scores an array of Boolean outcomes $y_i$ given the logit $\eta_i$ of *true*. With $m = -\eta$ for a true outcome and $m = \eta$ for a false one, the score is

$$-\log(1 + e^m) = -\max(m, 0) - \log(1 + e^{-|m|}).$$

The right side never exponentiates a positive number, so a confident but wrong prediction gives a large finite loss where the left side would overflow. `bernoulli_logit` checks nothing, and a logit that is not a number gives a score that is not a number.

```qvr
import observation as O
import std.data as D
import std.math as M

export define bernoulli_logit[n : Nat](
    y : Bool[Fin n], center : Real[Fin n],
) : Real[Fin n] !{} =
    let signed = select(y, 0.0 - center, center)
    let positive = select(signed > 0.0, signed, 0.0)
    return 0.0 - positive - log1p(exp(0.0 - abs(signed)))

export define choice[k : Nat](logits : Real[Fin k], selected : Int) : D.Result[O.Problem, Real] !{} =
    if selected < 0 || selected >= length(logits) then
        return D.Err(O.InvalidObservation)
    else
        let infinity <- M.inf()
        let invalid = sum(select(logits < infinity, 0, 1))
        if invalid > 0 then
            return D.Err(O.InvalidParameters)
        else
            let total = logsumexp(logits)
            if total > -infinity then
                return D.Ok(weight_value(log_prob(Categorical(logits=logits), selected)))
            else
                return D.Err(O.NoAlternatives)
```

## Example

With logits $(0, 1.2)$, the second alternative has probability $1/(1 + e^{-1.2})$, and the test below checks that the two functions agree on it to within $10^{-12}$. A false outcome with a logit of 800 scores exactly $-800$.

```qvr
define odds_example() : Bool !{} =
    let binary <- bernoulli_logit[2]([true, false], [1.2, 800.0])
    let result <- choice[2]([0.0, 1.2], 1)
    case result
        D.Ok(score) =>
            return abs(score - binary[0]) < 1e-12 && binary[1] == -800.0
        D.Err(_) =>
            return false

test "two offered positions agree with binary scoring" [numbers=float64] =
    expect odds_example()
```

A position outside the offered alternatives is reported before any problem with the logits, and an alternative with a logit of $-\infty$ contributes nothing to the normalizer. The test below checks each reported problem and that the sole alternative with positive probability scores zero.

```qvr
define problem_order() : Bool !{} =
    let infinity <- M.inf()
    let undefined <- M.nan()
    let outside <- choice[2]([undefined, 0.0], 2)
    let negative <- choice[2]([0.0, 0.0], -1)
    let invalid <- choice[2]([0.0, infinity], 0)
    let excluded <- choice[2]([-infinity, -infinity], 0)
    let excluded_partner <- choice[2]([-infinity, 0.5], 1)
    case (outside, negative, invalid, excluded, excluded_partner)
        (D.Err(O.InvalidObservation), D.Err(O.InvalidObservation), D.Err(O.InvalidParameters), D.Err(O.NoAlternatives), D.Ok(score)) =>
            return abs(score) < 1e-12
        _ =>
            return false

test "positions are checked before logits, and excluded alternatives carry no mass" [numbers=float64] =
    expect problem_order()
```

## The declared families and the stable closed forms

```qvr
define binary_agrees(first : Real, second : Real) : Bool !{} =
    let closed <- bernoulli_logit[2]([true, false], [first, second])
    let positive = weight_value(log_prob(Bernoulli(logits=first), true))
    let negative = weight_value(log_prob(Bernoulli(logits=second), false))
    return abs(closed[0] - positive) <= 1e-12 * (1.0 + abs(positive)) && abs(closed[1] - negative) <= 1e-12 * (1.0 + abs(negative))

property "the stable closed form is the log probability of the declared Bernoulli family" [numbers=float64] forall (first : Real in [-30, -1, 0, 6/5, 30], second : Real in [-30, 0, 1/2, 30]) =
    expect binary_agrees(first, second)

define categorical_agrees(first : Real, second : Real, selected : Int) : Bool !{} =
    let logits = [first, second, -1.0]
    let result <- choice[3](logits, selected)
    let declared = logits[selected] - logsumexp(logits)
    case result
        D.Ok(value) =>
            return abs(value - declared) <= 1e-12 * (1.0 + abs(declared))
        D.Err(_) =>
            return false

property "a choice of the declared Categorical family has the softmax closed form" [numbers=float64] forall (first : Real in [-30, 0, 6/5, 30], second : Real in [-2, 1/2], selected : Int in [0, 1, 2]) =
    expect categorical_agrees(first, second, selected)
```
