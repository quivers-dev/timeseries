---
title: "Choice scores"
description: "Log probabilities of a choice among a varying number of logit-weighted alternatives, with numerically stable Bernoulli-logit scores for binary outcomes."
---

A model of choice must assign a probability to the response that a participant chose among the alternatives offered on a trial. If the alternatives have logits $\eta_1, \ldots, \eta_K$, then under the softmax rule the log probability of choosing $k$ is

$$\log P(k) = \eta_k - \log \sum_{j=1}^{K} e^{\eta_j}.$$

The logits are a vector whose length is a static argument, so the number of alternatives may differ from trial to trial, as when a reader chooses the next word to fixate. An alternative with a logit of $-\infty$ has probability zero.

`choice` takes the logits and the position of the chosen alternative, counted from zero. Its score is the weight of the program `chosen[Alternative]`, of type `Trial -> Position`, which observes the selected position under the `Categorical` family with the trial's logits and returns that position as an integer. The private `chosen_run` handles the score effect of the program with `weigh` of `std.weights`.

`choice` reports `InvalidObservation` if the selected position was not offered, then `InvalidParameters` if a logit is $+\infty$ or not a number, and then `NoAlternatives` if the log-sum-exp of the logits is $-\infty$, that is, if no alternative has positive probability. Selecting an excluded alternative while another has positive probability is not a problem, and its score is $-\infty$.

For two alternatives, `bernoulli_logit` scores an array of Boolean outcomes $y_i$ given the logit $\eta_i$ of *true*. With $m = -\eta$ for a true outcome and $m = \eta$ for a false one, the score is

$$-\log(1 + e^m) = -\max(m, 0) - \log(1 + e^{-|m|}).$$

The right side never exponentiates a positive number, so a confident but wrong prediction gives a large finite loss where the left side would overflow. `bernoulli_logit` scores each outcome with the `Bernoulli` family, and the first property of the last section compares its scores with the right side. It checks nothing, and a logit that is not a number gives a score that is not a number.

The program `binary_outcomes[Row]`, of type `Row -> Flags`, is the plate that observes every outcome of an array at once, and `bernoulli_logit_joint` returns its weight, which is the joint log likelihood of the outcomes. The block below defines the two programs, their handled runs and the three exported functions.

```qvr
import observation as O
import std.data as D
import std.math as M
import std.weights as weights

object Trial : FinSet 1
object Position : Int
object Flags : Bool

program chosen[Alternative : Nat](logits : Real[Fin Alternative], selected : Fin Alternative) : Trial -> Position
    observe selected <- Categorical(logits=logits)
    let position = int(selected)
    return position

export chosen

define chosen_run[Alternative : Nat](logits : Real[Fin Alternative], selected : Int) : Int * LogWeight !{} =
    handle score with weights.weigh in
        chosen[Alternative](logits, from_int[Fin Alternative](selected))

program binary_outcomes[Row : Nat](y : Bool[Fin Row], center : Real[Fin Row]) : Row -> Flags
    observe y : Row <- Bernoulli(logits=center)
    return y

export binary_outcomes

define binary_run[Row : Nat](y : Bool[Fin Row], center : Real[Fin Row]) : Bool[Fin Row] * LogWeight !{} =
    handle score with weights.weigh in
        binary_outcomes[Row](y, center)

# The joint log likelihood of binary outcomes: the weight of `binary_outcomes`.
export define bernoulli_logit_joint[n : Nat](y : Bool[Fin n], center : Real[Fin n]) : Real !{} =
    let run <- binary_run[n](y, center)
    return weight_value(run[1])

export define bernoulli_logit[n : Nat](
    y : Bool[Fin n], center : Real[Fin n],
) : Real[Fin n] !{} =
    return for i : Fin n. weight_value(log_prob(Bernoulli(logits=center[i]), y[i]))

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
                let run <- chosen_run[k](logits, selected)
                return D.Ok(weight_value(run[1]))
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

A position outside the offered alternatives is reported before any problem with the logits, and an alternative with a logit of $-\infty$ contributes nothing to the normalizer. The test below checks each reported problem: a position past the last alternative when a logit is also not a number, a negative position, a logit of $+\infty$, a logit that is not a number, and two excluded alternatives. It also checks that the sole alternative with positive probability scores zero.

```qvr
define problem_order() : Bool !{} =
    let infinity <- M.inf()
    let undefined <- M.nan()
    let outside <- choice[2]([undefined, 0.0], 2)
    let negative <- choice[2]([0.0, 0.0], -1)
    let invalid <- choice[2]([0.0, infinity], 0)
    let excluded <- choice[2]([-infinity, -infinity], 0)
    let excluded_partner <- choice[2]([-infinity, 0.5], 1)
    let undefined_logit <- choice[2]([undefined, 0.0], 1)
    case (outside, negative, invalid, excluded, excluded_partner, undefined_logit)
        (D.Err(O.InvalidObservation), D.Err(O.InvalidObservation), D.Err(O.InvalidParameters), D.Err(O.NoAlternatives), D.Ok(score), D.Err(O.InvalidParameters)) =>
            return abs(score) < 1e-12
        _ =>
            return false

test "positions are checked before logits, and excluded alternatives carry no mass" [numbers=float64] =
    expect problem_order()
```

## The built-in families and the stable closed forms

Both scorers observe under built-in families, and the block below compares their scores with the closed forms of the opening section. The first property checks that each score of `bernoulli_logit` equals the stable form $-\max(m, 0) - \log(1 + e^{-|m|})$, computed independently, at logits up to $\pm 30$ (20 assignments). The second checks that the score of a choice among three alternatives equals the softmax closed form $\eta_k - \operatorname{logsumexp}(\eta)$ (24 assignments). Both allow $10^{-12}$ relative to one plus the magnitude of the closed form.

The test after them checks that the weight of `binary_outcomes` is the sum of the scores of `bernoulli_logit` for four outcomes, to the same relative tolerance. The outcomes include logits of $\pm 800$, at which the left side of the stable form would overflow, and the test also checks that the false outcome at a logit of 800 scores exactly $-800$.

```qvr
define stable(outcome : Bool, logit : Real) : Real !{} =
    let signed = select(outcome, 0.0 - logit, logit)
    return 0.0 - max(signed, 0.0) - log1p(exp(0.0 - abs(signed)))

define binary_agrees(first : Real, second : Real) : Bool !{} =
    let declared <- bernoulli_logit[2]([true, false], [first, second])
    let positive <- stable(true, first)
    let negative <- stable(false, second)
    return abs(declared[0] - positive) <= 1e-12 * (1.0 + abs(positive)) && abs(declared[1] - negative) <= 1e-12 * (1.0 + abs(negative))

property "the score of the built-in Bernoulli family equals the stable closed form" [numbers=float64] forall (first : Real in [-30, -1, 0, 6/5, 30], second : Real in [-30, 0, 1/2, 30]) =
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

property "the score of the built-in Categorical family equals the softmax closed form" [numbers=float64] forall (first : Real in [-30, 0, 6/5, 30], second : Real in [-2, 1/2], selected : Int in [0, 1, 2]) =
    expect categorical_agrees(first, second, selected)

define plate_sum() : Bool !{} =
    let y = [true, false, false, true]
    let center = [1.2, 800.0, -800.0, -3.0]
    let scores <- bernoulli_logit[4](y, center)
    let joint <- bernoulli_logit_joint[4](y, center)
    return abs(joint - sum(scores)) <= 1e-12 * (1.0 + abs(sum(scores))) && scores[1] == -800.0

test "the binary plate weighs the sum of the outcome scores" [numbers=float64] =
    expect plate_sum()
```
