---
title: "Choice scores"
description: "Log probabilities of a choice among a varying number of logit-weighted alternatives, with numerically stable Bernoulli-logit scores for binary outcomes."
---

This module scores a choice among the alternatives offered on a trial. If the
alternatives have logits $\eta_1, \ldots, \eta_K$, then the log probability of
choosing $k$ is

$$\log P(k) = \eta_k - \log \sum_{j=1}^{K} e^{\eta_j}.$$

The alternatives are a list, so their number may differ from trial to trial,
as when a reader chooses the next word to fixate. An alternative with a logit
of $-\infty$ is never chosen. `choice` reports a problem if the selected position
was not offered or if no alternative has positive probability.

For two alternatives, `bernoulli_logit` scores an array of Boolean outcomes
$y_i$ given the logit $\eta_i$ of *true*. With $m = -\eta$ for a true outcome
and $m = \eta$ for a false one, the score is

$$-\log(1 + e^m) = -\max(m, 0) - \log(1 + e^{-|m|}).$$

The right side never exponentiates a positive number, so a confident but wrong
prediction gives a large finite loss.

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

define log_total(logits : D.List[Real], total : Real, infinity : Real) : D.Result[O.Problem, Real] !{} =
    case logits
        D.Nil =>
            if total > -infinity then
                return D.Ok(total)
            else
                return D.Err(O.NoAlternatives)
        D.Cons(value, rest) =>
            if value < infinity then
                log_total(rest, log_add(total, value), infinity)
            else
                return D.Err(O.InvalidParameters)

export define choice(logits : D.List[Real], selected : Int) : D.Result[O.Problem, Real] !{} =
    let chosen <- D.nth[Real](logits, selected)
    case chosen
        D.None =>
            return D.Err(O.InvalidObservation)
        D.Some(value) =>
            let infinity <- M.inf()
            let normalization <- log_total(logits, -infinity, infinity)
            case normalization
                D.Err(problem) =>
                    return D.Err(problem)
                D.Ok(total) =>
                    return D.Ok(value - total)
```

## Example

With logits $(0, 1.2)$, the second alternative has probability
$1/(1 + e^{-1.2})$, and the two functions agree. A false outcome with a logit
of 800 scores $-800$.

```qvr
define odds_example() : Bool !{} =
    let binary <- bernoulli_logit[2]([true, false], [1.2, 800.0])
    let result <- choice(D.Cons(0.0, D.Cons(1.2, D.Nil)), 1)
    case result
        D.Ok(score) =>
            return abs(score - binary[0]) < 1e-12 && binary[1] == -800.0
        D.Err(_) =>
            return false

test "two offered positions agree with binary scoring" [numbers=float64] =
    expect odds_example()
```
