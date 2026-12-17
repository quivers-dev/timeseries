---
title: "Observation likelihoods"
description: "Log-space mixtures over unobserved discrete alternatives for a whole response, and the problem type that likelihoods in the workspace report."
---

A response sometimes depends on a discrete variable that the experiment does not observe, such as which of several parses a reader assigned to a sentence. The likelihood of the response is then a mixture over the values of that variable. This module computes such a mixture for a whole response at once and defines the problems that the likelihoods in this workspace report. [`observation.series`](observation/series.qvr.md) gives likelihoods for series of residuals.

## Mixtures

Let alternative $a$ have log weight $\omega_a$ and assign the response $y$ the log likelihood $\ell_a = \log p(y \mid a)$. The weights need not be normalized, and the mixture has

$$\log p(y) = \log \sum_a e^{\omega_a + \ell_a} - \log \sum_a e^{\omega_a}.$$

Both sums are accumulated in log space, so that likelihoods of long responses do not underflow. An alternative with log weight $-\infty$ has no mass, and one with log likelihood $-\infty$ assigns the response probability zero.

`mixture` returns a problem in two cases. `InvalidParameters` reports a log weight or log likelihood that is $+\infty$ or not a number, and `NoAlternatives` reports a total weight of zero. `InvalidObservation`, the third constructor, is for likelihoods whose datum lies outside their domain.

```qvr
import std.data as D
import std.math as Math

export family Problem : Type deriving (Eq)
    constructor InvalidParameters : Problem
    constructor InvalidObservation : Problem
    constructor NoAlternatives : Problem

export record Alternative {log_weight : Real, log_likelihood : Real}

define log_term(value : Real) : Bool !{} =
    let bound <- Math.inf()
    return value < bound

define log_add(a : Real, b : Real) : Real !{} =
    let upper = max(a, b)
    let finite <- Math.finite(upper)
    if finite then
        return upper + log1p(exp(min(a, b) - upper))
    else
        return upper

# Each row contains a coherent alternative's complete response log likelihood.
export define mixture(alternatives : D.List[Alternative]) : D.Result[Problem, Real] !{} =
    let zero <- Math.inf()
    mixture_terms(alternatives, -zero, -zero)

define mixture_terms(
    alternatives : D.List[Alternative], numerator : Real, denominator : Real,
) : D.Result[Problem, Real] !{} =
    case alternatives
        D.Nil =>
            let found <- Math.finite(denominator)
            if found then
                return D.Ok(numerator - denominator)
            else
                return D.Err(NoAlternatives)
        D.Cons(alternative, tail) =>
            let valid_weight <- log_term(alternative.log_weight)
            let valid_likelihood <- log_term(alternative.log_likelihood)
            if valid_weight && valid_likelihood then
                let sum <- log_add(numerator, alternative.log_weight + alternative.log_likelihood)
                let mass <- log_add(denominator, alternative.log_weight)
                mixture_terms(tail, sum, mass)
            else
                return D.Err(InvalidParameters)
```

## Mixing over a response or over its samples

Suppose that a response consists of samples $y_1, \ldots, y_n$ that are independent given the alternative. If one alternative underlies the whole response, then

$$p(y) = \sum_a p(a) \prod_t p(y_t \mid a),$$

and the samples are dependent once $a$ is summed out. The product $\prod_t \sum_a p(a)\,p(y_t \mid a)$ is the likelihood of a different process, wherein a new alternative is drawn for each sample.

The two can differ considerably. Take two equally weighted alternatives that give two samples the likelihoods $(0.9, 0.1)$ and $(0.1, 0.9)$. With one draw, the response has likelihood $\tfrac12(0.09) + \tfrac12(0.09) = 0.09$. With a draw for each sample, it has likelihood $0.5 \times 0.5 = 0.25$, as though the samples did not disagree about the alternative.

```qvr
define pooled() : Bool !{} =
    let terms : D.List[Alternative] = D.Cons({log_weight = log(3.0), log_likelihood = log(0.2)}, D.Cons({log_weight = 0.0, log_likelihood = log(0.8)}, D.Nil))
    let result <- mixture(terms)
    case result
        D.Ok(value) =>
            return abs(exp(value) - 0.35) < 1e-12
        D.Err(_) =>
            return false

test "mixture normalizes the weights on complete trajectories" [numbers=float64] =
    expect pooled()

define series_mixture(first : Real, second : Real) : D.Result[Problem, Real] !{} =
    let terms : D.List[Alternative] = D.Cons({log_weight = 0.0, log_likelihood = first}, D.Cons({log_weight = 0.0, log_likelihood = second}, D.Nil))
    mixture(terms)

define complete_and_per_sample() : Bool !{} =
    let disagreeing <- series_mixture(log(0.9) + log(0.1), log(0.1) + log(0.9))
    let agreeing <- series_mixture(log(0.9) + log(0.9), log(0.1) + log(0.1))
    let per_sample = (0.5 * 0.9 + 0.5 * 0.1) * (0.5 * 0.1 + 0.5 * 0.9)
    case (disagreeing, agreeing)
        (D.Ok(a), D.Ok(b)) =>
            return abs(exp(a) - 0.09) < 1e-12 && abs(exp(b) - 0.41) < 1e-12 && abs(per_sample - 0.25) < 1e-12
        _ =>
            return false

test "a mixture over complete series differs from a product of per-sample mixtures" [numbers=float64] =
    expect complete_and_per_sample()

define empty_mixture() : Bool !{} =
    let actual <- mixture(D.Nil)
    case actual
        D.Err(NoAlternatives) =>
            return true
        _ =>
            return false

test "an empty mixture has no alternatives" [numbers=float64] =
    expect empty_mixture()
```
