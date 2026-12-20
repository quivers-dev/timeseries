---
title: "Observation likelihoods"
description: "Log-space mixtures over unobserved discrete alternatives for a whole response, and the problem type that likelihoods in the workspace report."
---

A response sometimes depends on a discrete variable that the experiment does not observe, such as which of several parses a reader assigned to a sentence. The likelihood of the response is then a mixture over the values of that variable. This module computes such a mixture for a whole response at once and defines the problems that the likelihoods in this workspace report. [`observation.series`](observation/series.qvr.md) gives likelihoods for series of residuals.

## Mixtures

Let alternative $a$ have log weight $\omega_a$ and assign the response $y$ the log likelihood $\ell_a = \log p(y \mid a)$. The weights need not be normalized, and the mixture has

$$\log p(y) = \log \sum_a e^{\omega_a + \ell_a} - \log \sum_a e^{\omega_a}.$$

Both sums are computed with the log-sum-exp reduction, so that likelihoods of long responses do not underflow. An alternative with log weight $-\infty$ has no mass, and one with log likelihood $-\infty$ assigns the response probability zero.

`mixture` takes the log weights and the log likelihoods as two vectors over the alternatives, with entry $a$ of each describing alternative $a$. It returns a problem in two cases. `InvalidParameters` reports a log weight or log likelihood that is $+\infty$ or not a number, and `NoAlternatives` reports a total weight of zero, which includes the case of no alternatives at all. Invalid entries are reported before a zero total. `InvalidObservation`, the third constructor, is for likelihoods whose datum lies outside their domain.

The derivative of the score in $\ell_a$ is the posterior probability of alternative $a$,

$$\frac{\partial \log p(y)}{\partial \ell_a} = \frac{e^{\omega_a + \ell_a}}{\sum_b e^{\omega_b + \ell_b}},$$

and the derivative in $\omega_a$ is that posterior probability minus the normalized prior weight $e^{\omega_a} / \sum_b e^{\omega_b}$. Two alternatives with equal terms thus share the derivative equally. The reduction computes these derivatives at ties as well, so a gradient-based fit does not favor whichever alternative happens to come first.

```qvr
import std.data as D
import std.math as Math

export family Problem : Type deriving (Eq)
    constructor InvalidParameters : Problem
    constructor InvalidObservation : Problem
    constructor NoAlternatives : Problem

# Entry a of each vector describes alternative a: its log weight, and the log
# likelihood of the complete response under it.
export define mixture[m : Nat](
    log_weight : Real[Fin m], log_likelihood : Real[Fin m],
) : D.Result[Problem, Real] !{} =
    let bound <- Math.inf()
    let invalid = sum(select(log_weight < bound && log_likelihood < bound, 0, 1))
    if invalid > 0 then
        return D.Err(InvalidParameters)
    else
        let normalizer = logsumexp(log_weight)
        if normalizer > -bound then
            return D.Ok(logsumexp(log_weight + log_likelihood) - normalizer)
        else
            return D.Err(NoAlternatives)
```

## Mixing over a response or over its samples

Suppose that a response consists of samples $y_1, \ldots, y_n$ that are independent given the alternative. If one alternative underlies the whole response, then

$$p(y) = \sum_a p(a) \prod_t p(y_t \mid a),$$

and the samples are dependent once $a$ is summed out. The product $\prod_t \sum_a p(a)\,p(y_t \mid a)$ is the likelihood of a different process, wherein a new alternative is drawn for each sample.

The two can differ considerably. Take two equally weighted alternatives that give two samples the likelihoods $(0.9, 0.1)$ and $(0.1, 0.9)$. With one draw, the response has likelihood $\tfrac12(0.09) + \tfrac12(0.09) = 0.09$. With a draw for each sample, it has likelihood $0.5 \times 0.5 = 0.25$, as though the samples did not disagree about the alternative.

```qvr
define pooled() : Bool !{} =
    let result <- mixture[2]([log(3.0), 0.0], [log(0.2), log(0.8)])
    case result
        D.Ok(value) =>
            return abs(exp(value) - 0.35) < 1e-12
        D.Err(_) =>
            return false

test "mixture normalizes the weights on complete trajectories" [numbers=float64] =
    expect pooled()

define series_mixture(first : Real, second : Real) : D.Result[Problem, Real] !{} =
    mixture[2]([0.0, 0.0], [first, second])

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
    let none = for a : Fin 0. 0.0
    let actual <- mixture[0](none, none)
    case actual
        D.Err(NoAlternatives) =>
            return true
        _ =>
            return false

test "an empty mixture has no alternatives" [numbers=float64] =
    expect empty_mixture()
```

## Checks on the reported problems

An invalid entry is reported even when the weights also exclude every alternative, and an excluded alternative may carry any valid log likelihood, including $-\infty$. When every alternative with positive weight assigns the response probability zero, the score is $-\infty$ and not a problem, since the parameters are valid and the response is merely impossible under them.

```qvr
define problem_of(result : D.Result[Problem, Real]) : Int !{} =
    case result
        D.Ok(_) =>
            return 0
        D.Err(InvalidParameters) =>
            return 1
        D.Err(InvalidObservation) =>
            return 2
        D.Err(NoAlternatives) =>
            return 3

define problem_order() : Bool !{} =
    let infinity <- Math.inf()
    let undefined <- Math.nan()
    let excluded <- mixture[2]([-infinity, -infinity], [-1.0, 0.0])
    let invalid_and_excluded <- mixture[2]([-infinity, -infinity], [-1.0, undefined])
    let unbounded <- mixture[2]([0.0, 0.0], [-infinity, infinity])
    let undefined_weight <- mixture[2]([0.0, undefined], [0.0, 0.0])
    let impossible <- mixture[2]([0.0, 0.0], [-infinity, -infinity])
    let unweighted <- mixture[2]([0.0, -infinity], [-1.0, -infinity])
    let a <- problem_of(excluded)
    let b <- problem_of(invalid_and_excluded)
    let c <- problem_of(unbounded)
    let d <- problem_of(undefined_weight)
    case (impossible, unweighted)
        (D.Ok(never), D.Ok(only)) =>
            return a == 3 && b == 1 && c == 1 && d == 1 && never < -1e308 && abs(only + 1.0) < 1e-12
        _ =>
            return false

test "invalid entries are reported before excluded weights, and impossible responses score minus infinity" [numbers=float64] =
    expect problem_order()

define shifted(shift : Real) : Real !{} =
    let base <- mixture[2]([log(3.0), 0.0], [log(0.2), log(0.8)])
    let moved <- mixture[2]([log(3.0) + shift, shift], [log(0.2), log(0.8)])
    case (base, moved)
        (D.Ok(a), D.Ok(b)) =>
            return abs(a - b)
        _ =>
            return 1.0

property "a common shift of the log weights leaves the mixture unchanged" [numbers=float64] forall (shift : Real in [-700, -3, 0, 1/2, 700]) =
    expect shifted(shift) < 1e-12
```

## Package references

- Barndorff-Nielsen, O., & Schou, G. (1973). On the parametrization of autoregressive models by partial autocorrelations. *Journal of Multivariate Analysis*, 3(4), 408–419. [doi:10.1016/0047-259X(73)90030-4](https://doi.org/10.1016/0047-259X(73)90030-4)
  Cited in [`observation.series.arma`](observation/series/arma.qvr.md).
- Jones, R. H. (1980). Maximum likelihood fitting of ARMA models to time series with missing observations. *Technometrics*, 22(3), 389–395. [doi:10.1080/00401706.1980.10486171](https://doi.org/10.1080/00401706.1980.10486171)
  Cited in [`observation.series.arma`](observation/series/arma.qvr.md).
