---
title: "Observation likelihoods"
description: "Log-space mixtures over unobserved discrete alternatives for a whole response, and the problem type that likelihoods in the workspace report."
---

A response may depend on a discrete variable that the experiment does not observe. A reader assigns one of several parses to a sentence, for instance, and only the reading times are recorded. The likelihood of the response is then a mixture over the values of that variable. This module computes such a mixture for a whole response at once, and it defines the `Problem` type through which the likelihoods of this workspace report invalid input. [`observation.series`](observation/series.qvr.md) gives likelihoods for series of residuals.

## Mixtures

Let alternative $a$ have log weight $\omega_a$, and let it assign the response $y$ the log likelihood $\ell_a = \log p(y \mid a)$. The weights need not be normalized, so the mixture has

$$\log p(y) = \log \sum_a e^{\omega_a + \ell_a} - \log \sum_a e^{\omega_a}.$$

The computation stays in log space, so that the small likelihoods of long responses do not underflow. An alternative with log weight $-\infty$ has no mass, and one with log likelihood $-\infty$ assigns the response probability zero.

The program `mixture_law` states the mixture. It marginalizes the alternative under the categorical law whose logits are the log weights, and it scores the log likelihood of the alternative drawn, so that its weight is the display above. The private `mixture_run` handles the score effect of the program with `weigh` of `std.weights`, and `mixture` returns the resulting weight once its checks pass. `mixture_law` is exported so that another program can run it as one of its own steps.

`mixture` takes the log weights and the log likelihoods as two vectors over the alternatives, with entry $a$ of each describing alternative $a$, and it returns the log likelihood or a problem. `InvalidParameters` reports a log weight or log likelihood that is $+\infty$ or not a number. `NoAlternatives` reports a total weight of zero, which includes the case of no alternatives at all. An invalid entry is reported before a zero total. The third constructor, `InvalidObservation`, is not returned by `mixture`. Other likelihoods return it for a datum outside their domain.

The derivative of the score in $\ell_a$ is the posterior probability of alternative $a$,

$$\frac{\partial \log p(y)}{\partial \ell_a} = \frac{e^{\omega_a + \ell_a}}{\sum_b e^{\omega_b + \ell_b}},$$

and the derivative in $\omega_a$ is that posterior probability minus the normalized prior weight $e^{\omega_a} / \sum_b e^{\omega_b}$. Two alternatives with equal terms thus have equal derivatives. The weight yields these derivatives at ties as well, so that a gradient-based fit does not favor whichever of two tied alternatives comes first. The tests in this module check values only. The host check `checks/test_derivatives.py` requires each of two tied alternatives to receive derivative $1/2$.

The block below defines `Problem`, the program and `mixture`.

```qvr
import std.data as D
import std.math as Math
import std.weights as weights

export family Problem : Type deriving (Eq)
    constructor InvalidParameters : Problem
    constructor InvalidObservation : Problem
    constructor NoAlternatives : Problem

# Entry a of each vector describes alternative a: its log weight, and the log
# likelihood of the complete response under it.
object Values : Real 1

program mixture_law[Alternative : Nat](log_weight : Real[Fin Alternative], log_likelihood : Real[Fin Alternative]) : Unit -> Values
    marginalize alternative <- Categorical(logits=log_weight)
        score evidence = log_likelihood[alternative]
    return log_weight

export mixture_law

define mixture_run[m : Nat](log_weight : Real[Fin m], log_likelihood : Real[Fin m]) : Real[Fin m] * LogWeight !{} =
    handle score with weights.weigh in
        mixture_law[m](log_weight, log_likelihood)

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
            let run <- mixture_run[m](log_weight, log_likelihood)
            return D.Ok(weight_value(run[1]))
        else
            return D.Err(NoAlternatives)
```

## Mixing over a response or over its samples

Suppose that a response consists of samples $y_1, \ldots, y_n$ that are independent given the alternative. If one alternative underlies the whole response, then

$$p(y) = \sum_a p(a) \prod_t p(y_t \mid a),$$

and the samples are dependent once $a$ is summed out. The product $\prod_t \sum_a p(a)\,p(y_t \mid a)$ is the likelihood of a different process, wherein an alternative is drawn afresh for each sample. `mixture` computes the first quantity when each $\ell_a$ is the sum of the sample log likelihoods under alternative $a$.

The two can differ considerably. Take two equally weighted alternatives that give two samples the likelihoods $(0.9, 0.1)$ and $(0.1, 0.9)$. With one draw, the response has likelihood $\tfrac12(0.09) + \tfrac12(0.09) = 0.09$. With a draw for each sample, it has likelihood $0.5 \times 0.5 = 0.25$, as though the samples did not disagree about the alternative.

The tests below check three things to within $10^{-12}$ on the likelihood scale. The first is the normalization: weights in ratio $3 : 1$ and likelihoods $0.2$ and $0.8$ give $0.35$. The second is the pair of whole-response mixtures just described, $0.09$ when the samples disagree and $0.41$ when they agree. The same test computes the per-sample product with `mixture` as well, one call for each sample, and checks that it is $0.25$ and that it exceeds the whole-response score for disagreeing samples by $\log 0.25 - \log 0.09$. The third is that a mixture over no alternatives reports `NoAlternatives`.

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
    let first_sample <- series_mixture(log(0.9), log(0.1))
    let second_sample <- series_mixture(log(0.1), log(0.9))
    case (disagreeing, agreeing, first_sample, second_sample)
        (D.Ok(a), D.Ok(b), D.Ok(c), D.Ok(d)) =>
            let per_sample = c + d
            return abs(exp(a) - 0.09) < 1e-12 && abs(exp(b) - 0.41) < 1e-12 && abs(exp(per_sample) - 0.25) < 1e-12 && abs(per_sample - a - (log(0.25) - log(0.09))) < 1e-12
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

An invalid entry is reported even when the weights also exclude every alternative, and an excluded alternative may have any valid log likelihood, including $-\infty$. When every alternative with positive weight assigns the response probability zero, the score is $-\infty$ and no problem is reported, since the parameters are valid and the response is impossible under them.

The first test below checks each of these cases. The property then checks that adding a common constant to both log weights changes the score by less than $10^{-12}$ at each of five shifts between $-700$ and $700$.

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


## The marginalized program and its closed form

`mixture` is the weight of `mixture_law`, which marginalizes the alternative under the categorical law of its weights and scores the chosen log likelihood. Summing out the alternative gives the closed form

$$\log \sum_a \frac{e^{w_a}}{\sum_b e^{w_b}}\, e^{\ell_a} = \operatorname{logsumexp}(w + \ell) - \operatorname{logsumexp}(w),$$

which the property below computes independently of the program and compares with `mixture` to within $10^{-12}$ relative to one plus its magnitude. The 36 assignments take log weights between $-3$ and $2$ and log likelihoods between $-40$ and $0$.

```qvr
define closed_form(log_weight : Real[Fin 3], log_likelihood : Real[Fin 3]) : Bool !{} =
    let result <- mixture[3](log_weight, log_likelihood)
    let expected = logsumexp(log_weight + log_likelihood) - logsumexp(log_weight)
    case result
        D.Ok(value) =>
            return abs(value - expected) <= 1e-12 * (1.0 + abs(expected))
        D.Err(_) =>
            return false

property "the marginalized program has the log-sum-exp mixture as its weight" [numbers=float64] forall (w0 : Real in [-3, 0, 1/2], w1 : Real in [0, 2], l0 : Real in [-40, -1, 0], l1 : Real in [-2, -1/4]) =
    expect closed_form([w0, w1, -1.0], [l0, l1, -3.0])
```

## Package references

- Barndorff-Nielsen, O., & Schou, G. (1973). On the parametrization of autoregressive models by partial autocorrelations. *Journal of Multivariate Analysis*, 3(4), 408–419. [doi:10.1016/0047-259X(73)90030-4](https://doi.org/10.1016/0047-259X(73)90030-4)
  Cited in [`observation.series.arma`](observation/series/arma.qvr.md).
- Jones, R. H. (1980). Maximum likelihood fitting of ARMA models to time series with missing observations. *Technometrics*, 22(3), 389–395. [doi:10.1080/00401706.1980.10486171](https://doi.org/10.1080/00401706.1980.10486171)
  Cited in [`observation.series.arma`](observation/series/arma.qvr.md).
