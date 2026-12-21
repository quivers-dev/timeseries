---
title: "Combining estimates with known variances"
description: "Precision-weighted random-effects summaries, partial pooling of participant estimates, generalized least squares, and the restricted log likelihood."
---

How should estimates of unequal precision be combined into one estimate for the population? Participants rarely contribute equally precise estimates, since some provide more data or less noisy data than others. This module combines estimates whose sampling variances are known, or are treated as known, first for one estimate per participant and then for several estimates that share random effects.

## Random effects and partial pooling

Let $b_i$ be the estimate for participant $i$, with sampling variance $v_i$ around that participant's own effect $\theta_i$, and let the effects vary in the population with mean $\mu$ and variance $\tau^2$:

$$b_i \mid \theta_i \sim \mathcal{N}(\theta_i, v_i), \qquad \theta_i \sim \mathcal{N}(\mu, \tau^2).$$

Integrating over $\theta_i$ gives $b_i \sim \mathcal{N}(\mu, v_i + \tau^2)$. For a given $\tau^2$, `summary` returns the estimate of $\mu$ that weights each participant by the precision of this marginal law, together with the variance of that estimate,

$$\hat\mu = \frac{\sum_i w_i b_i}{\sum_i w_i}, \qquad \operatorname{Var}(\hat\mu) = \frac{1}{\sum_i w_i}, \qquad w_i = \frac{1}{v_i + \tau^2}.$$

With $\tau^2 = 0$, every participant is assumed to have the same effect, and the weights are the inverse sampling variances. As $\tau^2$ grows relative to the $v_i$, the weights approach equality and $\hat\mu$ approaches the unweighted mean.

`subject_mean` gives the posterior mean of one participant's effect given that participant's estimate and the population parameters,

$$\operatorname{E}[\theta_i \mid b_i] = \mu + \frac{\tau^2}{v_i + \tau^2}\,(b_i - \mu),$$

which moves an imprecise estimate toward the population mean more than it moves a precise one.

The block below defines the record `Summary`, which holds $\hat\mu$ as `mean` and $\operatorname{Var}(\hat\mu)$ as `variance`, and the two functions. The argument `between_variance` is the variance $\tau^2$ itself, on the same scale as the sampling variances. Both functions are pure and check nothing: each $v_i + \tau^2$ must be positive, and `summary` needs at least one participant, since the total weight of an empty array is zero.

```qvr
export record Summary {mean : Real, variance : Real}

export define summary[Subject : Nat](
    estimates : Real[Fin Subject], variance : Real[Fin Subject],
    between_variance : Real,
) : Summary !{} =
    let precision = 1.0 / (variance + between_variance)
    let total = sum(precision)
    return {mean = sum(precision * estimates) / total, variance = 1.0 / total}

export define subject_mean(
    estimate : Real, variance : Real, population_mean : Real, between_variance : Real,
) : Real !{} =
    return population_mean + between_variance / (variance + between_variance) * (estimate - population_mean)
```

### Example

Estimates 2 and 4 with variances 1 and 3 have weights $1$ and $1/3$ when $\tau^2 = 0$, so the combined estimate is $2.5$ with variance $3/4$. A participant with estimate 4 and unit sampling variance, in a population with mean 2 and unit variance, has posterior mean 3. The test below checks the first two values to within $10^{-12}$ and the third exactly.

```qvr
define pooling_example() : Bool !{} =
    let combined <- summary[2]([2.0, 4.0], [1.0, 3.0], 0.0)
    let subject <- subject_mean(4.0, 1.0, 2.0, 1.0)
    return abs(combined.mean - 2.5) < 1e-12 && abs(combined.variance - 0.75) < 1e-12 && subject == 3.0

test "known sampling variances determine the partial pooling weights" [numbers=float64] =
    expect pooling_example()
```

## Estimates that share random effects

A participant often contributes several estimates, which are then correlated. Let $y$ contain all $n$ estimates, with sampling covariance $S$. Let $X$ be the design for the $p$ population coefficients $\beta$, and let $Z$ be the design for random coefficients whose covariance is $LL^{\mathsf T}$ for a factor $L$. If the sampling errors and the random coefficients are independent, then

$$
y \mid \beta \sim \mathcal{N}(X\beta, V),\qquad
V=S+(ZL)(ZL)^{\mathsf T},
$$

and `marginal_covariance` returns $V$ from `sampling` $= S$, `random_design` $= Z$ and `random_factor` $= L$. Two estimates from one participant covary because their rows of $Z$ load on the same random coefficient.

The same block declares `FixedFit`, the record that `fit_fixed` returns in the next section: the coefficient estimates, their covariance, the residual quadratic form $(y - X\hat\beta)^{\mathsf T} V^{-1} (y - X\hat\beta)$, and the restricted log density. The static dimensions `Measure`, `RandomEffect` and `FixedEffect` are $n$, the number of random coefficients, and $p$, and the type checker establishes that the arrays agree on them.

```qvr
export define marginal_covariance[Measure : Nat, RandomEffect : Nat](
    sampling : Real[Fin Measure, Fin Measure],
    random_design : Real[Fin Measure, Fin RandomEffect],
    random_factor : Real[Fin RandomEffect, Fin RandomEffect],
) : Real[Fin Measure, Fin Measure] !{} =
    let loadings = matmul(random_design, random_factor)
    return sampling + matmul(loadings, transpose(loadings))

export family FixedFit[FixedEffect : Nat] : Type = {estimates : Real[Fin FixedEffect], covariance : Real[Fin FixedEffect, Fin FixedEffect], residual_quadratic : Real, restricted_log_density : Real}
```

## Generalized least squares and the restricted likelihood

For a given $V$, `fit_fixed` returns the generalized least-squares estimate of $\beta$ and its covariance,

$$\hat\beta = J^{-1} X^{\mathsf T} V^{-1} y, \qquad \operatorname{Cov}(\hat\beta) = J^{-1}, \qquad J = X^{\mathsf T} V^{-1} X.$$

To estimate the variances in $V$, or to compare models of them, one can use the density of $y$ with $\beta$ integrated out under a flat prior. For $n$ estimates and $p$ coefficients, its logarithm is

$$
-\tfrac12\Big[
    (n-p)\log 2\pi+\log\det V+\log\det J
    +(y-X\hat\beta)^{\mathsf T} V^{-1}(y-X\hat\beta)
\Big],
$$

which is the restricted log likelihood up to a constant that depends only on $X$. The term $\log\det J$ accounts for the degrees of freedom spent on estimating $\beta$, which the ordinary likelihood evaluated at $\hat\beta$ ignores. Because the value changes with the scaling of $X$, it can compare models that differ in $V$ and share $X$, but it cannot compare models with different $X$.

`fit_fixed` whitens $X$ and $y$ by the Cholesky factor of $V$, so that $J$ and the residual quadratic form are an ordinary cross-product and a sum of squares, and it reads both log determinants from the diagonals of the two Cholesky factors. The matrix $V$ must be positive definite and the columns of $X$ linearly independent. The function checks neither condition.

### Examples

In the first example, three estimates $1, 2, 3$ with variance 2 and a single mean have $\hat\beta = 2$ with variance $2/3$, residual quadratic form $1$, and $\det V \det J = 8 \times 3/2 = 12$. In the second, the first two estimates share a random coefficient with variance 4 and thus have covariance 4, while the third loads on a different coefficient with variance 9 and is independent of both. The block below defines `fit_fixed` and then tests both examples to within $10^{-14}$.

```qvr
export define fit_fixed[Measure : Nat, FixedEffect : Nat](
    measurements : Real[Fin Measure], design : Real[Fin Measure, Fin FixedEffect],
    marginal : Real[Fin Measure, Fin Measure],
) : FixedFit[FixedEffect] !{} =
    let observation_factor = cholesky(marginal)
    let x = triangular_solve(observation_factor, design, lower=true)
    let y = triangular_solve(observation_factor, measurements, lower=true)
    let information = matmul(transpose(x), x)
    let information_factor = cholesky(information)
    let coefficients = cholesky_solve(information_factor, matmul(transpose(x), y))
    let identity = for i : Fin FixedEffect, j : Fin FixedEffect. real(i == j)
    let covariance = cholesky_solve(information_factor, identity)
    let errors = y - matmul(x, coefficients)
    let residual = sum(errors * errors)
    let det_observation = 2.0 * sum(log(diagonal(observation_factor)))
    let det_information = 2.0 * sum(log(diagonal(information_factor)))
    let degrees = real(length(measurements) - length(coefficients))
    let score = -0.5 * (degrees * 1.8378770664093453 + det_observation + det_information + residual)
    return {estimates = coefficients, covariance = covariance, residual_quadratic = residual, restricted_log_density = score}

define fixed_fit_example() : Bool !{} =
    let fit <- fit_fixed[3, 1]([1.0, 2.0, 3.0], [[1.0], [1.0], [1.0]], [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
    let expected = -0.5 * (2.0 * log(6.283185307179586) + log(12.0) + 1.0)
    return abs(fit.estimates[0] - 2.0) < 1e-14 && abs(fit.covariance[0, 0] - 2.0 / 3.0) < 1e-14 && abs(fit.residual_quadratic - 1.0) < 1e-14 && abs(fit.restricted_log_density - expected) < 1e-14

test "integrating a fixed intercept gives the restricted Gaussian score" [numbers=float64] =
    expect fixed_fit_example()

define random_effect_example() : Bool !{} =
    let v <- marginal_covariance[3, 2]([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]], [[2.0, 0.0], [0.0, 3.0]])
    let expected : Real[Fin 3, Fin 3] = [[5.0, 4.0, 0.0], [4.0, 5.0, 0.0], [0.0, 0.0, 10.0]]
    return sum(sum(abs(v - expected))) < 1e-14

test "measurements share only the random effects on their paired design rows" [numbers=float64] =
    expect random_effect_example()
```
