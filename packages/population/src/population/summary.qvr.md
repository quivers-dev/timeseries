---
title: "Combining estimates with known variances"
description: "Precision-weighted random-effects summaries, partial pooling of participant estimates, generalized least squares, and the restricted log likelihood."
---

Estimates from different participants are rarely equally precise, since some contribute more data or less noise than others. This module combines estimates whose sampling variances are known, or treated as known.

## Random effects and partial pooling

Let $b_i$ be the estimate for participant $i$, with sampling variance $v_i$ around that participant's own effect $\theta_i$, and let the effects vary in the population:

$$b_i \mid \theta_i \sim \mathcal{N}(\theta_i, v_i), \qquad \theta_i \sim \mathcal{N}(\mu, \tau^2).$$

Integrating over $\theta_i$ gives $b_i \sim \mathcal{N}(\mu, v_i + \tau^2)$. For a given $\tau^2$, `summary` returns the estimate of $\mu$ that weights each participant by precision, with its variance,

$$\hat\mu = \frac{\sum_i w_i b_i}{\sum_i w_i}, \qquad \operatorname{Var}(\hat\mu) = \frac{1}{\sum_i w_i}, \qquad w_i = \frac{1}{v_i + \tau^2}.$$

With $\tau^2 = 0$, every participant is assumed to have the same effect. As $\tau^2$ grows, the weights become equal.

`subject_mean` gives the expected effect for one participant given the estimate and the population,

$$\operatorname{E}[\theta_i \mid b_i] = \mu + \frac{\tau^2}{v_i + \tau^2}\,(b_i - \mu),$$

which moves an imprecise estimate toward the population mean more than a precise one.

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

Estimates 2 and 4 with variances 1 and 3 have weights $1$ and $1/3$ when $\tau^2 = 0$, so the combined estimate is $2.5$ with variance $3/4$. A participant with estimate 4 and unit variance, in a population with mean 2 and unit variance, has expected effect 3.

```qvr
define pooling_example() : Bool !{} =
    let combined <- summary[2]([2.0, 4.0], [1.0, 3.0], 0.0)
    let subject <- subject_mean(4.0, 1.0, 2.0, 1.0)
    return abs(combined.mean - 2.5) < 1e-12 && abs(combined.variance - 0.75) < 1e-12 && subject == 3.0

test "known sampling variances determine the partial pooling weights" [numbers=float64] =
    expect pooling_example()
```

## Estimates that share random effects

A participant often contributes several estimates, which are then correlated. Let $y$ contain all estimates, with sampling covariance $S$. Let $X$ be the design for the population coefficients $\beta$, and $Z$ the design for random coefficients with covariance $LL^{\mathsf T}$. If the two sources of variation are independent, then

$$
y \mid \beta \sim \mathcal{N}(X\beta, V),\qquad
V=S+(ZL)(ZL)^{\mathsf T},
$$

and `marginal_covariance` returns $V$. Two estimates from one participant covary because they load on the same random coefficient.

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

To estimate the variances in $V$ or compare models of them, one can use the density of $y$ with $\beta$ integrated out under a flat prior. For $n$ estimates and $p$ coefficients, its logarithm is

$$
-\tfrac12\Big[
    (n-p)\log 2\pi+\log\det V+\log\det J
    +(y-X\hat\beta)^{\mathsf T} V^{-1}(y-X\hat\beta)
\Big],
$$

which is the restricted log likelihood, up to a constant that depends only on $X$. It accounts for the degrees of freedom used in estimating $\beta$, which the ordinary likelihood at $\hat\beta$ does not. The value changes with the scaling of $X$, so it can compare models that differ in $V$ but not models with different $X$. The matrix $V$ must be positive definite and the columns of $X$ independent.

### Examples

Three estimates $1, 2, 3$ with variance 2 and a single mean have $\hat\beta = 2$ with variance $2/3$, residual sum $1$, and $\det V \det J = 8 \times 3/2 = 12$. In the second example, the first two estimates share a random coefficient with variance 4 and thus have covariance 4, while the third is independent of both.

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
