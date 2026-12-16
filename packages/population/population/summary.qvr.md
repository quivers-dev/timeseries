# Combining estimates with known variances

Let $b_i$ be a participant estimate with sampling variance $v_i$.
If the population has mean $\mu$ and variance $\tau^2$, the marginal
variance of $b_i$ is $v_i+\tau^2$. The estimate of $\mu$ for fixed
$\tau^2$ weights each $b_i$ by precision $w_i=1/(v_i+\tau^2)$. Its
variance is $1/\sum_i w_i$. At $\tau^2=0$, this recovers the fixed
population estimate from known variances.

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

Estimates 2 and 4 with variances 1 and 3 give summary mean 2.5 and variance
0.75 when the between-subject variance is zero. An individual estimate of
4 with unit variance and a population mean of 2 with unit variance gives
a conditional mean of 3.

```qvr
define pooling_example() : Bool !{} =
    let combined <- summary[2]([2.0, 4.0], [1.0, 3.0], 0.0)
    let subject <- subject_mean(4.0, 1.0, 2.0, 1.0)
    return abs(combined.mean - 2.5) < 1e-12 && abs(combined.variance - 0.75) < 1e-12 && subject == 3.0

test "known sampling variances determine the partial pooling weights" [numbers=float64] =
    expect pooling_example()
```

## Designs with shared random effects

Let $X$ and $Z$ be the design matrices for fixed and random effects.
Let the random coefficients have covariance $LL^\top$ and the sampling
errors have covariance $S$. Integrating over the random effects gives

$$
y \mid \beta \sim \operatorname{Normal}(X\beta,V),\qquad
V=S+(ZL)(ZL)^\top.
$$

The same operator covers participant-level effects, paired measurements,
and any other design in which measurements load on shared coefficients.
Sampling errors and random coefficients are independent. The rows of
$X$, $Z$, and $S$ index the same measurements.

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

For given $V$, write $J=X^\top V^{-1}X$ and let $\widehat\beta$
be the generalized least-squares estimate. Completing the square in
$\beta$ gives the integrated log density

$$
-\tfrac12\left[
    (n-p)\log(2\pi)+\log|V|+\log|J|
    +(y-X\widehat\beta)^\top V^{-1}(y-X\widehat\beta)
\right].
$$

The measure for integration is Lebesgue measure in the declared
coefficient coordinates. Compare these scores across covariance models
with the same fixed-effect design. The calculation assumes a positive
definite $V$ and independent columns of $X$.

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
