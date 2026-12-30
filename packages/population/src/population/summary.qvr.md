---
title: "Combining estimates with known variances"
description: "Precision-weighted random-effects summaries, partial pooling of participant estimates, generalized least squares, and the restricted log likelihood."
---

Participants rarely contribute equally precise estimates, since some provide more data or less noisy data than others, and an estimate for the population must weight them accordingly. This module combines estimates whose sampling variances are known, or are treated as known, first for one estimate per participant and then for several estimates that share random effects.

The module also states both models as programs. The section on generalized least squares defines `fixed_law`, the model of estimates that share random effects, whose weight at the fitted coefficients enters the restricted log density that `fit_fixed` returns. The section on the hierarchy defines `random_effects` and `pooled_law`, the model of one estimate per participant, and checks `subject_mean` and `summary` against the weights of those two programs.

## Random effects and partial pooling

Let $b_i$ be the estimate for participant $i$, with sampling variance $v_i$ around that participant's own effect $\theta_i$, and let the effects vary in the population with mean $\mu$ and variance $\tau^2$:

$$b_i \mid \theta_i \sim \mathcal{N}(\theta_i, v_i), \qquad \theta_i \sim \mathcal{N}(\mu, \tau^2).$$

Integrating over $\theta_i$ gives $b_i \sim \mathcal{N}(\mu, v_i + \tau^2)$. For a given $\tau^2$, `summary` returns the estimate of $\mu$ that weights each participant by the precision of this marginal law, together with the variance of that estimate,

$$\hat\mu = \frac{\sum_i w_i b_i}{\sum_i w_i}, \qquad \operatorname{Var}(\hat\mu) = \frac{1}{\sum_i w_i}, \qquad w_i = \frac{1}{v_i + \tau^2}.$$

With $\tau^2 = 0$, every participant is assumed to have the same effect, and the weights are the inverse sampling variances. As $\tau^2$ grows relative to the $v_i$, the weights approach equality and $\hat\mu$ approaches the unweighted mean.

`subject_mean` gives the posterior mean of one participant's effect given that participant's estimate and the population parameters,

$$\operatorname{E}[\theta_i \mid b_i] = \mu + \frac{\tau^2}{v_i + \tau^2}\,(b_i - \mu),$$

which moves an imprecise estimate toward the population mean more than it moves a precise one.

The block below defines the record `Summary`, which holds $\hat\mu$ as `mean` and $\operatorname{Var}(\hat\mu)$ as `variance`, and the two functions. The argument `between_variance` is the variance $\tau^2$ itself, on the same scale as the sampling variances.

Both functions have the empty effect row and check nothing. Each $v_i + \tau^2$ must be positive, and `summary` needs at least one participant, since the total weight of an empty array is zero.

```qvr
import std.weights as weights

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

The same block declares `FixedFit`, the record that `fit_fixed` returns in the next section. Its fields are the coefficient estimates, their covariance, the residual quadratic form $(y - X\hat\beta)^{\mathsf T} V^{-1} (y - X\hat\beta)$, and the restricted log density. The static dimensions `Measure`, `RandomEffect` and `FixedEffect` are $n$, the number of random coefficients, and $p$, and the type checker establishes that the arrays agree on them.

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

which is the restricted log likelihood up to a constant that depends only on $X$. That likelihood is due to [Patterson and Thompson (1971, §4, Eq. 13, p. 548, with the residual form of its quadratic term at Eq. 47, p. 551)](https://doi.org/10.1093/biomet/58.3.545), who call the method modified maximum likelihood, and its description here as a density under a flat prior is not taken from their paper.

The term $\log\det J$ accounts for the degrees of freedom spent on estimating $\beta$, which the ordinary likelihood evaluated at $\hat\beta$ ignores. Because the value changes with the scaling of $X$, it can compare models that differ in $V$ and share $X$, but it cannot compare models with different $X$.

`fit_fixed` whitens $X$ and $y$ by the Cholesky factor of $V$, so that $J$ and the residual quadratic form are an ordinary cross-product and a sum of squares. It reads $\log\det J$ from the diagonal of the Cholesky factor of $J$. The matrix $V$ must be positive definite and the columns of $X$ linearly independent, and the function checks neither condition.

The remaining terms come from the program `fixed_law`, which observes $y$ under the multivariate normal law with mean $X\beta$ and covariance $V$ at given coefficients. The private function `fixed_run` handles its `score` effect with `weigh` of `std.weights`, and the weight at $\hat\beta$ is the ordinary Gaussian log density $-\tfrac12\big[n \log 2\pi + \log\det V + (y-X\hat\beta)^{\mathsf T} V^{-1}(y-X\hat\beta)\big]$. `fit_fixed` adds $\tfrac p2 \log 2\pi - \tfrac12 \log\det J$ to this weight, which gives the restricted log density above. The constant `1.8378770664093453` in the code is $\log 2\pi$.

### Examples

In the first example, three estimates $1, 2, 3$ with variance 2 and a single mean have $\hat\beta = 2$ with variance $2/3$, residual quadratic form $1$, and $\det V \det J = 8 \times 3/2 = 12$. In the second, the first two estimates share a random coefficient with variance 4 and thus have covariance 4, while the third loads on a different coefficient with variance 9 and is independent of both.

The block below declares `Participant`, the one-element object over which `fixed_law` is typed, and then the program, of type `Participant -> Real 1`, the private function `fixed_run`, and `fit_fixed`. It then tests both examples to within $10^{-14}$. The first test compares the estimate, its variance, the residual quadratic form and the restricted log density with these values, and the second compares every entry of $V$ with $5, 5, 10$ on the diagonal, $4$ between the first two estimates and zero elsewhere.

```qvr
object Participant : FinSet 1

program fixed_law[Measure : Nat, FixedEffect : Nat](measurements : Real[Fin Measure], design : Real[Fin Measure, Fin FixedEffect], coefficients : Real[Fin FixedEffect], marginal : Real[Fin Measure, Fin Measure]) : Participant -> Real 1
    let center = matmul(design, coefficients)
    observe measurements <- MultivariateNormal(loc=center, covariance_matrix=marginal)
    return measurements

export fixed_law

define fixed_run[Measure : Nat, FixedEffect : Nat](measurements : Real[Fin Measure], design : Real[Fin Measure, Fin FixedEffect], coefficients : Real[Fin FixedEffect], marginal : Real[Fin Measure, Fin Measure]) : Real[Fin Measure] * LogWeight !{} =
    handle score with weights.weigh in
        fixed_law[Measure, FixedEffect](measurements, design, coefficients, marginal)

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
    let det_information = 2.0 * sum(log(diagonal(information_factor)))
    let run <- fixed_run[Measure, FixedEffect](measurements, design, coefficients, marginal)
    let score = weight_value(run[1]) + 0.5 * real(length(coefficients)) * 1.8378770664093453 - 0.5 * det_information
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

## The hierarchy as a program

The program `random_effects` states the two lines of the hierarchy at the top of this module as a plate over participants: each participant's effect is observed under the population law, and that participant's estimate is observed around the effect. Since the effects are arguments, the weight of the program is the joint log density of the effects and the estimates, whose maximum over one participant's effect is at `subject_mean`.

Integrating each effect out leaves $b_i \sim \mathcal{N}(\mu, v_i + \tau^2)$, independently over participants. The plate `pooled_law` states that marginal law directly, and `pooled_log_density` returns its weight. This log density is a quadratic in $\mu$ whose peak is the `summary` mean and whose curvature is the inverse of the `summary` variance.

The block below defines the two programs, each of type `Subject -> Real 1`, their handled runs `joint_run` and `pooled_run`, which are private, and `pooled_log_density`. Both programs take variances and pass their square roots to `Normal` as scales. `random_effects` thus requires $\tau^2$ and each $v_i$ to be positive, while `pooled_law` requires only that each $v_i + \tau^2$ be positive, and neither program checks its requirement.

```qvr

program random_effects[Subject : Nat](estimates : Real[Fin Subject], variance : Real[Fin Subject], effect : Real[Fin Subject], population_mean : Real, between_variance : Real) : Subject -> Real 1
    let spread = sqrt(between_variance)
    let noise = sqrt(variance)
    observe effect : Subject <- Normal(loc=population_mean, scale=spread)
    observe estimates : Subject <- Normal(loc=effect, scale=noise)
    return effect

export random_effects

program pooled_law[Subject : Nat](estimates : Real[Fin Subject], variance : Real[Fin Subject], population_mean : Real, between_variance : Real) : Subject -> Real 1
    let spread = sqrt(variance + between_variance)
    observe estimates : Subject <- Normal(loc=population_mean, scale=spread)
    return estimates

export pooled_law

define joint_run[Subject : Nat](estimates : Real[Fin Subject], variance : Real[Fin Subject], effect : Real[Fin Subject], population_mean : Real, between_variance : Real) : Real[Fin Subject] * LogWeight !{} =
    handle score with weights.weigh in
        random_effects[Subject](estimates, variance, effect, population_mean, between_variance)

define pooled_run[Subject : Nat](estimates : Real[Fin Subject], variance : Real[Fin Subject], population_mean : Real, between_variance : Real) : Real[Fin Subject] * LogWeight !{} =
    handle score with weights.weigh in
        pooled_law[Subject](estimates, variance, population_mean, between_variance)

export define pooled_log_density[Subject : Nat](estimates : Real[Fin Subject], variance : Real[Fin Subject], population_mean : Real, between_variance : Real) : Real !{} =
    let run <- pooled_run[Subject](estimates, variance, population_mean, between_variance)
    return weight_value(run[1])
```

The next block checks these statements on listed values, with three properties and two tests. The properties compare log densities to within $10^{-10}$ relative to one plus the magnitude of the reference. The first property shifts one participant's effect by the same amount to either side of `subject_mean` and checks, at 162 assignments, that the joint density is equal at the two points and no greater there than at `subject_mean`.

The second property checks the pooled density of three participants against the `summary` estimate and variance at 12 assignments. It expects the density to be equal at $\hat\mu \pm h$, and lower than at $\hat\mu$ by $h^2 / 2\operatorname{Var}(\hat\mu)$.

The third property checks that the plate is the hierarchy with the effect integrated out. By Bayes' rule, the joint density of `random_effects` minus the Gaussian posterior density of the effect, with mean `subject_mean` and variance $v\tau^2/(v + \tau^2)$, equals the weight of `pooled_law`, and the property compares the two at 48 assignments, which include three values of the effect.

The first test compares the pooled density of estimates 2 and 4 with variances 1 and 3, at $\mu = 1$ and $\tau^2 = 1$, with the sum of the two normal log densities of variances 2 and 4, to within $10^{-12}$. The last test compares `fit_fixed`, for three estimates under an intercept and a slope with the covariance of the second example above, with the dense formulas computed with explicit inverses. It checks $\hat\beta$, the covariance of $\hat\beta$, the residual quadratic form and the restricted log density, each to within $10^{-12}$, relative for the last two.

```qvr
define posterior_mode(estimate : Real, variance : Real, population_mean : Real, between_variance : Real, shift : Real) : Bool !{} =
    let center <- subject_mean(estimate, variance, population_mean, between_variance)
    let above <- joint_run[1]([estimate], [variance], [center + shift], population_mean, between_variance)
    let below <- joint_run[1]([estimate], [variance], [center - shift], population_mean, between_variance)
    let peak <- joint_run[1]([estimate], [variance], [center], population_mean, between_variance)
    return abs(weight_value(above[1]) - weight_value(below[1])) <= 1e-10 * (1.0 + abs(weight_value(peak[1]))) && weight_value(peak[1]) >= weight_value(above[1])

property "the posterior mean of an effect is the peak of the joint density" [numbers=float64] forall (estimate : Real in [-3, 0, 4], variance : Real in [1/2, 1, 3], population_mean : Real in [-1, 2], between_variance : Real in [1/4, 1, 9], shift : Real in [1/10, 1, 5]) =
    expect posterior_mode(estimate, variance, population_mean, between_variance, shift)

define pooled_peak(between_variance : Real, shift : Real) : Bool !{} =
    let estimates = [2.0, 4.0, -1.0]
    let variance = [1.0, 3.0, 1.0 / 2.0]
    let combined <- summary[3](estimates, variance, between_variance)
    let peak <- pooled_log_density[3](estimates, variance, combined.mean, between_variance)
    let above <- pooled_log_density[3](estimates, variance, combined.mean + shift, between_variance)
    let below <- pooled_log_density[3](estimates, variance, combined.mean - shift, between_variance)
    let drop = shift * shift / (2.0 * combined.variance)
    return abs(above - below) <= 1e-10 * (1.0 + abs(peak)) && abs(peak - above - drop) <= 1e-10 * (1.0 + abs(peak))

property "the pooled plate peaks at the summary estimate with the summary variance" [numbers=float64] forall (between_variance : Real in [0, 1/4, 2, 50], shift : Real in [1/10, 1, 3]) =
    expect pooled_peak(between_variance, shift)

define marginal_by_bayes(estimate : Real, variance : Real, population_mean : Real, between_variance : Real, effect : Real) : Bool !{} =
    let joint <- joint_run[1]([estimate], [variance], [effect], population_mean, between_variance)
    let marginal <- pooled_log_density[1]([estimate], [variance], population_mean, between_variance)
    let center <- subject_mean(estimate, variance, population_mean, between_variance)
    let spread = variance * between_variance / (variance + between_variance)
    let posterior = -0.5 * (1.8378770664093453 + log(spread) + (effect - center) * (effect - center) / spread)
    return abs(weight_value(joint[1]) - posterior - marginal) <= 1e-10 * (1.0 + abs(marginal))

property "the pooled plate is the hierarchy with the effect integrated out" [numbers=float64] forall (estimate : Real in [-3, 4], variance : Real in [1/2, 3], population_mean : Real in [-1, 2], between_variance : Real in [1/4, 9], effect : Real in [-2, 0, 5]) =
    expect marginal_by_bayes(estimate, variance, population_mean, between_variance, effect)

define pooled_marginal() : Bool !{} =
    let pooled_value <- pooled_log_density[2]([2.0, 4.0], [1.0, 3.0], 1.0, 1.0)
    let expected = -1.8378770664093453 - 0.5 * log(2.0) - 0.25 - 0.5 * log(4.0) - 9.0 / 8.0
    return abs(pooled_value - expected) < 1e-12

test "integrating each effect leaves the estimates normal with the summed variance" [numbers=float64] =
    expect pooled_marginal()

define restricted_from_weight() : Bool !{} =
    let measurements = [1.0, 2.0, 3.0]
    let design = [[1.0, 0.0], [1.0, 1.0], [1.0, 3.0]]
    let marginal <- marginal_covariance[3, 2]([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]], [[2.0, 0.0], [0.0, 3.0]])
    let fit <- fit_fixed[3, 2](measurements, design, marginal)
    let precision = inverse(marginal)
    let information = matmul(matmul(transpose(design), precision), design)
    let coefficients = matmul(inverse(information), matmul(matmul(transpose(design), precision), measurements))
    let errors = measurements - matmul(design, coefficients)
    let quadratic = sum(errors * matmul(precision, errors))
    let expected = -0.5 * (1.8378770664093453 + logdet_pd(marginal) + logdet_pd(information) + quadratic)
    let covariance = inverse(information)
    return abs(fit.restricted_log_density - expected) < 1e-12 * (1.0 + abs(expected)) && abs(fit.residual_quadratic - quadratic) < 1e-12 * (1.0 + quadratic) && sum(abs(fit.estimates - coefficients)) < 1e-12 && sum(sum(abs(fit.covariance - covariance))) < 1e-12

test "the restricted density agrees with the dense generalized least-squares formula" [numbers=float64] =
    expect restricted_from_weight()
```

## References

- Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block information when block sizes are unequal. *Biometrika*, 58(3), 545–554. [doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545)
