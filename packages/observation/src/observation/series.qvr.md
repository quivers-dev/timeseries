---
title: "Series noise"
description: "Log densities of residual series under AR(1), AR(p), ARMA(1,1), and Student noise, allowing missing samples and segment restarts."
---

How much evidence does a series of residuals carry when successive samples are correlated? A model that treats correlated residuals as independent overstates that evidence. This module scores the residuals $r_i = y_i - \mu_i$ of a series under noise models with serial correlation. Some samples may not have been observed, and the series may have breaks at which the noise starts afresh.

All of the models factor the density of a segment into one-step predictions,

$$p(r_1, \ldots, r_n) = \prod_i p(r_i \mid r_1, \ldots, r_{i-1}).$$

The module first treats the first-order autoregression, for which the factors have closed forms, and its extension to missing samples. It then states the interfaces for masked and conditional scoring, and it gives a Student law for models that expose their prediction errors. [`observation.series.arma`](series/arma.qvr.md) adds autoregressions of higher order and the ARMA(1,1) process.

## First-order autoregression

In a first-order autoregression, or AR(1) process, each residual is a multiple of the previous one plus an independent innovation,

$$r_i = \rho\, r_{i-1} + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2), \quad |\rho| < 1.$$

The process is stationary, with variance $\sigma^2/(1 - \rho^2)$, when its first residual has that variance. The factors are thus

$$r_i \sim \begin{cases} \mathcal{N}\big(0,\ \sigma^2/(1 - \rho^2)\big) & i \text{ starts a segment}\\ \mathcal{N}(\rho\, r_{i-1},\ \sigma^2) & \text{otherwise.}\end{cases}$$

`gaussian_ar1_log_scores` returns the log of each factor as a vector, for a series in which every sample is observed. The argument `predecessor` gives the row that precedes each row, as computed by [`layout`](https://github.com/quivers-dev/timeseries/blob/main/packages/timecourse/src/timecourse/series.qvr.md#segments-and-predecessors), and `first` marks the rows that start a segment. The predecessor of a starting row is not used, so it may be the row itself. The function checks nothing: `innovation_sd` must be positive and `rho` must lie strictly inside $(-1, 1)$.

The same block defines two helpers that the rest of the module uses. `normal(value, mean, sd)` is the log density of $\mathcal{N}(\text{mean}, \text{sd}^2)$ at `value`, and `positive_sd` holds exactly when its argument is finite and greater than zero.

```qvr
import observation as O
import std.data as D
import std.math as Math

export define normal(value : Real, mean : Real, sd : Real) : Real !{} =
    let z = (value - mean) / sd
    return -0.9189385332046727 - log(sd) - 0.5 * z * z

export define positive_sd(sd : Real) : Bool !{} =
    let valid <- Math.finite(sd)
    return valid && sd > 0.0

# Vector form for observed samples. The predecessor of a segment's first
# element can name that element itself. Supply a positive innovation scale
# and a coefficient strictly within (-1, 1).
export define gaussian_ar1_log_scores[n : Nat](
    response : Real[Fin n], mean : Real[Fin n],
    predecessor : Int[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real,
) : Real[Fin n] !{} =
    let residual = response - mean
    let initial = sqrt(1.0 - rho * rho)
    let delta = residual - rho * residual[predecessor]
    let innovation = select(first, initial * residual, delta)
    let z = innovation / innovation_sd
    return -0.9189385332046727 - log(innovation_sd) - 0.5 * z * z + select(first, log(initial), 0.0)
```

## Missing samples

Dropping a missing sample and treating its neighbors as adjacent would misstate the correlation between them. The missing residual is instead integrated out. Let the prediction for sample $i$ be $\mathcal{N}(m_i, V_i)$. After an observed residual, the next prediction is

$$m_{i+1} = \rho\, r_i, \qquad V_{i+1} = \sigma^2,$$

and after a missing one it is

$$m_{i+1} = \rho\, m_i, \qquad V_{i+1} = \sigma^2 + \rho^2 V_i.$$

Only observed samples contribute a factor. As a gap grows, the prediction approaches the stationary law, and the samples on its two sides become nearly independent.

`gaussian_ar1` carries the prediction $(m_i, V_i)$ and the running score along the series in a `fold` whose step is `ar1_step`. It takes the responses and their means as vectors, with the masks `observed` and `first` described in the next section, and it returns the total log density. Since callers need only the total, the fold keeps the final state alone; a `scan` with the same step would give the score of every prefix and the prediction for every sample. The first sample starts a segment whether or not `first` is set there, because the fold begins from the stationary prediction. A row with `first` set restarts from that prediction even when the row itself is missing.

The function reports `InvalidParameters` unless `innovation_sd` is positive and finite, $|\rho| < 1$ and the stationary variance is finite. It then reports `InvalidObservation` if an observed response or its mean is infinite or not a number. The values at unobserved positions do not enter the score, so they may be anything, including NaN. A series with no samples scores zero. `gaussian_iid` is the case $\rho = 0$ with every row starting a segment, and `gaussian_innovation(error, sd)` is the centered normal log density that these functions pass to the fold.

```qvr
record Ar1State {position : Int, mean : Real, variance : Real, score : Real}

define ar1_step(state : Ar1State, residual : Real, observed : Bool, first : Bool, innovation : Real, rho : Real, stationary : Real, density : Real * Real -> Real !{}) : Ar1State !{} =
    let mean = select(first, 0.0, state.mean)
    let variance = select(first, stationary, state.variance)
    if observed then
        let term <- density(residual - mean, sqrt(variance))
        return {position = state.position + 1, mean = rho * residual, variance = innovation, score = state.score + term}
    else
        return {position = state.position + 1, mean = rho * mean, variance = innovation + rho * rho * variance, score = state.score}

define ar1_score[n : Nat](residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real, density : Real * Real -> Real !{}) : Real !{} =
    let innovation = innovation_sd * innovation_sd
    let stationary = innovation / (1.0 - rho * rho)
    let initial : Ar1State = {position = 0, mean = 0.0, variance = stationary, score = 0.0}
    let final <- fold(residual, initial, s -> r -> ar1_step(s, r, observed[s.position], first[s.position], innovation, rho, stationary, density))
    return final.score

define valid_ar1(innovation_sd : Real, rho : Real) : Bool !{} =
    let scale_ok <- positive_sd(innovation_sd)
    let variance = innovation_sd * innovation_sd
    if scale_ok && variance > 0.0 && abs(rho) < 1.0 then
        positive_sd(variance / (1.0 - rho * rho))
    else
        return false

export define gaussian_innovation(error : Real, sd : Real) : Real !{} =
    normal(error, 0.0, sd)

# A missing row advances the process and integrates over that sample, retaining
# the later correlation. A row with first set restarts from the stationary law.
export define gaussian_ar1[n : Nat](
    response : Real[Fin n], mean : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n],
    innovation_sd : Real, rho : Real,
) : D.Result[O.Problem, Real] !{} =
    let valid <- valid_ar1(innovation_sd, rho)
    if valid then
        let bound <- Math.inf()
        let unusable = sum(select(observed, select(abs(response) < bound && abs(mean) < bound, 0, 1), 0))
        if unusable > 0 then
            return D.Err(O.InvalidObservation)
        else
            let residual = select(observed, response - mean, 0.0)
            let score <- ar1_score[n](residual, observed, first, innovation_sd, rho, gaussian_innovation)
            return D.Ok(score)
    else
        return D.Err(O.InvalidParameters)

export define gaussian_iid[n : Nat](
    response : Real[Fin n], mean : Real[Fin n], observed : Bool[Fin n], sd : Real,
) : D.Result[O.Problem, Real] !{} =
    let first = for i : Fin n. true
    gaussian_ar1[n](response, mean, observed, first, sd, 0.0)
```

## The series noise interface

A regression model can be fit with any of these noise models, so it is useful to state what they have in common. A `SeriesNoise` module has a type of parameters, a check that the parameters are valid, and a log density for residuals given two masks. The mask `observed[i]` says whether sample $i$ was recorded, and `first[i]` says whether it starts a segment. `log_density` returns a real and performs no check of its own, so a caller should confirm `valid` before computing a density.

A density for each mask could describe an unrelated law for each pattern of missing values. Conditional prediction requires a stronger contract. `ConditionalSeriesNoise` extends `SeriesNoise` with the joint conditional log density of the held-out residuals given the conditioning residuals, for disjoint masks and valid parameters. If the masked densities are marginals of one joint law, then the log density under the union of the two masks minus the log density under the conditioning mask is that conditional score. `conditional_from_marginals` computes this difference for models with the property, and it is the caller of that function who asserts the property.

`Iid` takes the standard deviation as its parameter and ignores `first`, and its conditional density is the density of the held-out samples alone. `Ar1` takes `innovation_sd` and `rho` and scores through the fold of the previous section. Both also implement `Innovations`, as do the companion filters of [`observation.series.arma`](series/arma.qvr.md). This interface passes each prediction error $r_i - m_i$ and its standard deviation $\sqrt{V_i}$ to a density that the caller provides. The Student model uses this operation to replace the Gaussian innovations.

```qvr
export signature SeriesNoise
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{}

export signature ConditionalSeriesNoise
    include SeriesNoise
    define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{}

#! The log-density ratio for two masks that select marginals of one joint law.
export define conditional_from_marginals[n : Nat](
    residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n],
    marginal_log_density : Real[Fin n] * Bool[Fin n] -> Real !{},
) : Real !{} =
    let together = for i : Fin n. conditioning[i] || held_out[i]
    let joint <- marginal_log_density(select(together, residual, 0.0), together)
    let given <- marginal_log_density(select(conditioning, residual, 0.0), conditioning)
    return joint - given

export signature Innovations
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{}

export module Iid
    export family Parameters : Type = Real

    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        let present = select(observed, residual, 0.0)
        let z = present / p
        return sum(select(observed, -0.9189385332046727 - log(p) - 0.5 * z * z, 0.0))

    export define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        log_density[n](p, residual, held_out, first)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let present = select(observed, residual, 0.0)
        let values <- traverse(present, r -> density(r, p))
        return sum(select(observed, values, 0.0))

export module Ar1
    export family Parameters : Type = {innovation_sd : Real, rho : Real}

    export define valid(p : Parameters) : Bool !{} =
        valid_ar1(p.innovation_sd, p.rho)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        ar1_score[n](residual, observed, first, p.innovation_sd, p.rho, gaussian_innovation)

    export define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        conditional_from_marginals[n](residual, conditioning, held_out, marginal)
    where
        define marginal(values : Real[Fin n], mask : Bool[Fin n]) : Real !{} =
            log_density[n](p, values, mask, first)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        ar1_score[n](residual, observed, first, p.innovation_sd, p.rho, density)
```

## Student innovations

Artifacts give recordings more extreme values than a normal law allows. `Student(E)` takes the prediction errors $e_i = r_i - m_i$ and scales $s_i = \sqrt{V_i}$ of a base model `E` and gives each standardized error a Student law with $\nu$ degrees of freedom,

$$\log p(r) = \sum_{i\ \text{observed}} \big[\log t_\nu(e_i / s_i) - \log s_i\big].$$

Its parameters are valid when those of the base model are and $\nu$ is positive and finite. As $\nu$ grows, the score approaches that of the base model. For any fixed pattern of missing samples, the prediction errors are a triangular transformation of the observed residuals, so the score is a normalized density. For a fully observed AR(1) series, it is the density of the process with Student innovations, started from a Student law with the stationary scale.

With missing samples, the predictions are still those of the Gaussian base model. For a Student AR(1) process, the law obtained by propagating across a gap is not the one that this recursion assumes, and so the masked densities are not marginals of one joint law. Thus `Student` implements the masked scoring interface `SeriesNoise` alone, and conditional scoring would require a separate computation.

The quantity $s_i$ is the scale of the Student law. The standard deviation of the error is $s_i \sqrt{\nu/(\nu - 2)}$ for $\nu > 2$ and is infinite or undefined otherwise.

The block below defines the normalizing constant and the functor. Above $\nu = 10^5$ the constant is evaluated by the expansion $-\tfrac12\log 2\pi - 1/(4\nu)$ in place of a difference of two large log-gamma values.

```qvr
define student_constant(df : Real) : Real !{} =
    if df > 100000.0 then
        return -0.9189385332046727 - 0.25 / df
    else
        return lgamma((df + 1.0) / 2.0) - lgamma(df / 2.0) - 0.5 * log(3.141592653589793 * df)

export module Student(E : Innovations)
    export family Parameters : Type = {base : E.Parameters, df : Real}

    export define valid(p : Parameters) : Bool !{} =
        let base_ok <- E.valid(p.base)
        let df_ok <- positive_sd(p.df)
        return base_ok && df_ok

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        E.score_innovations[n](p.base, residual, observed, first, student_score)
    where
        define student_score(error : Real, sd : Real) : Real !{} =
            let constant <- student_constant(p.df)
            let z = error / sd
            return constant - log(sd) - 0.5 * (p.df + 1.0) * log1p(z * z / p.df)
```

## Tests

For $\rho = 1/2$ and $\sigma = 1$, take residuals $2$ and $1/2$ separated by a missing sample. The first has mean $0$ and the stationary variance $4/3$. The second is predicted from two steps before, with mean $\rho^2 \cdot 2 = 1/2$ and variance $1 + \rho^2 = 5/4$. The response at the missing position is not a number, and the score is finite all the same.

The block below checks this case and the following ones, each to within $10^{-12}$ unless stated. The vector scores of three residuals in two segments are compared with their closed forms. Two independent residuals with standard deviation 2 are summed while a missing one is skipped. Invalid parameters are reported before an invalid observed value, an infinite mean is an invalid observation, and an empty series scores zero. `Iid` and `Ar1` give the same values when called through the `SeriesNoise` signature. The last test compares `Student(Ar1)` at $\nu = 10^8$ with the Gaussian score to within $10^{-6}$. This test supports the limit claim, and it evaluates the constant through the large-$\nu$ expansion only. No test in this module evaluates the Student density at moderate $\nu$.

```qvr
define ar_mask() : Bool !{} =
    let undefined <- Math.nan()
    let result <- gaussian_ar1[3]([2.0, undefined, 0.5], [0.0, 0.0, 0.0], [true, false, true], [true, false, false], 1.0, 0.5)
    let a <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let b <- normal(0.5, 0.5, sqrt(1.25))
    case result
        D.Ok(value) =>
            return abs(value - a - b) < 1e-12
        D.Err(_) =>
            return false

define vector_ar_example() : Bool !{} =
    let values <- gaussian_ar1_log_scores[3]([0.0, 1.0, 1.0], [0.0, 0.0, 0.0], [0, 0, 2], [true, false, true], 1.0, 0.5)
    return abs(values[0] + 1.062779569430563) < 1e-12 && abs(values[1] + 1.4189385332046727) < 1e-12 && abs(values[2] + 1.437779569430563) < 1e-12

test "vector AR scores reset their stationary term at each segment" [numbers=float64] =
    expect vector_ar_example()

test "a missing sample is marginalized during AR propagation" [numbers=float64] =
    expect ar_mask()

define independent_rows() : Bool !{} =
    let result <- gaussian_iid[3]([1.0, 0.0, 1.0], [0.0, 5.0, 1.0], [true, false, true], 2.0)
    case result
        D.Ok(value) =>
            return abs(value + 3.349171427529236) < 1e-12
        D.Err(_) =>
            return false

test "independent residuals sum their normal scores and skip a missing sample" [numbers=float64] =
    expect independent_rows()

define problem_of(result : D.Result[O.Problem, Real]) : Int !{} =
    case result
        D.Ok(_) =>
            return 0
        D.Err(O.InvalidParameters) =>
            return 1
        D.Err(O.InvalidObservation) =>
            return 2
        D.Err(O.NoAlternatives) =>
            return 3

define gaussian_problems() : Bool !{} =
    let undefined <- Math.nan()
    let infinity <- Math.inf()
    let parameters_first <- gaussian_ar1[2]([undefined, 0.0], [0.0, 0.0], [true, true], [true, false], 1.0, 1.0)
    let zero_scale <- gaussian_iid[1]([0.0], [0.0], [true], 0.0)
    let bad_value <- gaussian_ar1[2]([0.0, undefined], [0.0, 0.0], [true, true], [true, false], 1.0, 0.5)
    let bad_mean <- gaussian_ar1[2]([0.0, 0.0], [infinity, 0.0], [true, true], [true, false], 1.0, 0.5)
    let empty <- gaussian_ar1[0]([], [], [], [], 1.0, 0.5)
    let a <- problem_of(parameters_first)
    let b <- problem_of(zero_scale)
    let c <- problem_of(bad_value)
    let d <- problem_of(bad_mean)
    case empty
        D.Ok(value) =>
            return a == 1 && b == 1 && c == 2 && d == 2 && value == 0.0
        D.Err(_) =>
            return false

test "parameters are checked before observed values, and an empty series scores zero" [numbers=float64] =
    expect gaussian_problems()

define score[n : Nat](module E : SeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
    E.log_density[n](p, residual, observed, first)

define noise_instances() : Bool !{} =
    let iid <- score[3](Iid, 2.0, [1.0, 5.0, 0.0], [true, false, true], [true, false, false])
    let p : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- score[3](Ar1, p, [0.0, 1.0, 1.0], [true, true, true], [true, false, true])
    let masked <- score[3](Ar1, p, [2.0, 5.0, 0.5], [true, false, true], [true, false, false])
    let before <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let after <- normal(0.5, 0.5, sqrt(1.25))
    return abs(iid + 3.349171427529236) < 1e-12 && abs(ar + 3.919497672065799) < 1e-12 && abs(masked - before - after) < 1e-12

test "the series noise interface preserves stationary starts and missing samples" [numbers=float64] =
    expect noise_instances()

module StudentAr1 = Student(Ar1)

define student_limit() : Bool !{} =
    let residual = [2.0, 6.0, 0.5, -0.5]
    let observed = [true, false, true, true]
    let first = [true, false, false, true]
    let ar1 : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let student : StudentAr1.Parameters = {base = ar1, df = 100000000.0}
    let expected <- score[4](Ar1, ar1, residual, observed, first)
    let robust <- score[4](StudentAr1, student, residual, observed, first)
    return abs(robust - expected) < 1e-6

test "the large-df Student score converges to the Gaussian one" [numbers=float64] =
    expect student_limit()
```
