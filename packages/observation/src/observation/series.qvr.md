---
title: "Series noise"
description: "Log densities of residual series under AR(1), AR(p), ARMA(1,1), and Student noise, allowing missing samples and segment restarts."
---

A series of residuals provides less evidence when successive samples are correlated. A model that treats correlated residuals as independent overstates that evidence. This module scores the residuals $r_i = y_i - \mu_i$ of a series under noise models with serial correlation. Some samples may not have been observed, and the series may have breaks at which the noise starts afresh.

All of the models factor the density of a segment into one-step predictions,

$$p(r_1, \ldots, r_n) = \prod_i p(r_i \mid r_1, \ldots, r_{i-1}).$$

The module first treats the first-order autoregression, for which the factors have closed forms, and its extension to missing samples. It states that model as the module `Ar1`, which implements the two signatures of the interface, one for the law of a series and one for its one-step predictions.

Those signatures and the independent Gaussian model are stated in [`observation.series.interface`](series/interface.qvr.md), and a Student law around the one-step predictions of a Gaussian model is given in [`observation.series.student`](series/student.qvr.md). This module exports both again, so that one import of `observation.series` reaches every name. [`observation.series.arma`](series/arma.qvr.md) adds autoregressions of higher order and the ARMA(1,1) process.

## First-order autoregression

In a first-order autoregression, or AR(1) process, each residual is a multiple of the previous one plus an independent innovation,

$$r_i = \rho\, r_{i-1} + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2), \quad |\rho| < 1.$$

The process is stationary, with variance $\sigma^2/(1 - \rho^2)$, when its first residual has that variance. The factors are thus

$$r_i \sim \begin{cases} \mathcal{N}\big(0,\ \sigma^2/(1 - \rho^2)\big) & i \text{ starts a segment}\\ \mathcal{N}(\rho\, r_{i-1},\ \sigma^2) & \text{otherwise.}\end{cases}$$

`gaussian_ar1_log_scores` returns the log of each factor as a vector, for a series in which every sample is observed, and it evaluates each factor with the `Normal` family. The argument `predecessor` gives the row that precedes each row, as computed by [`layout`](../../../timecourse/src/timecourse/series.qvr.md#segments-and-predecessors), and `first` marks the rows that start a segment. The predecessor of a starting row is not used, so it may be the row itself. The function checks nothing: `innovation_sd` must be positive and `rho` must lie strictly inside $(-1, 1)$.

The rest of the module uses two helpers. The same block defines `normal(value, mean, sd)`, the log density of $\mathcal{N}(\text{mean}, \text{sd}^2)$ at `value` in closed form, with which the tests compute their expected values. The interface module defines `positive_sd`, which holds exactly when its argument is finite and greater than zero.

```qvr
import observation as O
export import observation.series.interface
export import observation.series.student
import std.data as D
import std.math as Math
import std.statespace as SS
open observation.series.interface
open observation.series.student

export define normal(value : Real, mean : Real, sd : Real) : Real !{} =
    let z = (value - mean) / sd
    return -0.9189385332046727 - log(sd) - 0.5 * z * z

# Vector form for observed samples. The predecessor of a segment's first
# element can name that element itself. Supply a positive innovation scale
# and a coefficient strictly within (-1, 1).
export define gaussian_ar1_log_scores[n : Nat](
    response : Real[Fin n], mean : Real[Fin n],
    predecessor : Int[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real,
) : Real[Fin n] !{} =
    let residual = response - mean
    let center = select(first, 0.0, rho * residual[predecessor])
    let spread = select(first, innovation_sd / sqrt(1.0 - rho * rho), innovation_sd)
    return for i : Fin n. weight_value(log_prob(Normal(loc=center[i], scale=spread[i]), residual[i]))
```

## The autoregression as a marginalized chain

The same law is a Gaussian chain over latent residuals, and the module scores it in that form. `ar1_cell` draws each latent residual from $\mathcal{N}(c\,x_{i-1}, s^2)$, where the entry for the sample gives the coefficient $c$, the spread $s$ and the weight of the observation. At a segment start $c = 0$ and $s$ is the stationary standard deviation, and otherwise $c = \rho$ and $s = \sigma$. The cell then observes the residual exactly, under a normal law of spread zero around the latent value, with weight one for a recorded sample and zero for a missing one.

The program `ar1_law` scans the cell over the entries. Marginalizing each latent value by a Gaussian message passes the prediction $(m_i, V_i)$ of the next section from sample to sample, and so the weight of `ar1_law` is the log density of the observed residuals with every missing one integrated out. `ar1_entries` builds the entries from the masks and the parameters, and it treats the first sample as a segment start whether or not `first` is set there.

The module `Ar1` implements the interface for this model. Its parameters are `innovation_sd` and `rho`, and its `valid`, which calls the private `valid_ar1`, holds when `innovation_sd` is positive and finite, $|\rho| < 1$ and the stationary variance is positive and finite. Its `law` runs `ar1_law` over the entries at valid parameters and `refused_law` at the others. Its `predictions` applies `kalman_predictions` of the interface to the same entries, taking the coefficient of each entry as the transition of a state with one coordinate and the squared spread as the variance of its noise.

```qvr
object Ar1Entry : Real 3
object Ar1Level : Real 1

# Entry columns: the coefficient on the previous level, the spread of the new
# level, and the weight of its observation (zero for a missing sample).
program ar1_cell(entry, previous) : Ar1Entry * Ar1Level -> Ar1Level
    let center = entry[0] * previous
    let spread = entry[1]
    let weight = entry[2]
    marginalize level : Ar1Level <- Normal(loc=center, scale=spread)
        observe residual <- Normal(loc=level, scale=0.0) [weights=weight]
    return level

define ar1_chain = scan(ar1_cell, init=start)

program ar1_law(start : Real[Fin 1]) : Ar1Entry -> Ar1Level
    let path <- apply ar1_chain [start]
    return start

export ar1_law

export define ar1_entries[n : Nat](observed : Bool[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real) : Real[Fin n, Fin 3] !{} =
    let stationary = innovation_sd / sqrt(1.0 - rho * rho)
    let restart = for i : Fin n. first[i] || int(i) == 0
    return for i : Fin n, j : Fin 3. select(j == 0, select(restart[i], 0.0, rho), select(j == 1, select(restart[i], stationary, innovation_sd), select(observed[i], 1.0, 0.0)))

define valid_ar1(innovation_sd : Real, rho : Real) : Bool !{} =
    let scale_ok <- positive_sd(innovation_sd)
    let variance = innovation_sd * innovation_sd
    if scale_ok && variance > 0.0 && abs(rho) < 1.0 then
        positive_sd(variance / (1.0 - rho * rho))
    else
        return false

export module Ar1
    export family Parameters : Type = {innovation_sd : Real, rho : Real}

    export define valid(p : Parameters) : Bool !{} =
        valid_ar1(p.innovation_sd, p.rho)

    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        let ok <- valid_ar1(p.innovation_sd, p.rho)
        if ok then
            let entries <- ar1_entries[n](observed, first, p.innovation_sd, p.rho)
            let present = for i : Fin n, j : Fin 1. select(observed[i], residual[i], 0.0)
            let level <- ar1_law(entries, [0.0], present)
            return residual
        else
            refused_law[n](residual)

    # The prediction recursion of the same entries: a restart moves by zero and
    # adds the stationary variance, any other sample moves by rho and adds the
    # innovation variance.
    export define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
        let entries <- ar1_entries[n](observed, first, p.innovation_sd, p.rho)
        let transitions = for t : Fin n, i : Fin 1, j : Fin 1. entries[t, 0]
        let noises = for t : Fin n, i : Fin 1, j : Fin 1. entries[t, 1] * entries[t, 1]
        kalman_predictions[1, n](transitions, noises, 0.0, select(observed, residual, 0.0), observed)
```

## Missing samples

Dropping a missing sample and treating its neighbors as adjacent would misstate the correlation between them. The missing residual is instead integrated out. Let the prediction for sample $i$ be $\mathcal{N}(m_i, V_i)$. After an observed residual, the next prediction is

$$m_{i+1} = \rho\, r_i, \qquad V_{i+1} = \sigma^2,$$

and after a missing one it is

$$m_{i+1} = \rho\, m_i, \qquad V_{i+1} = \sigma^2 + \rho^2 V_i.$$

Only observed samples contribute a factor. As a gap grows, the prediction approaches the stationary law, and the samples on its two sides become nearly independent.

`gaussian_ar1` takes the responses and their means as vectors, with the masks `observed` and `first` of the [interface](series/interface.qvr.md#the-law-of-a-series), and it returns the total log density. This total is `log_density` of `Ar1` at the residuals, that is, the weight of the marginalized chain, whose messages follow the recursion above. The first sample starts a segment whether or not `first` is set there, because the entries of the chain restart at the first position. A row with `first` set restarts from the stationary prediction even when the row itself is missing.

The function reports `InvalidParameters` unless `innovation_sd` is positive and finite, $|\rho| < 1$ and the stationary variance is finite. It then reports `InvalidObservation` if an observed response or its mean is infinite or not a number. The values at unobserved positions do not enter the score, so they may be anything, including NaN. A series with no samples scores zero.

`gaussian_iid` scores independent residuals with standard deviation `sd`, which is the case $\rho = 0$ with every row starting a segment. It makes the same two checks and returns `log_density` of `Iid`.

```qvr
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
            let p : Ar1.Parameters = {innovation_sd = innovation_sd, rho = rho}
            let score <- log_density[n](Ar1, p, select(observed, response - mean, 0.0), observed, first)
            return D.Ok(score)
    else
        return D.Err(O.InvalidParameters)

export define gaussian_iid[n : Nat](
    response : Real[Fin n], mean : Real[Fin n], observed : Bool[Fin n], sd : Real,
) : D.Result[O.Problem, Real] !{} =
    let valid <- valid_ar1(sd, 0.0)
    if valid then
        let bound <- Math.inf()
        let unusable = sum(select(observed, select(abs(response) < bound && abs(mean) < bound, 0, 1), 0))
        if unusable > 0 then
            return D.Err(O.InvalidObservation)
        else
            let score <- log_density[n](Iid, sd, select(observed, response - mean, 0.0), observed, observed)
            return D.Ok(score)
    else
        return D.Err(O.InvalidParameters)
```

## The series noise interface

`Ar1` implements `GaussianSeriesNoise` of [`observation.series.interface`](series/interface.qvr.md), and thus `SeriesNoise` as well. It is declared without an ascription, and the type checker establishes the implementation wherever `Ar1` is passed as a module argument, as in the tests below. Its `valid` applies the conditions that `gaussian_ar1` reports as `InvalidParameters`, since both call `valid_ar1`.

The masked densities of a Gaussian AR(1) process are marginals of one joint law, and so its conditional density is the difference that `conditional_log_density` computes. The first property of the last section runs `factorizes` and `marginal_consistent` at `Ar1`, and `Student(Ar1)` reads its `predictions`.

## Tests

For $\rho = 1/2$ and $\sigma = 1$, take residuals $2$ and $1/2$ separated by a missing sample. The first has mean $0$ and the stationary variance $4/3$. The second is predicted from two steps before, with mean $\rho^2 \cdot 2 = 1/2$ and variance $1 + \rho^2 = 5/4$. The response at the missing position is not a number, and the score is finite all the same.

The block below checks this case and the following ones, each to within $10^{-12}$ unless stated. The same series with no row flagged as a segment start has the same score, since the first sample starts a segment in either case. The vector scores of three residuals in two segments are compared with their closed forms, and two independent residuals with standard deviation 2 are summed while a missing one is skipped.

Invalid parameters are reported before an invalid observed value, an infinite mean is an invalid observation, and an empty series scores zero. `log_density` of the interface gives the same values at `Iid` and at `Ar1` as the functions above.

A further test compares `Student(Ar1)` at $\nu = 10^8$ with the Gaussian score to within $10^{-6}$. This test supports the claim that the Student score approaches the Gaussian one as $\nu$ grows, at one large value of $\nu$ only, and the tests of [`observation.series.student`](series/student.qvr.md) evaluate the Student density at moderate $\nu$.

The rest of the block compares the chain with a second computation of the same density. The private `statespace_ar1` scores the same entries with `log_likelihood_varying` of `std.statespace`, the Kalman filter of the standard library. The first property draws 40 cases of four residuals, with a mask from four patterns, segment starts from three and $\rho$ from three values, at an innovation scale of $1.5$. It requires the weight of the chain to equal the filter's log likelihood and `gaussian_iid` to equal the sum of independent normal log densities, each to within $10^{-10}$ relative to one plus the magnitude of the reference.

A test then scores the case that opens this section through `log_density`, with zero in place of the missing response. The last property repeats the comparison with the filter at $\rho = \pm 0.999$, $-1/2$ and $0$, to within $10^{-9}$ in the same relative sense, and requires a series with every sample missing to score exactly zero.

```qvr
define ar_mask() : Bool !{} =
    let undefined <- Math.nan()
    let result <- gaussian_ar1[3]([2.0, undefined, 0.5], [0.0, 0.0, 0.0], [true, false, true], [true, false, false], 1.0, 0.5)
    let unflagged <- gaussian_ar1[3]([2.0, undefined, 0.5], [0.0, 0.0, 0.0], [true, false, true], [false, false, false], 1.0, 0.5)
    let a <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let b <- normal(0.5, 0.5, sqrt(1.25))
    case (result, unflagged)
        (D.Ok(value), D.Ok(same)) =>
            return abs(value - a - b) < 1e-12 && abs(same - a - b) < 1e-12
        _ =>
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

define noise_instances() : Bool !{} =
    let iid <- log_density[3](Iid, 2.0, [1.0, 5.0, 0.0], [true, false, true], [true, false, false])
    let p : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- log_density[3](Ar1, p, [0.0, 1.0, 1.0], [true, true, true], [true, false, true])
    let masked <- log_density[3](Ar1, p, [2.0, 5.0, 0.5], [true, false, true], [true, false, false])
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
    let expected <- log_density[4](Ar1, ar1, residual, observed, first)
    let robust <- log_density[4](StudentAr1, student, residual, observed, first)
    return abs(robust - expected) < 1e-6

test "the large-df Student score converges to the Gaussian one" [numbers=float64] =
    expect student_limit()

# The chain against the standard library's Kalman filter over the same entries,
# and the plate against the sum of independent normal densities.
define statespace_ar1[n : Nat](residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real) : Real !{} =
    let entries <- ar1_entries[n](observed, first, innovation_sd, rho)
    let transitions = for t : Fin n, i : Fin 1, j : Fin 1. entries[t, 0]
    let noises = for t : Fin n, i : Fin 1, j : Fin 1. entries[t, 1] * entries[t, 1]
    let offsets = for t : Fin n, i : Fin 1. 0.0
    let loadings = for t : Fin n, i : Fin 1, j : Fin 1. 1.0
    let observation_noises = for t : Fin n, i : Fin 1, j : Fin 1. 0.0
    let ys = for t : Fin n, i : Fin 1. select(observed[t], residual[t], 0.0)
    SS.log_likelihood_varying[1, 1, n](transitions, offsets, noises, loadings, offsets, observation_noises, [0.0], [[0.0]], ys, select(observed, 1.0, 0.0))

define chain_agrees(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], rho : Real) : Bool !{} =
    let p : Ar1.Parameters = {innovation_sd = 1.5, rho = rho}
    let filtered <- statespace_ar1[4](residual, observed, first, 1.5, rho)
    let chained <- log_density[4](Ar1, p, select(observed, residual, 0.0), observed, first)
    let plated <- gaussian_iid[4](residual, [0.0, 0.0, 0.0, 0.0], observed, 1.5)
    let terms <- traverse(residual, r -> normal(r, 0.0, 1.5))
    let independent = sum(select(observed, terms, 0.0))
    case plated
        D.Ok(value) =>
            return abs(chained - filtered) <= 1e-10 * (1.0 + abs(filtered)) && abs(value - independent) <= 1e-10 * (1.0 + abs(independent))
        D.Err(_) =>
            return false

property "the marginalized chain and the plate agree with the Kalman filter and the independent sum" [numbers=float64, cases=40, seed=41] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, false, true], [false, false, false, false]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false], [false, true, false, false]], rho : Real in [-9/10, 0, 1/2]) =
    expect chain_agrees(residual, observed, first, rho)

define chain_mask() : Bool !{} =
    let p : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let chained <- log_density[3](Ar1, p, [2.0, 0.0, 0.5], [true, false, true], [true, false, false])
    let a <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let b <- normal(0.5, 0.5, sqrt(1.25))
    return abs(chained - a - b) < 1e-12

test "the chain integrates a missing sample and restarts from the stationary law" [numbers=float64] =
    expect chain_mask()

define chain_boundary(rho : Real) : Bool !{} =
    let residual = [0.4, -1.2, 0.9, 0.3]
    let observed = [true, true, false, true]
    let first = [true, false, false, false]
    let nothing = [false, false, false, false]
    let p : Ar1.Parameters = {innovation_sd = 0.5, rho = rho}
    let chained <- log_density[4](Ar1, p, select(observed, residual, 0.0), observed, first)
    let filtered <- statespace_ar1[4](residual, observed, first, 0.5, rho)
    let empty <- log_density[4](Ar1, p, [0.0, 0.0, 0.0, 0.0], nothing, first)
    return abs(chained - filtered) <= 1e-9 * (1.0 + abs(filtered)) && empty == 0.0

property "the exact observation of the chain holds near a unit root and with every sample missing" [numbers=float64] forall (rho : Real in [-999/1000, -1/2, 0, 999/1000]) =
    expect chain_boundary(rho)
```

## Laws of the Gaussian models and Student innovations

The first property below runs the two conditions of the interface, `factorizes` and `marginal_consistent`, at `Ar1` and at `Iid`. It draws 30 cases of four residuals, with a mask from three patterns, segment starts from two and $\rho$ from three values. Each law must be the product of its one-step predictive densities, and each masked density must be the Gaussian marginal of the joint law that the predictions under the full mask define.

Under `Student(Ar1)`, each observed residual is scored by a Student law around the Gaussian prediction of the autoregression: its location is the predicted mean $m_i$ and its scale is the predicted standard deviation $\sqrt{V_i}$ of the recursion in the section on missing samples. The second property checks this at 30 drawn cases with 1, 3 and 30 degrees of freedom. It reads the two moments from `Ar1.predictions`, computes the Student log density of each prediction error from `lgamma`, and requires the sum over the recorded samples to equal `log_density` of `Student(Ar1)` to within $10^{-10}$ relative to one plus its magnitude.

```qvr
define gaussian_laws(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], rho : Real) : Bool !{} =
    let p : Ar1.Parameters = {innovation_sd = 1.5, rho = rho}
    let ar <- factorizes[4](Ar1, p, residual, observed, first)
    let iid <- factorizes[4](Iid, 1.5, residual, observed, first)
    let ar_marginal <- marginal_consistent[4](Ar1, p, residual, observed, first)
    let iid_marginal <- marginal_consistent[4](Iid, 1.5, residual, observed, first)
    return ar && iid && ar_marginal && iid_marginal

property "each Gaussian series law is the product of its one-step predictions and its masked densities are marginals of one joint law" [numbers=float64, cases=30, seed=43] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, false, true]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false]], rho : Real in [-9/10, 0, 1/2]) =
    expect gaussian_laws(residual, observed, first, rho)

# Under Student(Ar1) each recorded residual is a Student variate around the
# prediction of the autoregression, with the density written out from lgamma.
define student_density(error : Real, scale : Real, df : Real) : Real !{} =
    let z = error / scale
    return lgamma((df + 1.0) / 2.0) - lgamma(df / 2.0) - 0.5 * log(3.141592653589793 * df) - log(scale) - 0.5 * (df + 1.0) * log1p(z * z / df)

define student_program(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], rho : Real, df : Real) : Bool !{} =
    let present = select(observed, residual, 0.0)
    let ar1 : Ar1.Parameters = {innovation_sd = 1.5, rho = rho}
    let robust : StudentAr1.Parameters = {base = ar1, df = df}
    let weight <- log_density[4](StudentAr1, robust, present, observed, first)
    let moments <- Ar1.predictions[4](ar1, present, observed, first)
    let rows = for i : Fin 4, j : Fin 3. select(j == 0, present[i] - moments[i, 0], select(j == 1, moments[i, 1], select(observed[i], 1.0, 0.0)))
    let terms <- traverse(rows, row -> student_term(row, df))
    let expected = sum(terms)
    return abs(weight - expected) <= 1e-10 * (1.0 + abs(expected))
where
    define student_term(row : Real[Fin 3], degrees : Real) : Real !{} =
        let value <- student_density(row[0], row[1], degrees)
        return select(row[2] > 0.5, value, 0.0)

property "the Student law scores the autoregression's prediction errors" [numbers=float64, cases=30, seed=43] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, false, true]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false]], rho : Real in [-9/10, 0, 1/2], df : Real in [1, 3, 30]) =
    expect student_program(residual, observed, first, rho, df)
```
