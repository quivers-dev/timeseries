---
title: "Series noise"
description: "Log densities of residual series under AR(1), AR(p), ARMA(1,1), and Student noise, allowing missing samples and segment restarts."
---

A series of residuals carries less evidence when successive samples are correlated. A model that treats correlated residuals as independent overstates that evidence. This module scores the residuals $r_i = y_i - \mu_i$ of a series under noise models with serial correlation. Some samples may not have been observed, and the series may have breaks at which the noise starts afresh.

All of the models factor the density of a segment into one-step predictions,

$$p(r_1, \ldots, r_n) = \prod_i p(r_i \mid r_1, \ldots, r_{i-1}).$$

The module first treats the first-order autoregression, for which the factors have closed forms, and its extension to missing samples. It then packages that model behind the signatures for masked and conditional scoring. Those signatures and the independent Gaussian model are stated in [`observation.series.interface`](series/interface.qvr.md), and a Student law for models that expose their prediction errors is given in [`observation.series.student`](series/student.qvr.md). This module exports both again, so that one import of `observation.series` reaches every name. [`observation.series.arma`](series/arma.qvr.md) adds autoregressions of higher order and the ARMA(1,1) process.

## First-order autoregression

In a first-order autoregression, or AR(1) process, each residual is a multiple of the previous one plus an independent innovation,

$$r_i = \rho\, r_{i-1} + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2), \quad |\rho| < 1.$$

The process is stationary, with variance $\sigma^2/(1 - \rho^2)$, when its first residual has that variance. The factors are thus

$$r_i \sim \begin{cases} \mathcal{N}\big(0,\ \sigma^2/(1 - \rho^2)\big) & i \text{ starts a segment}\\ \mathcal{N}(\rho\, r_{i-1},\ \sigma^2) & \text{otherwise.}\end{cases}$$

`gaussian_ar1_log_scores` returns the log of each factor as a vector, for a series in which every sample is observed. The argument `predecessor` gives the row that precedes each row, as computed by [`layout`](https://github.com/quivers-dev/timeseries/blob/main/packages/timecourse/src/timecourse/series.qvr.md#segments-and-predecessors), and `first` marks the rows that start a segment. The predecessor of a starting row is not used, so it may be the row itself. The function checks nothing: `innovation_sd` must be positive and `rho` must lie strictly inside $(-1, 1)$.

The rest of the module uses two helpers. The same block defines `normal(value, mean, sd)`, the log density of $\mathcal{N}(\text{mean}, \text{sd}^2)$ at `value`. The interface module defines `positive_sd`, which holds exactly when its argument is finite and greater than zero.

```qvr
import observation as O
import std.weights as weights
export import observation.series.interface
export import observation.series.student
import std.data as D
import std.math as Math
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

The same law is a Gaussian chain over the latent residuals, and the module scores it as one. `ar1_cell` draws each residual from $\mathcal{N}(c\,x_{i-1}, s^2)$, where an entry gives the coefficient $c$, the spread $s$, and the weight of the observation: at a segment start $c = 0$ and $s$ is the stationary deviation, and otherwise $c = \rho$ and $s = \sigma$. The residual is then observed exactly, by a normal observation of spread zero around the latent value, whose weight is zero for a missing sample. Marginalizing the latent value with a Gaussian message carries the prediction $(m_i, V_i)$ of the next section from sample to sample, so the weight of `ar1_law` is the log density of the observed residuals with every missing one integrated out. `ar1_entries` builds the entries from the masks and the parameters, and `iid_law` is the independent case as a plate, each residual observed with weight one or zero. `gaussian_ar1`, `gaussian_iid` and `Ar1.log_density` return these weights.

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

program ar1_law(start : Real) : Ar1Entry -> Ar1Level
    let path <- apply ar1_chain [start]
    return start

export ar1_law

export define ar1_entries[n : Nat](observed : Bool[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real) : Real[Fin n, Fin 3] !{} =
    let stationary = innovation_sd / sqrt(1.0 - rho * rho)
    let restart = for i : Fin n. first[i] || int(i) == 0
    return for i : Fin n, j : Fin 3. select(j == 0, select(restart[i], 0.0, rho), select(j == 1, select(restart[i], stationary, innovation_sd), select(observed[i], 1.0, 0.0)))

define ar1_run[n : Nat](entries : Real[Fin n, Fin 3], residual : Real[Fin n, Fin 1]) : Real * LogWeight !{} =
    handle score with weights.weigh in
        ar1_law(entries, 0.0, residual)

define ar1_chain_log_density[n : Nat](residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real) : Real !{} =
    let entries <- ar1_entries[n](observed, first, innovation_sd, rho)
    let present = for i : Fin n, j : Fin 1. select(observed[i], residual[i], 0.0)
    let run <- ar1_run[n](entries, present)
    return weight_value(run[1])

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
            let score <- ar1_chain_log_density[n](residual, observed, first, innovation_sd, rho)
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
            let score <- Iid.log_density[n](sd, select(observed, response - mean, 0.0), observed, observed)
            return D.Ok(score)
    else
        return D.Err(O.InvalidParameters)
```

## The series noise interface

`Ar1` implements the three signatures of [`observation.series.interface`](series/interface.qvr.md) with the recursion above. Its parameters are `innovation_sd` and `rho`, and `valid` applies the conditions that `gaussian_ar1` reports as `InvalidParameters`. The masked densities of a Gaussian AR(1) process are marginals of one joint law, and so its conditional density is the difference that `conditional_from_marginals` computes. `score_innovations` runs the same recursion with a density that the caller provides for each prediction error.

```qvr
export module Ar1
    export family Parameters : Type = {innovation_sd : Real, rho : Real}

    export define valid(p : Parameters) : Bool !{} =
        valid_ar1(p.innovation_sd, p.rho)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        ar1_chain_log_density[n](residual, observed, first, p.innovation_sd, p.rho)

    export define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        conditional_from_marginals[n](residual, conditioning, held_out, marginal)
    where
        define marginal(values : Real[Fin n], mask : Bool[Fin n]) : Real !{} =
            log_density[n](p, values, mask, first)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        ar1_score[n](residual, observed, first, p.innovation_sd, p.rho, density)
```

## Tests

For $\rho = 1/2$ and $\sigma = 1$, take residuals $2$ and $1/2$ separated by a missing sample. The first has mean $0$ and the stationary variance $4/3$. The second is predicted from two steps before, with mean $\rho^2 \cdot 2 = 1/2$ and variance $1 + \rho^2 = 5/4$. The response at the missing position is not a number, and the score is finite all the same.

The block below checks this case and the following ones, each to within $10^{-12}$ unless stated. The vector scores of three residuals in two segments are compared with their closed forms. Two independent residuals with standard deviation 2 are summed while a missing one is skipped. Invalid parameters are reported before an invalid observed value, an infinite mean is an invalid observation, and an empty series scores zero. `Iid` and `Ar1` give the same values when called through the `SeriesNoise` signature. The last test compares `Student(Ar1)` at $\nu = 10^8$ with the Gaussian score to within $10^{-6}$. This test supports the limit claim, and it evaluates the constant through the large-$\nu$ expansion only. The tests of [`observation.series.student`](series/student.qvr.md) evaluate the Student density at moderate $\nu$.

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

define chain_agrees(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], rho : Real) : Bool !{} =
    let p : Ar1.Parameters = {innovation_sd = 1.5, rho = rho}
    let closed <- ar1_score[4](select(observed, residual, 0.0), observed, first, 1.5, rho, gaussian_innovation)
    let chained <- Ar1.log_density[4](p, select(observed, residual, 0.0), observed, first)
    let plated <- gaussian_iid[4](residual, [0.0, 0.0, 0.0, 0.0], observed, 1.5)
    let terms <- traverse(residual, r -> normal(r, 0.0, 1.5))
    let independent = sum(select(observed, terms, 0.0))
    case plated
        D.Ok(value) =>
            return abs(chained - closed) <= 1e-10 * (1.0 + abs(closed)) && abs(value - independent) <= 1e-10 * (1.0 + abs(independent))
        D.Err(_) =>
            return false

property "the marginalized chain and the plate agree with the prediction recursion and the independent sum" [numbers=float64, cases=40, seed=41] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, false, true], [false, false, false, false]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false], [false, true, false, false]], rho : Real in [-9/10, 0, 1/2]) =
    expect chain_agrees(residual, observed, first, rho)

define chain_mask() : Bool !{} =
    let chained <- ar1_chain_log_density[3]([2.0, 0.0, 0.5], [true, false, true], [true, false, false], 1.0, 0.5)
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
    let chained <- Ar1.log_density[4](p, select(observed, residual, 0.0), observed, first)
    let closed <- ar1_score[4](select(observed, residual, 0.0), observed, first, 0.5, rho, gaussian_innovation)
    let empty <- Ar1.log_density[4](p, [0.0, 0.0, 0.0, 0.0], nothing, first)
    return abs(chained - closed) <= 1e-9 * (1.0 + abs(closed)) && empty == 0.0

property "the exact observation of the chain holds near a unit root and with every sample missing" [numbers=float64] forall (rho : Real in [-999/1000, -1/2, 0, 999/1000]) =
    expect chain_boundary(rho)
```

## Student innovations as a program

Under `Student(Ar1)`, each observed residual is scored by a Student law around the Gaussian prediction of the autoregression: its location is the predicted mean $m_i$ and its scale is the predicted standard deviation $\sqrt{V_i}$ of the recursion in the section on missing samples. `ar1_moments` computes the two moments for every sample with a scan over the residuals, and `student_ar1_law` observes the residuals at the recorded samples under `StudentT` with those moments as its location and scale. The property below checks that the weight of the program is the score of `Student(Ar1)`, and that the same plate with a `Normal` law in place of `StudentT` has the weight of the marginalized chain.

```qvr
# Columns: the predicted mean and variance of the sample, then the mean and
# variance predicted for the next one.
define ar1_moments[n : Nat](residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real) : Real[Fin n, Fin 4] !{} =
    let innovation = innovation_sd * innovation_sd
    let stationary = innovation / (1.0 - rho * rho)
    let rows = for i : Fin n, j : Fin 3. select(j == 0, residual[i], select(j == 1, select(observed[i], 1.0, 0.0), select(first[i], 1.0, 0.0)))
    let start : Real[Fin 4] = [0.0, stationary, 0.0, stationary]
    scan(rows, start, previous -> row -> moments(previous, row))
where
    define moments(previous : Real[Fin 4], row : Real[Fin 3]) : Real[Fin 4] !{} =
        let innovation = innovation_sd * innovation_sd
        let stationary = innovation / (1.0 - rho * rho)
        let mean = select(row[2] > 0.5, 0.0, previous[2])
        let variance = select(row[2] > 0.5, stationary, previous[3])
        let next_mean = select(row[1] > 0.5, rho * row[0], rho * mean)
        let next_variance = select(row[1] > 0.5, innovation, innovation + rho * rho * variance)
        return [mean, variance, next_mean, next_variance]

program student_ar1_law[Row : Nat](residual : Real[Fin Row], weight : Real[Fin Row], center : Real[Fin Row], spread : Real[Fin Row], df : Real) : Row -> Row
    observe residual : Row <- StudentT(df=df, loc=center, scale=spread) [weights=weight]
    return residual

export student_ar1_law

program gaussian_ar1_law[Row : Nat](residual : Real[Fin Row], weight : Real[Fin Row], center : Real[Fin Row], spread : Real[Fin Row]) : Row -> Row
    observe residual : Row <- Normal(loc=center, scale=spread) [weights=weight]
    return residual

define student_run[n : Nat](residual : Real[Fin n], weight : Real[Fin n], center : Real[Fin n], spread : Real[Fin n], df : Real) : Real[Fin n] * LogWeight !{} =
    handle score with weights.weigh in
        student_ar1_law[n](residual, weight, center, spread, df)

define gaussian_run[n : Nat](residual : Real[Fin n], weight : Real[Fin n], center : Real[Fin n], spread : Real[Fin n]) : Real[Fin n] * LogWeight !{} =
    handle score with weights.weigh in
        gaussian_ar1_law[n](residual, weight, center, spread)

define student_program(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], rho : Real, df : Real) : Bool !{} =
    let present = select(observed, residual, 0.0)
    let weight = select(observed, 1.0, 0.0)
    let moments <- ar1_moments[4](present, observed, first, 1.5, rho)
    let center = for i : Fin 4. moments[i, 0]
    let spread = for i : Fin 4. sqrt(moments[i, 1])
    let student <- student_run[4](present, weight, center, spread, df)
    let gaussian <- gaussian_run[4](present, weight, center, spread)
    let ar1 : Ar1.Parameters = {innovation_sd = 1.5, rho = rho}
    let robust : StudentAr1.Parameters = {base = ar1, df = df}
    let expected <- StudentAr1.log_density[4](robust, present, observed, first)
    let chained <- Ar1.log_density[4](ar1, present, observed, first)
    let s = weight_value(student[1])
    let g = weight_value(gaussian[1])
    return abs(s - expected) <= 1e-10 * (1.0 + abs(expected)) && abs(g - chained) <= 1e-10 * (1.0 + abs(chained))

property "the Student program scores the autoregression's prediction errors" [numbers=float64, cases=30, seed=43] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, false, true]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false]], rho : Real in [-9/10, 0, 1/2], df : Real in [1, 3, 30]) =
    expect student_program(residual, observed, first, rho, df)
```
