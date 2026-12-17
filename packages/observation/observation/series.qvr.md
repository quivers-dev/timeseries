---
title: "Series noise"
description: "Log densities of residual series under AR(1), AR(p), ARMA(1,1), and Student noise, allowing missing samples and segment restarts."
---

Successive samples of a recording are correlated, and a model that treats its residuals as independent overstates how much evidence they carry. This module scores the residuals $r_i = y_i - \mu_i$ of a series under noise models with such correlations. It allows for samples that were not observed and for breaks at which the noise starts anew.

All of the models factor the density of a segment into one-step predictions,

$$p(r_1, \ldots, r_n) = \prod_i p(r_i \mid r_1, \ldots, r_{i-1}).$$

We begin with the first-order autoregression, for which the factors are simple, and then treat higher orders and other innovations through a common interface.

## First-order autoregression

In a first-order autoregression, or AR(1) process, each residual is a multiple of the last plus an independent innovation,

$$r_i = \rho\, r_{i-1} + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2), \quad |\rho| < 1.$$

The process is stationary, with variance $\sigma^2/(1 - \rho^2)$, when its first residual has that variance. The factors are thus

$$r_i \sim \begin{cases} \mathcal{N}\big(0,\ \sigma^2/(1 - \rho^2)\big) & i \text{ starts a segment}\\ \mathcal{N}(\rho\, r_{i-1},\ \sigma^2) & \text{otherwise.}\end{cases}$$

`gaussian_ar1_log_scores` returns the log of each factor as a vector. The argument `predecessor` gives the row that precedes each row, as computed by [`layout`](https://github.com/quivers-dev/timeseries/blob/main/packages/timecourse/timecourse/series.qvr.md#segments-and-predecessors), and every sample must be observed.

```qvr
import observation as O
import std.data as D
import std.math as Math

define normal(value : Real, mean : Real, sd : Real) : Real !{} =
    let z = (value - mean) / sd
    return -0.9189385332046727 - log(sd) - 0.5 * z * z

define positive_sd(sd : Real) : Bool !{} =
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

Dropping a missing sample and treating its neighbors as adjacent would misstate the correlation between them. The missing residual should instead be integrated out. Let the prediction for sample $i$ be $\mathcal{N}(m_i, V_i)$. After an observed residual, the next prediction is

$$m_{i+1} = \rho\, r_i, \qquad V_{i+1} = \sigma^2,$$

and after a missing one it is

$$m_{i+1} = \rho\, m_i, \qquad V_{i+1} = \sigma^2 + \rho^2 V_i.$$

Only observed samples contribute a factor. As a gap grows, the prediction approaches the stationary law, and the samples on its two sides become nearly independent.

```qvr
export record GaussianRow {mean : Real, value : D.Option[Real]}

# Regularly sampled residuals. Start each run separately. A missing row advances
# the process and integrates over that sample, retaining the later correlation.
export define gaussian_ar1(
    rows : D.List[GaussianRow], innovation_sd : Real, rho : Real,
) : D.Result[O.Problem, Real] !{} =
    let valid <- positive_sd(innovation_sd)
    if valid && abs(rho) < 1.0 then
        let innovation = innovation_sd * innovation_sd
        let stationary = innovation / (1.0 - rho * rho)
        let valid_variance <- positive_sd(stationary)
        if valid_variance && innovation > 0.0 then
            gaussian_steps(rows, innovation, rho, 0.0, stationary, 0.0)
        else
            return D.Err(O.InvalidParameters)
    else
        return D.Err(O.InvalidParameters)

define gaussian_steps(
    rows : D.List[GaussianRow], innovation : Real, rho : Real,
    predicted_residual : Real, variance : Real, total : Real,
) : D.Result[O.Problem, Real] !{} =
    case rows
        D.Nil =>
            return D.Ok(total)
        D.Cons(row, rest) =>
            case row.value
                D.None =>
                    gaussian_steps(rest, innovation, rho, rho * predicted_residual, innovation + rho * rho * variance, total)
                D.Some(value) =>
                    let valid_value <- Math.finite(value)
                    let valid_mean <- Math.finite(row.mean)
                    if valid_value && valid_mean then
                        let residual = value - row.mean
                        let density <- normal(residual, predicted_residual, sqrt(variance))
                        gaussian_steps(rest, innovation, rho, rho * residual, innovation, total + density)
                    else
                        return D.Err(O.InvalidObservation)

export define gaussian_iid(rows : D.List[GaussianRow], sd : Real) : D.Result[O.Problem, Real] !{} =
    gaussian_ar1(rows, sd, 0.0)
```

## The series noise interface

A regression model can be fit with any of these noise models, so it is useful to state what they have in common. A `SeriesNoise` module has a type of parameters, a check that the parameters are valid, and a log density for residuals given two masks: `observed[i]` says whether sample $i$ was recorded, and `first[i]` whether it starts a segment. A caller should check `valid` before computing a density.

`Innovations` is a finer interface. It exposes the prediction error $r_i - m_i$ and its standard deviation $\sqrt{V_i}$ to a density that the caller supplies, which the Student model below uses.

```qvr
export signature SeriesNoise
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{}

export signature Innovations
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{}

define gaussian_innovation(error : Real, sd : Real) : Real !{} =
    normal(error, 0.0, sd)

export module Iid
    export family Parameters : Type = Real

    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        let present = select(observed, residual, 0.0)
        let z = present / p
        return sum(select(observed, -0.9189385332046727 - log(p) - 0.5 * z * z, 0.0))

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let present = select(observed, residual, 0.0)
        let values <- traverse(present, r -> density(r, p))
        return sum(select(observed, values, 0.0))

record Ar1State {position : Int, mean : Real, variance : Real, score : Real}

define ar1_step(state : Ar1State, residual : Real, observed : Bool, first : Bool, innovation : Real, rho : Real, stationary : Real, density : Real * Real -> Real !{}) : Ar1State !{} =
    let mean = select(first, 0.0, state.mean)
    let variance = select(first, stationary, state.variance)
    if observed then
        let term <- density(residual - mean, sqrt(variance))
        return {position = state.position + 1, mean = rho * residual, variance = innovation, score = state.score + term}
    else
        return {position = state.position + 1, mean = rho * mean, variance = innovation + rho * rho * variance, score = state.score}

export module Ar1
    export family Parameters : Type = {innovation_sd : Real, rho : Real}

    export define valid(p : Parameters) : Bool !{} =
        let scale_ok <- positive_sd(p.innovation_sd)
        let variance = p.innovation_sd * p.innovation_sd
        if scale_ok && variance > 0.0 && abs(p.rho) < 1.0 then
            positive_sd(variance / (1.0 - p.rho * p.rho))
        else
            return false

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        score_innovations[n](p, residual, observed, first, gaussian_innovation)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let innovation = p.innovation_sd * p.innovation_sd
        let stationary = innovation / (1.0 - p.rho * p.rho)
        let initial : Ar1State = {position = 0, mean = 0.0, variance = stationary, score = 0.0}
        let final <- fold(residual, initial, s -> r -> ar1_step(s, r, observed[s.position], first[s.position], innovation, p.rho, stationary, density))
        return final.score
```

## Higher-order and moving-average noise

In an autoregression of order $p$, the residual depends on the last $p$ residuals,

$$r_i = \phi_1 r_{i-1} + \cdots + \phi_p r_{i-p} + \varepsilon_i.$$

With missing samples, a prediction needs the joint uncertainty about all $p$ of them. Following [Jones (1980)](https://doi.org/10.1080/00401706.1980.10486171), we write the process as a linear state space model and score it with the [Kalman filter](https://en.wikipedia.org/wiki/Kalman_filter). The state $x_i = (r_i, \ldots, r_{i-p+1})$ evolves as $x_i = A x_{i-1} + \eta_i$, where

$$A = \begin{pmatrix} \phi_1 & \phi_2 & \cdots & \phi_p\\ 1 & & & 0\\ & \ddots & & \vdots\\ & & 1 & 0 \end{pmatrix}$$

and $\eta_i$ has covariance $Q$ with $Q_{11} = \sigma^2$ and zeros elsewhere. Each segment starts from the stationary covariance $P$, the solution of $P = A P A^{\mathsf T} + Q$. When sample $i$ is observed, the filter conditions on the first coordinate of the state. Otherwise it only advances.

The coefficients must define a stationary process. `Ar.parameters` checks this with the recursion of [Barndorff-Nielsen and Schou (1973)](https://doi.org/10.1016/0047-259X(73)90030-4), which converts the coefficients to partial autocorrelations. The process is stationary exactly when all of them lie in $(-1, 1)$.

The ARMA(1,1) process adds a multiple of the previous innovation,

$$r_i = \phi\, r_{i-1} + \varepsilon_i + \theta\, \varepsilon_{i-1}.$$

Here the state is $(r_i, \varepsilon_i)$. The stationary variance of the residual is $\sigma^2(1 + 2\phi\theta + \theta^2)/(1 - \phi^2)$, and its covariance with the current innovation is $\sigma^2$. An AR(1) process observed with independent measurement noise has the autocovariance of an ARMA(1,1) process, so this model suits slow fluctuations recorded by a noisy instrument.

```qvr
family Filter : Type
    constructor Predict : Real * Real * (Real * Bool -> Filter !{}) -> Filter

record FilterRun {position : Int, next : Filter, score : Real}

define predict[p : Nat](transition : Real[Fin p, Fin p], noise : Real[Fin p, Fin p], mean : Real[Fin p], covariance : Real[Fin p, Fin p]) : Filter !{} =
    return Predict(mean[0], covariance[0, 0], advance)
where
    define advance(value : Real, keep : Bool) : Filter !{} =
        if keep then
            let variance = covariance[0, 0]
            let column = for i : Fin p. covariance[i, 0]
            let posterior = mean + ((value - mean[0]) / variance) * column
            let uncertainty = for i : Fin p. for j : Fin p. covariance[i, j] - column[i] * column[j] / variance
            propagate[p](transition, noise, posterior, uncertainty)
        else
            propagate[p](transition, noise, mean, covariance)

define propagate[p : Nat](transition : Real[Fin p, Fin p], noise : Real[Fin p, Fin p], mean : Real[Fin p], covariance : Real[Fin p, Fin p]) : Filter !{} =
    let location = matmul(transition, mean)
    let dispersed = matmul(matmul(transition, covariance), adjoint(transition)) + noise
    predict[p](transition, noise, location, dispersed)

define filter_step(state : FilterRun, initial : Filter, residual : Real, observed : Bool, first : Bool, density : Real * Real -> Real !{}) : FilterRun !{} =
    if first then
        filter_observe(state, initial, residual, observed, density)
    else
        filter_observe(state, state.next, residual, observed, density)

define filter_observe(state : FilterRun, prediction : Filter, residual : Real, observed : Bool, density : Real * Real -> Real !{}) : FilterRun !{} =
    case prediction
        Predict(mean, variance, advance) =>
            if observed then
                let term <- density(residual - mean, sqrt(variance))
                let updated <- advance(residual, true)
                return {position = state.position + 1, next = updated, score = state.score + term}
            else
                let updated <- advance(0.0, false)
                return {position = state.position + 1, next = updated, score = state.score}

define filter_score[n : Nat](initial : Filter, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
    let start : FilterRun = {position = 0, next = initial, score = 0.0}
    let final <- fold(residual, start, state -> value -> filter_step(state, initial, value, observed[state.position], first[state.position], density))
    return final.score

define stable_ar[p : Nat](coefficients : Real[Fin p], order : Int) : Bool !{} =
    if order == 0 then
        return true
    else
        let reflection = coefficients[order - 1]
        if abs(reflection) < 1.0 then
            let indices = for j : Fin p. j
            let smaller <- traverse(indices, j -> lower_coefficient(coefficients, j, order, reflection))
            stable_ar[p](smaller, order - 1)
        else
            return false

define lower_coefficient[p : Nat](coefficients : Real[Fin p], j : Int, order : Int, reflection : Real) : Real !{} =
    if j < order - 1 then
        return (coefficients[j] + reflection * coefficients[order - 2 - j]) / (1.0 - reflection * reflection)
    else
        return 0.0

define ar_filter[p : Nat](coefficients : Real[Fin p], scale : Real) : Filter !{} =
    let order = length(coefficients)
    let transition = for i : Fin p. for j : Fin p. select(i == 0, coefficients[j], select(i == j + 1, 1.0, 0.0))
    let variance = scale * scale
    let noise = for i : Fin p. for j : Fin p. select(i == 0 && j == 0, variance, 0.0)
    let operator = for u : Fin nat_mul(p, p). for v : Fin nat_mul(p, p). select(u == v, 1.0, 0.0) - transition[int(floor(real(u) / real(order))), int(floor(real(v) / real(order)))] * transition[u % order, v % order]
    let rhs = for i : Fin nat_mul(p, p). select(i == 0, variance, 0.0)
    let solved = solve(operator, rhs)
    let covariance = for i : Fin p. for j : Fin p. 0.5 * (solved[i * order + j] + solved[j * order + i])
    let mean = for i : Fin p. 0.0
    predict[p](transition, noise, mean, covariance)

export module Ar
    export family Parameters : Type = D.Option[Filter]

    export define parameters[p : Nat](innovation_sd : Real, coefficients : Real[Fin p]) : Parameters !{} =
        let order = length(coefficients)
        let scale_ok <- positive_sd(innovation_sd)
        let stationary <- stable_ar[p](coefficients, order)
        if scale_ok && innovation_sd * innovation_sd > 0.0 && stationary && order > 0 then
            let filter <- ar_filter[p](coefficients, innovation_sd)
            return D.Some(filter)
        else
            return D.None

    export define valid(p : Parameters) : Bool !{} =
        case p
            D.None =>
                return false
            D.Some(_) =>
                return true

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        score_innovations[n](p, residual, observed, first, gaussian_innovation)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        case p
            D.Some(filter) =>
                filter_score[n](filter, residual, observed, first, density)
            D.None =>
                let infinity <- Math.inf()
                return -infinity

export module Arma11
    export family Parameters : Type = {innovation_sd : Real, ar : Real, ma : Real}

    export define valid(p : Parameters) : Bool !{} =
        let scale_ok <- positive_sd(p.innovation_sd)
        let ma_ok <- Math.finite(p.ma)
        let variance = p.innovation_sd * p.innovation_sd
        if scale_ok && variance > 0.0 && abs(p.ar) < 1.0 && ma_ok then
            positive_sd(variance * (1.0 + 2.0 * p.ar * p.ma + p.ma * p.ma) / (1.0 - p.ar * p.ar))
        else
            return false

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        score_innovations[n](p, residual, observed, first, gaussian_innovation)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let variance = p.innovation_sd * p.innovation_sd
        let marginal = variance * (1.0 + 2.0 * p.ar * p.ma + p.ma * p.ma) / (1.0 - p.ar * p.ar)
        let transition = [[p.ar, p.ma], [0.0, 0.0]]
        let covariance = [[marginal, variance], [variance, variance]]
        let noise = [[variance, variance], [variance, variance]]
        let initial <- predict[2](transition, noise, [0.0, 0.0], covariance)
        filter_score[n](initial, residual, observed, first, density)
```

## Student innovations

Artifacts give recordings more extreme values than a normal law allows. `Student(E)` takes the prediction errors $e_i = r_i - m_i$ and scales $s_i = \sqrt{V_i}$ of a base model `E` and gives each standardized error a Student law with $\nu$ degrees of freedom,

$$\log p(r) = \sum_{i\ \text{observed}} \big[\log t_\nu(e_i / s_i) - \log s_i\big].$$

As $\nu$ grows, the score approaches that of the base model. For any fixed pattern of missing samples, the prediction errors are a triangular transformation of the residuals, so the score is a normalized density. For a fully observed AR(1) series, it is the density of the process with Student innovations, started from a Student law with the stationary scale. With missing samples, the predictions are still those of the Gaussian base model. Since sums of Student variables are not Student, the score of an incomplete series is then not the marginal of the score for a complete one.

The scale $s_i$ is a scale parameter and not a standard deviation, which is $s_i \sqrt{\nu/(\nu - 2)}$ for $\nu > 2$.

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

For $\rho = 1/2$ and $\sigma = 1$, take residuals $2$ and $1/2$ separated by a missing sample. The first has mean $0$ and the stationary variance $4/3$. The second is predicted from two steps before, with mean $\rho^2 \cdot 2 = 1/2$ and variance $1 + \rho^2 = 5/4$. Later tests check that the filter reproduces these scores for $p = 1$ and that AR(2) and ARMA(1,1) start from their stationary covariances.

```qvr
define ar_mask() : Bool !{} =
    let first : GaussianRow = {mean = 0.0, value = D.Some(2.0)}
    let missing : GaussianRow = {mean = 0.0, value = D.None}
    let last : GaussianRow = {mean = 0.0, value = D.Some(0.5)}
    let values = D.Cons(first, D.Cons(missing, D.Cons(last, D.Nil)))
    let result <- gaussian_ar1(values, 1.0, 0.5)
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
    let first : GaussianRow = {mean = 0.0, value = D.Some(1.0)}
    let missing : GaussianRow = {mean = 5.0, value = D.None}
    let last : GaussianRow = {mean = 1.0, value = D.Some(1.0)}
    let result <- gaussian_iid(D.Cons(first, D.Cons(missing, D.Cons(last, D.Nil))), 2.0)
    case result
        D.Ok(value) =>
            return abs(value + 3.349171427529236) < 1e-12
        D.Err(_) =>
            return false

test "independent residuals sum their normal scores and skip a missing sample" [numbers=float64] =
    expect independent_rows()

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

define other_noise_instances() : Bool !{} =
    let residual = [2.0, 6.0, 0.5, -0.5]
    let observed = [true, false, true, true]
    let first = [true, false, false, true]
    let ar1 : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- Ar.parameters[1](1.0, [0.5])
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.0}
    let student : StudentAr1.Parameters = {base = ar1, df = 100000000.0}
    let expected <- score[4](Ar1, ar1, residual, observed, first)
    let higher <- score[4](Ar, ar, residual, observed, first)
    let moving <- score[4](Arma11, arma, residual, observed, first)
    let robust <- score[4](StudentAr1, student, residual, observed, first)
    return abs(higher - expected) < 1e-12 && abs(moving - expected) < 1e-12 && abs(robust - expected) < 1e-6

test "the companion filter reduces to AR one and the large-df Student score converges" [numbers=float64] =
    expect other_noise_instances()

define stationary_examples() : Bool !{} =
    let ar <- Ar.parameters[2](1.0, [0.5, 0.2])
    let ar_score <- score[3](Ar, ar, [1.0, -0.25, 0.7], [true, true, true], [true, false, false])
    let ar_variance = 1.0 / 0.585
    let ar_start <- normal(1.0, 0.0, sqrt(ar_variance))
    let ar_next <- normal(-0.25, 0.625, sqrt(ar_variance * (1.0 - 0.625 * 0.625)))
    let ar_last <- normal(0.7, 0.075, 1.0)
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.25}
    let arma_score <- score[2](Arma11, arma, [2.0, -0.5], [true, true], [true, false])
    let arma_start <- normal(2.0, 0.0, sqrt(1.75))
    let arma_next <- normal(-0.5, 2.0 * 1.125 / 1.75, sqrt(1.75 - 1.125 * 1.125 / 1.75))
    return abs(ar_score - ar_start - ar_next - ar_last) < 1e-12 && abs(arma_score - arma_start - arma_next) < 1e-12

test "AR two and ARMA one-one start from their stationary autocovariances" [numbers=float64] =
    expect stationary_examples()
```

## References

- Barndorff-Nielsen, O., & Schou, G. (1973). On the parametrization of autoregressive models by partial autocorrelations. *Journal of Multivariate Analysis*, 3(4), 408–419. [doi:10.1016/0047-259X(73)90030-4](https://doi.org/10.1016/0047-259X(73)90030-4)
- Jones, R. H. (1980). Maximum likelihood fitting of ARMA models to time series with missing observations. *Technometrics*, 22(3), 389–395. [doi:10.1080/00401706.1980.10486171](https://doi.org/10.1080/00401706.1980.10486171)
