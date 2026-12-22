---
title: "Higher-order and moving-average noise"
description: "Log densities of residual series under stationary AR(p) and ARMA(1,1) noise, scored by a Kalman filter over a companion state that allows missing samples and segment restarts."
---

The prediction of a sample may need more of the past than the previous residual. The first-order model of [`observation.series`](../series.qvr.md) predicts each residual from the last one. This module gives two Gaussian noise models with longer memory: the autoregression of order $p$ and the ARMA(1,1) process. For each, the scores for different masks are marginals of the same joint law. The `ConditionalSeriesNoise` interface thus permits prediction across missing samples, while the `Innovations` interface provides the prediction errors and scales used in the Student model.

## Autoregression of order p

In an autoregression of order $p$, the residual depends on the last $p$ residuals,

$$r_i = \phi_1 r_{i-1} + \cdots + \phi_p r_{i-p} + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2).$$

With missing samples, a prediction needs the joint uncertainty about all $p$ of them. We follow [Jones (1980)](https://doi.org/10.1080/00401706.1980.10486171) in writing the process as a linear state space model and scoring it with the [Kalman filter](https://en.wikipedia.org/wiki/Kalman_filter). The state $x_i = (r_i, \ldots, r_{i-p+1})$ evolves as $x_i = A x_{i-1} + \eta_i$, where

$$A = \begin{pmatrix} \phi_1 & \phi_2 & \cdots & \phi_p\\ 1 & & & 0\\ & \ddots & & \vdots\\ & & 1 & 0 \end{pmatrix}$$

and $\eta_i$ has covariance $Q$ with $Q_{11} = \sigma^2$ and zeros elsewhere. Each segment starts from the stationary covariance $P$, the solution of $P = A P A^{\mathsf T} + Q$, which `ar_filter` obtains by solving the equivalent linear system in the $p^2$ entries of $P$.

When sample $i$ is observed, the filter conditions on the first coordinate of the state, and otherwise it only advances. The conditioning step is `kalman_update` with loading $(1, 0, \ldots, 0)$, no measurement noise and weight one for an observed sample or zero for a missing one. The advance is `kalman_predict` with transition $A$ and noise $Q$.

A prediction is a `Filter` value: the predicted mean and variance of the next residual together with the function that conditions on that residual and advances. `filter_score` folds over the residuals, carrying the next prediction and the running score, and it returns to the stationary prediction at each segment start. The filter is held as a function because its state has $p$ coordinates, while `Ar.Parameters` must be one type for every order.

## Stationarity

The coefficients must define a stationary process. `Ar.parameters` checks this with the recursion of [Barndorff-Nielsen and Schou (1973)](https://doi.org/10.1016/0047-259X(73)90030-4), which converts the coefficients to partial autocorrelations. The process is stationary exactly when all of them lie in $(-1, 1)$. `stable_ar` folds the recursion over the orders from $p$ down to one, carrying the lowered coefficients and whether every reflection coefficient so far lay in $(-1, 1)$. At order $k$ the reflection coefficient is $\kappa = \phi_{k,k}$, and the coefficients of order $k - 1$ are

$$\phi_{k-1,j} = \frac{\phi_{k,j} + \kappa\, \phi_{k,k-j}}{1 - \kappa^2}, \qquad j = 1, \ldots, k - 1.$$

`Ar.parameters(innovation_sd, coefficients)` returns the stationary filter when the scale is positive and finite, the order is at least one and the coefficients pass this check. It otherwise returns an invalid parameter value, for which `Ar.valid` is false and the log density is $-\infty$.

## ARMA(1,1)

The ARMA(1,1) process adds a multiple of the previous innovation,

$$r_i = \phi\, r_{i-1} + \varepsilon_i + \theta\, \varepsilon_{i-1}.$$

Here the state is $(r_i, \varepsilon_i)$. The stationary variance of the residual is $\sigma^2(1 + 2\phi\theta + \theta^2)/(1 - \phi^2)$, and its covariance with the current innovation is $\sigma^2$. An AR(1) process observed with independent measurement noise has the autocovariance of an ARMA(1,1) process, so this model suits slow fluctuations recorded by a noisy instrument.

`Arma11.valid` requires a positive finite `innovation_sd`, $|\phi| < 1$ and a finite $\theta$. It does not require invertibility, $|\theta| < 1$, so a client that needs an identified moving-average coefficient must constrain $\theta$ itself.

The block below defines the filter, the stationarity check and the two models.

```qvr
import observation.series as S
import observation.series.interface as I
import std.data as D
import std.math as Math
import std.weights as weights

family Filter : Type
    constructor Predict : Real * Real * (Real * Bool -> Filter !{}) -> Filter

record FilterRun {position : Int, next : Filter, score : Real}

define predict[p : Nat](transition : Real[Fin p, Fin p], noise : Real[Fin p, Fin p], mean : Real[Fin p], covariance : Real[Fin p, Fin p]) : Filter !{} =
    return Predict(mean[0], covariance[0, 0], advance)
where
    define advance(value : Real, keep : Bool) : Filter !{} =
        let loading = for i : Fin 1. for j : Fin p. select(j == 0, 1.0, 0.0)
        let conditioned = kalman_update(mean, covariance, [value], loading, [0.0], [[0.0]], select(keep, 1.0, 0.0))
        propagate[p](transition, noise, conditioned.mean, conditioned.covariance)

define propagate[p : Nat](transition : Real[Fin p, Fin p], noise : Real[Fin p, Fin p], mean : Real[Fin p], covariance : Real[Fin p, Fin p]) : Filter !{} =
    let zero = for i : Fin p. 0.0
    let predicted = kalman_predict(mean, covariance, transition, zero, noise)
    predict[p](transition, noise, predicted.mean, predicted.covariance)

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

# Step k lowers the order from p - k to p - k - 1. The coefficients past the
# current order are zero, and an index below zero reads entry zero, whose
# value the selection then discards.
define stable_ar[p : Nat](coefficients : Real[Fin p]) : Bool !{} =
    let order = length(coefficients)
    let steps = for k : Fin p. k
    let start = (coefficients, true)
    let final <- fold(steps, start, state -> k -> lower_order(state[0], state[1], order - k))
    return final[1]

define lower_order[p : Nat](coefficients : Real[Fin p], stable : Bool, current : Int) : (Real[Fin p]) * Bool !{} =
    let reflection = coefficients[current - 1]
    if stable && abs(reflection) < 1.0 then
        let lowered = for j : Fin p. select(j < current - 1, (coefficients[j] + reflection * coefficients[select(current - 2 - j >= 0, current - 2 - j, 0)]) / (1.0 - reflection * reflection), 0.0)
        return (lowered, true)
    else
        return (coefficients, false)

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
        let scale_ok <- I.positive_sd(innovation_sd)
        let stationary <- stable_ar[p](coefficients)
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
        score_innovations[n](p, residual, observed, first, S.gaussian_innovation)

    export define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        I.conditional_from_marginals[n](residual, conditioning, held_out, marginal)
    where
        define marginal(values : Real[Fin n], mask : Bool[Fin n]) : Real !{} =
            log_density[n](p, values, mask, first)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        case p
            D.Some(filter) =>
                filter_score[n](filter, residual, observed, first, density)
            D.None =>
                let infinity <- Math.inf()
                return -infinity

object ArmaEntry : Real 9
object ArmaState : Real 2

# Entry columns: the transition by rows, the lower Cholesky factor of the
# state noise by rows, and the weight of the observation.
program arma_cell(entry, previous) : ArmaEntry * ArmaState -> ArmaState
    let transition = [[entry[0], entry[1]], [entry[2], entry[3]]]
    let noise = [[entry[4], entry[5]], [entry[6], entry[7]]]
    let weight = entry[8]
    let center = matmul(transition, previous)
    marginalize state : ArmaState <- MultivariateNormal(loc=center, scale_tril=noise)
        let level = state[0]
        observe residual <- Normal(loc=level, scale=0.0) [weights=weight]
    return state

define arma_chain = scan(arma_cell, init=start)

program arma_law(start : Real[Fin 2]) : ArmaEntry -> ArmaState
    let path <- apply arma_chain [start]
    return start

export arma_law

export define arma_entries[n : Nat](observed : Bool[Fin n], first : Bool[Fin n], sd : Real, ar : Real, ma : Real) : Real[Fin n, Fin 9] !{} =
    let variance = sd * sd
    let marginal = variance * (1.0 + 2.0 * ar * ma + ma * ma) / (1.0 - ar * ar)
    let l11 = sqrt(marginal)
    let l21 = variance / l11
    let l22 = sqrt(max(0.0, variance - l21 * l21))
    let restart = for i : Fin n. first[i] || int(i) == 0
    let stationary = [0.0, 0.0, 0.0, 0.0, l11, 0.0, l21, l22]
    let moving = [ar, ma, 0.0, 0.0, sd, 0.0, sd, 0.0]
    return for i : Fin n, j : Fin 9. select(j == 8, select(observed[i], 1.0, 0.0), select(restart[i], stationary[min(int(j), 7)], moving[min(int(j), 7)]))

define arma_run[n : Nat](entries : Real[Fin n, Fin 9], residual : Real[Fin n]) : Real[Fin 2] * LogWeight !{} =
    handle score with weights.weigh in
        arma_law(entries, [0.0, 0.0], residual)

define arma_chain_log_density[n : Nat](residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], sd : Real, ar : Real, ma : Real) : Real !{} =
    let entries <- arma_entries[n](observed, first, sd, ar, ma)
    let present = select(observed, residual, 0.0)
    let run <- arma_run[n](entries, present)
    return weight_value(run[1])

export module Arma11
    export family Parameters : Type = {innovation_sd : Real, ar : Real, ma : Real}

    export define valid(p : Parameters) : Bool !{} =
        let scale_ok <- I.positive_sd(p.innovation_sd)
        let ma_ok <- Math.finite(p.ma)
        let variance = p.innovation_sd * p.innovation_sd
        if scale_ok && variance > 0.0 && abs(p.ar) < 1.0 && ma_ok then
            I.positive_sd(variance * (1.0 + 2.0 * p.ar * p.ma + p.ma * p.ma) / (1.0 - p.ar * p.ar))
        else
            return false

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        arma_chain_log_density[n](residual, observed, first, p.innovation_sd, p.ar, p.ma)

    export define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        I.conditional_from_marginals[n](residual, conditioning, held_out, marginal)
    where
        define marginal(values : Real[Fin n], mask : Bool[Fin n]) : Real !{} =
            log_density[n](p, values, mask, first)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let variance = p.innovation_sd * p.innovation_sd
        let marginal = variance * (1.0 + 2.0 * p.ar * p.ma + p.ma * p.ma) / (1.0 - p.ar * p.ar)
        let transition = [[p.ar, p.ma], [0.0, 0.0]]
        let covariance = [[marginal, variance], [variance, variance]]
        let noise = [[variance, variance], [variance, variance]]
        let initial <- predict[2](transition, noise, [0.0, 0.0], covariance)
        filter_score[n](initial, residual, observed, first, density)
```

## Tests

With one coefficient, the companion filter reproduces the AR(1) scores of [`observation.series`](../series.qvr.md), and so does the ARMA(1,1) filter with $\theta = 0$. AR(2) with coefficients $(1/2, 1/5)$ has stationary variance $1/0.585$ and lag-one autocorrelation $0.625$, and ARMA(1,1) with $\phi = 1/2$ and $\theta = 1/4$ has stationary variance $1.75$ and lag-one autocovariance $1.125$. These values determine the lag-two covariances, so the conditional test scores the first residual given only the third and compares the result with the bivariate Gaussian formula.

The three tests below make these comparisons to within $10^{-12}$. The first uses a series with a missing sample and a second segment. The others use fully observed starts, and the conditional test leaves the middle sample out of both masks.

```qvr
define score[n : Nat](module E : I.SeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
    E.log_density[n](p, residual, observed, first)

define first_order_reductions() : Bool !{} =
    let residual = [2.0, 6.0, 0.5, -0.5]
    let observed = [true, false, true, true]
    let first = [true, false, false, true]
    let ar1 : S.Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- Ar.parameters[1](1.0, [0.5])
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.0}
    let expected <- score[4](S.Ar1, ar1, residual, observed, first)
    let higher <- score[4](Ar, ar, residual, observed, first)
    let moving <- score[4](Arma11, arma, residual, observed, first)
    return abs(higher - expected) < 1e-12 && abs(moving - expected) < 1e-12

test "the companion filter reduces to AR one" [numbers=float64] =
    expect first_order_reductions()

define stationary_examples() : Bool !{} =
    let ar <- Ar.parameters[2](1.0, [0.5, 0.2])
    let ar_score <- score[3](Ar, ar, [1.0, -0.25, 0.7], [true, true, true], [true, false, false])
    let ar_variance = 1.0 / 0.585
    let ar_start <- S.normal(1.0, 0.0, sqrt(ar_variance))
    let ar_next <- S.normal(-0.25, 0.625, sqrt(ar_variance * (1.0 - 0.625 * 0.625)))
    let ar_last <- S.normal(0.7, 0.075, 1.0)
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.25}
    let arma_score <- score[2](Arma11, arma, [2.0, -0.5], [true, true], [true, false])
    let arma_start <- S.normal(2.0, 0.0, sqrt(1.75))
    let arma_next <- S.normal(-0.5, 2.0 * 1.125 / 1.75, sqrt(1.75 - 1.125 * 1.125 / 1.75))
    return abs(ar_score - ar_start - ar_next - ar_last) < 1e-12 && abs(arma_score - arma_start - arma_next) < 1e-12

test "AR two and ARMA one-one start from their stationary autocovariances" [numbers=float64] =
    expect stationary_examples()

define conditional_score(module E : I.ConditionalSeriesNoise, p : E.Parameters) : Real !{} =
    E.conditional_log_density[3](p, [2.0, 5.0, 0.5], [false, false, true], [true, false, false], [true, false, false])

define backward_prediction() : Bool !{} =
    let ar <- Ar.parameters[2](1.0, [0.5, 0.2])
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.25}
    let ar_score <- conditional_score(Ar, ar)
    let arma_score <- conditional_score(Arma11, arma)
    let ar_variance = 1.0 / 0.585
    let ar_correlation = 0.5 * 0.625 + 0.2
    let arma_covariance = 0.5 * 1.125
    let ar_expected <- S.normal(2.0, 0.5 * ar_correlation, sqrt(ar_variance * (1.0 - ar_correlation * ar_correlation)))
    let arma_expected <- S.normal(2.0, 0.5 * arma_covariance / 1.75, sqrt(1.75 - arma_covariance * arma_covariance / 1.75))
    return abs(ar_score - ar_expected) < 1e-12 && abs(arma_score - arma_expected) < 1e-12

test "higher-order Gaussian scores condition on a later observation across a gap" [numbers=float64] =
    expect backward_prediction()
```

The stationarity check must reach the lowest order. The AR(2) coefficients $(1/2, 3/5)$ have reflection coefficient $3/5$ at order two, but lowering gives $1.25$ at order one, so $\phi_1 + \phi_2 > 1$ is detected there. The coefficients $(3/2, -3/5)$ give $-3/5$ and then $0.9375$, a stationary process, and a reflection coefficient of one at the top order is refused at once. The test below checks the three decisions.

```qvr
define validity(coefficients : Real[Fin 2]) : Bool !{} =
    let p <- Ar.parameters[2](1.0, coefficients)
    Ar.valid(p)

define stationarity_examples() : Bool !{} =
    let explosive <- validity([0.5, 0.6])
    let oscillating <- validity([1.5, -0.6])
    let on_boundary <- validity([0.0, 1.0])
    return not explosive && oscillating && not on_boundary

test "stationarity is checked at every order" [numbers=float64] =
    expect stationarity_examples()
```

```qvr
define chain_agrees(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], ar : Real, ma : Real) : Bool !{} =
    let p : Arma11.Parameters = {innovation_sd = 1.5, ar = ar, ma = ma}
    let chain <- Arma11.log_density[4](p, residual, observed, first)
    let filtered <- Arma11.score_innovations[4](p, residual, observed, first, S.gaussian_innovation)
    return abs(chain - filtered) <= 1e-9 * (1.0 + abs(filtered))

property "the ARMA(1,1) chain has the score of the companion filter" [numbers=float64, cases=40, seed=29] forall (residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], ar : Real in [-4/5, 0, 1/2], ma : Real in [-7/10, 1/4, 3/2]) =
    expect chain_agrees(residual, observed, first, ar, ma)
```

## References

- Barndorff-Nielsen, O., & Schou, G. (1973). On the parametrization of autoregressive models by partial autocorrelations. *Journal of Multivariate Analysis*, 3(4), 408–419. [doi:10.1016/0047-259X(73)90030-4](https://doi.org/10.1016/0047-259X(73)90030-4)
- Jones, R. H. (1980). Maximum likelihood fitting of ARMA models to time series with missing observations. *Technometrics*, 22(3), 389–395. [doi:10.1080/00401706.1980.10486171](https://doi.org/10.1080/00401706.1980.10486171)
