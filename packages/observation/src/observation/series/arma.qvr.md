---
title: "Higher-order and moving-average noise"
description: "Log densities of residual series under stationary AR(p) and ARMA(1,1) noise, each a linear Gaussian state space model whose state is marginalized, allowing missing samples and segment restarts."
---

The prediction of a sample may need more of the past than the previous residual. The first-order model of [`observation.series`](../series.qvr.md) predicts each residual from the last one. This module gives two Gaussian noise models with longer memory: the autoregression of order $p$ and the ARMA(1,1) process.

For each, the scores for different masks are marginals of the same joint law. Both models implement `GaussianSeriesNoise` of [the interface](interface.qvr.md). Thus `conditional_log_density` scores held-out residuals across missing samples under either, and `Student` reads the means and scales of its prediction errors from their `predictions`.

## Autoregression of order p

In an autoregression of order $p$, the residual depends on the last $p$ residuals,

$$r_i = \phi_1 r_{i-1} + \cdots + \phi_p r_{i-p} + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2).$$

With missing samples, a prediction needs the joint uncertainty about all $p$ of them. We follow [Jones (1980)](https://doi.org/10.1080/00401706.1980.10486171) in writing the process as a linear state space model and scoring it with the [Kalman filter](https://en.wikipedia.org/wiki/Kalman_filter). The state $x_i = (r_i, \ldots, r_{i-p+1})$ evolves as $x_i = A x_{i-1} + \eta_i$, where

$$A = \begin{pmatrix} \phi_1 & \phi_2 & \cdots & \phi_p\\ 1 & & & 0\\ & \ddots & & \vdots\\ & & 1 & 0 \end{pmatrix}$$

and $\eta_i$ has covariance $Q$ with $Q_{11} = \sigma^2$ and zeros elsewhere. Each segment starts from the stationary covariance $P$, the solution of $P = A P A^{\mathsf T} + Q$, which the private `stationary_covariance` obtains by solving the equivalent linear system in the $p^2$ entries of $P$.

When sample $i$ is observed, the filter conditions on the first coordinate of the state, and otherwise it only advances. The observation thus has loading $(1, 0, \ldots, 0)$, no measurement noise and weight one for an observed sample or zero for a missing one. The private `ar_matrices` gives the transition and the state noise at every position: $A$ and $Q$ in the interior of a segment, and a zero transition with noise $P$ at a segment start, so that the state restarts from the stationary law. The first sample is a segment start whether or not `first` is set there.

The program `ar_law` scores the residuals under this model. It computes the log likelihood with `log_likelihood_varying` of `std.statespace`, the Kalman filter of the standard library with matrices that change with the position, and scores that total. The private `ar_observation` gives the remaining arguments of the filter. In them the state starts at zero with no spread, so that the first transition, which is a restart, sets its law.

The state has $p$ coordinates, while `Ar.Parameters` must be one type for every order. The family `ArModel` meets this requirement with one constructor, `Stationary`, which holds the innovation scale and a coefficient vector of any length. `Ar.law` reads the order from the value, and `Ar.predictions` applies `kalman_predictions` of the interface to the same matrices.

## Stationarity

The coefficients must define a stationary process. `Ar.valid` checks this by converting the coefficients to partial autocorrelations. The process is stationary exactly when all of them lie in $(-1, 1)$ ([Barndorff-Nielsen and Schou, 1973](https://doi.org/10.1016/0047-259X(73)90030-4)).

The private `stable_ar` folds the recursion over the orders from $p$ down to one, and the state of the fold holds the lowered coefficients and whether every reflection coefficient so far lay in $(-1, 1)$. At order $k$ the reflection coefficient is $\kappa = \phi_{k,k}$, and the coefficients of order $k - 1$ are

$$\phi_{k-1,j} = \frac{\phi_{k,j} + \kappa\, \phi_{k,k-j}}{1 - \kappa^2}, \qquad j = 1, \ldots, k - 1.$$

`Ar.parameters(innovation_sd, coefficients)` builds the parameter value and checks nothing. `Ar.valid` holds for that value when the scale is positive and finite, the order is at least one and the coefficients pass this check. Where it fails, `Ar.law` runs `refused_law` of [the interface](interface.qvr.md#the-law-of-a-series) in place of `ar_law`, and so the log density is $-\infty$.

## ARMA(1,1)

The ARMA(1,1) process adds a multiple of the previous innovation,

$$r_i = \phi\, r_{i-1} + \varepsilon_i + \theta\, \varepsilon_{i-1}.$$

Here the state is $(r_i, \varepsilon_i)$. The stationary variance of the residual is $\sigma^2(1 + 2\phi\theta + \theta^2)/(1 - \phi^2)$, and its covariance with the current innovation is $\sigma^2$. An AR(1) process observed with independent measurement noise has the autocovariance of an ARMA(1,1) process, so this model suits slow fluctuations recorded by a noisy instrument.

The model is scored as a marginalized chain over this state. `arma_cell` draws the state from a bivariate normal law around the transition applied to the previous state, and it observes the residual exactly as the first coordinate, with weight one for a recorded sample and zero for a missing one.

`arma_law` scans the cell over the entries that `arma_entries` builds, where an entry holds the transition, the lower Cholesky factor of the state noise and the weight. In the interior of a segment the transition has first row $(\phi, \theta)$ and a second row of zeros, and the noise is the innovation, which enters both coordinates. At a segment start the transition is zero and the noise is the stationary covariance of the state. As in the autoregression, the first sample is a segment start whether or not `first` is set there.

`Arma11.law` runs `arma_law` over those entries at valid parameters and `refused_law` at the others, and `Arma11.predictions` applies `kalman_predictions` to the same transitions with the noise covariances rebuilt from their factors. `Arma11.valid` requires a positive finite `innovation_sd`, $|\phi| < 1$, a finite $\theta$ and a positive finite stationary variance. It does not require invertibility, $|\theta| < 1$, so a client that needs an identified moving-average coefficient must constrain $\theta$ itself.

The block below defines the stationarity check, the state space matrices, the two laws and the two models.

```qvr
import observation as O
import observation.series as S
import observation.series.interface as I
import std.data as D
import std.math as Math
import std.statespace as SS

# Step k lowers the order from p - k to p - k - 1. The coefficients past the
# current order are zero, and an index below zero reads entry zero, whose
# value the selection then discards.
define stable_ar[p : Nat](coefficients : Real[Fin p]) : Bool !{} =
    let order = length(coefficients)
    let steps = for k : Fin p. int(k)
    let start = (coefficients, true)
    let final <- fold(steps, start, state -> k -> lower_order(state[0], state[1], order - k))
    return final[1]

define lower_order[p : Nat](coefficients : Real[Fin p], stable : Bool, current : Int) : (Real[Fin p]) * Bool !{} =
    let reflection = coefficients[current - 1]
    if stable && abs(reflection) < 1.0 then
        let lowered = for j : Fin p. select(int(j) < current - 1, (coefficients[j] + reflection * coefficients[select(current - 2 - int(j) >= 0, current - 2 - int(j), 0)]) / (1.0 - reflection * reflection), 0.0)
        return (lowered, true)
    else
        return (coefficients, false)

# The stationary covariance P = A P A^T + Q of the companion state, from the
# linear system in the p^2 entries of P.
define stationary_covariance[p : Nat](transition : Real[Fin p, Fin p], variance : Real) : Real[Fin p, Fin p] !{} =
    let order = length(transition)
    let operator = for u : Fin nat_mul(p, p). for v : Fin nat_mul(p, p). select(u == v, 1.0, 0.0) - transition[int(floor(real(int(u)) / real(order))), int(floor(real(int(v)) / real(order)))] * transition[int(u) % order, int(v) % order]
    let rhs = for i : Fin nat_mul(p, p). select(int(i) == 0, variance, 0.0)
    let solved = solve(operator, rhs)
    return for i : Fin p. for j : Fin p. 0.5 * (solved[int(i) * order + int(j)] + solved[int(j) * order + int(i)])

# The companion transition and innovation covariance at every position; a
# segment start moves by zero and adds the stationary covariance.
define ar_matrices[p : Nat, n : Nat](coefficients : Real[Fin p], scale : Real, first : Bool[Fin n]) : (Real[Fin n, Fin p, Fin p]) * (Real[Fin n, Fin p, Fin p]) !{} =
    let transition = for i : Fin p. for j : Fin p. select(int(i) == 0, coefficients[j], select(int(i) == int(j) + 1, 1.0, 0.0))
    let variance = scale * scale
    let start <- stationary_covariance[p](transition, variance)
    let restart = for t : Fin n. first[t] || int(t) == 0
    let transitions = for t : Fin n, i : Fin p, j : Fin p. select(restart[t], 0.0, transition[i, j])
    let noises = for t : Fin n, i : Fin p, j : Fin p. select(restart[t], start[i, j], select(int(i) == 0 && int(j) == 0, variance, 0.0))
    return (transitions, noises)

# The rest of the state space model: the residual is the first state coordinate
# with no measurement noise, and the state starts at zero with no spread, so the
# first transition, a restart, sets its law.
define ar_observation[n : Nat, p : Nat](transitions : Real[Fin n, Fin p, Fin p], residual : Real[Fin n]) : {offsets : Real[Fin n, Fin p], loadings : Real[Fin n, Fin 1, Fin p], observation_offsets : Real[Fin n, Fin 1], observation_noises : Real[Fin n, Fin 1, Fin 1], ys : Real[Fin n, Fin 1], mean : Real[Fin p], covariance : Real[Fin p, Fin p]} !{} =
    let offsets = for t : Fin n, i : Fin p. 0.0
    let loadings = for t : Fin n, i : Fin 1, j : Fin p. select(int(j) == 0, 1.0, 0.0)
    let observation_offsets = for t : Fin n, i : Fin 1. 0.0
    let observation_noises = for t : Fin n, i : Fin 1, j : Fin 1. 0.0
    let ys = for t : Fin n, i : Fin 1. residual[t]
    let mean = for i : Fin p. 0.0
    let covariance = for i : Fin p, j : Fin p. 0.0
    return {offsets = offsets, loadings = loadings, observation_offsets = observation_offsets, observation_noises = observation_noises, ys = ys, mean = mean, covariance = covariance}

# The autoregression as a linear Gaussian state space model whose state is
# marginalized by the Kalman filter of the standard library.
program ar_law[Row : Nat, Order : Nat](transitions : Real[Fin Row, Fin Order, Fin Order], noises : Real[Fin Row, Fin Order, Fin Order], residual : Real[Fin Row], weight : Real[Fin Row]) : Row -> Real 1
    let model <- ar_observation(transitions, residual)
    let total <- SS.log_likelihood_varying(transitions, model.offsets, noises, model.loadings, model.observation_offsets, model.observation_noises, model.mean, model.covariance, model.ys, weight)
    score likelihood = total
    return residual

export ar_law

export family ArModel : Type
    constructor Stationary[p : Nat] : Real, Real[Fin p] -> ArModel

# Whether an autoregression has a positive finite scale, at least one
# coefficient, and stationary coefficients.
define ar_valid(p : ArModel) : Bool !{} =
    case p
        Stationary[q](innovation_sd, coefficients) =>
            let scale_ok <- I.positive_sd(innovation_sd)
            let stationary <- stable_ar[q](coefficients)
            return scale_ok && innovation_sd * innovation_sd > 0.0 && stationary && length(coefficients) > 0

# Whether ARMA(1,1) parameters have a positive finite scale, a stationary
# autoregressive part, a finite moving-average part and a positive finite
# stationary variance.
define arma_valid(innovation_sd : Real, ar : Real, ma : Real) : Bool !{} =
    let scale_ok <- I.positive_sd(innovation_sd)
    let ma_ok <- Math.finite(ma)
    let variance = innovation_sd * innovation_sd
    if scale_ok && variance > 0.0 && abs(ar) < 1.0 && ma_ok then
        I.positive_sd(variance * (1.0 + 2.0 * ar * ma + ma * ma) / (1.0 - ar * ar))
    else
        return false

export module Ar
    export family Parameters : Type = ArModel

    export define parameters[p : Nat](innovation_sd : Real, coefficients : Real[Fin p]) : Parameters !{} =
        return Stationary[p](innovation_sd, coefficients)

    export define valid(p : Parameters) : Bool !{} =
        ar_valid(p)

    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        let ok <- ar_valid(p)
        if ok then
            case p
                Stationary[q](innovation_sd, coefficients) =>
                    let matrices <- ar_matrices[q, n](coefficients, innovation_sd, first)
                    ar_law[n, q](matrices[0], matrices[1], select(observed, residual, 0.0), select(observed, 1.0, 0.0))
        else
            I.refused_law[n](residual)

    export define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
        case p
            Stationary[q](innovation_sd, coefficients) =>
                let matrices <- ar_matrices[q, n](coefficients, innovation_sd, first)
                I.kalman_predictions[q, n](matrices[0], matrices[1], 0.0, select(observed, residual, 0.0), observed)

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

export module Arma11
    export family Parameters : Type = {innovation_sd : Real, ar : Real, ma : Real}

    export define valid(p : Parameters) : Bool !{} =
        arma_valid(p.innovation_sd, p.ar, p.ma)

    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        let ok <- arma_valid(p.innovation_sd, p.ar, p.ma)
        if ok then
            let entries <- arma_entries[n](observed, first, p.innovation_sd, p.ar, p.ma)
            let state <- arma_law(entries, [0.0, 0.0], select(observed, residual, 0.0))
            return residual
        else
            I.refused_law[n](residual)

    # The prediction recursion of the same entries, with the state noise
    # covariance rebuilt from its factor.
    export define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
        let entries <- arma_entries[n](observed, first, p.innovation_sd, p.ar, p.ma)
        let transitions = for t : Fin n, i : Fin 2, j : Fin 2. entries[t, 2 * int(i) + int(j)]
        let factors = for t : Fin n, i : Fin 2, j : Fin 2. entries[t, 4 + 2 * int(i) + int(j)]
        let noises = for t : Fin n, i : Fin 2, j : Fin 2. factors[t, i, 0] * factors[t, j, 0] + factors[t, i, 1] * factors[t, j, 1]
        I.kalman_predictions[2, n](transitions, noises, 0.0, select(observed, residual, 0.0), observed)
```

## Tests

With one coefficient, the companion filter reproduces the AR(1) scores of [`observation.series`](../series.qvr.md), and so does the ARMA(1,1) chain with $\theta = 0$. AR(2) with coefficients $(1/2, 1/5)$ has stationary variance $1/0.585$ and lag-one autocorrelation $0.625$, and ARMA(1,1) with $\phi = 1/2$ and $\theta = 1/4$ has stationary variance $1.75$ and lag-one autocovariance $1.125$. These values determine the lag-two covariances, so the conditional test scores the first residual given only the third and compares the result with the bivariate Gaussian formula.

The three tests below make these comparisons to within $10^{-12}$. The first uses a series with a missing sample and a second segment. The others use fully observed starts, and the conditional test leaves the middle sample out of both masks.

```qvr
define first_order_reductions() : Bool !{} =
    let residual = [2.0, 6.0, 0.5, -0.5]
    let observed = [true, false, true, true]
    let first = [true, false, false, true]
    let ar1 : S.Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- Ar.parameters[1](1.0, [0.5])
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.0}
    let expected <- I.log_density[4](S.Ar1, ar1, residual, observed, first)
    let higher <- I.log_density[4](Ar, ar, residual, observed, first)
    let moving <- I.log_density[4](Arma11, arma, residual, observed, first)
    return abs(higher - expected) < 1e-12 && abs(moving - expected) < 1e-12

test "the companion filter reduces to AR one" [numbers=float64] =
    expect first_order_reductions()

define stationary_examples() : Bool !{} =
    let ar <- Ar.parameters[2](1.0, [0.5, 0.2])
    let ar_score <- I.log_density[3](Ar, ar, [1.0, -0.25, 0.7], [true, true, true], [true, false, false])
    let ar_variance = 1.0 / 0.585
    let ar_start <- S.normal(1.0, 0.0, sqrt(ar_variance))
    let ar_next <- S.normal(-0.25, 0.625, sqrt(ar_variance * (1.0 - 0.625 * 0.625)))
    let ar_last <- S.normal(0.7, 0.075, 1.0)
    let arma : Arma11.Parameters = {innovation_sd = 1.0, ar = 0.5, ma = 0.25}
    let arma_score <- I.log_density[2](Arma11, arma, [2.0, -0.5], [true, true], [true, false])
    let arma_start <- S.normal(2.0, 0.0, sqrt(1.75))
    let arma_next <- S.normal(-0.5, 2.0 * 1.125 / 1.75, sqrt(1.75 - 1.125 * 1.125 / 1.75))
    return abs(ar_score - ar_start - ar_next - ar_last) < 1e-12 && abs(arma_score - arma_start - arma_next) < 1e-12

test "AR two and ARMA one-one start from their stationary autocovariances" [numbers=float64] =
    expect stationary_examples()

define conditional_score(module E : I.GaussianSeriesNoise, p : E.Parameters) : D.Result[O.Problem, Real] !{} =
    I.conditional_log_density[3](E, p, [2.0, 5.0, 0.5], [false, false, true], [true, false, false], [true, false, false])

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
    case (ar_score, arma_score)
        (D.Ok(ar_value), D.Ok(arma_value)) =>
            return abs(ar_value - ar_expected) < 1e-12 && abs(arma_value - arma_expected) < 1e-12
        _ =>
            return false

test "higher-order Gaussian scores condition on a later observation across a gap" [numbers=float64] =
    expect backward_prediction()
```

The stationarity check must reach the lowest order. The AR(2) coefficients $(1/2, 3/5)$ have reflection coefficient $3/5$ at order two, but lowering gives $1.25$ at order one, so $\phi_1 + \phi_2 > 1$ is detected there. The coefficients $(3/2, -3/5)$ give $-3/5$ and then $0.9375$, a stationary process, and a reflection coefficient of one at the top order is refused at once. The test below checks the three decisions.

The test after it scores three residuals at parameters that `valid` refuses and requires $-\infty$ for each: an explosive AR(1) with coefficient $3/2$ (with and without a missing sample), an ARMA(1,1) with $\phi = 1$, an `Ar1` with $\rho = 3/2$ and an `Iid` scale of zero. It also requires `Ar.valid` to refuse the explosive coefficient, and the conditional score under it to be the problem `InvalidParameters`.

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

define invalid_parameters(result : D.Result[O.Problem, Real]) : Bool !{} =
    case result
        D.Err(O.InvalidParameters) =>
            return true
        _ =>
            return false

define refused_densities() : Bool !{} =
    let residual = [0.3, -1.2, 0.8]
    let observed = [true, true, true]
    let first = [true, false, false]
    let gapped = [true, false, true]
    let explosive <- Ar.parameters[1](1.0, [1.5])
    let explosive_valid <- Ar.valid(explosive)
    let ar_score <- I.log_density[3](Ar, explosive, residual, observed, first)
    let ar_gapped <- I.log_density[3](Ar, explosive, residual, gapped, first)
    let unit_root : Arma11.Parameters = {innovation_sd = 1.0, ar = 1.0, ma = 0.5}
    let arma_score <- I.log_density[3](Arma11, unit_root, residual, observed, first)
    let rho : S.Ar1.Parameters = {innovation_sd = 1.0, rho = 1.5}
    let ar1_score <- I.log_density[3](S.Ar1, rho, residual, observed, first)
    let iid_score <- I.log_density[3](I.Iid, 0.0, residual, observed, first)
    let held <- I.conditional_log_density[3](Ar, explosive, residual, [true, false, false], [false, false, true], first)
    let infinity <- Math.inf()
    let refused = 0.0 - infinity
    let held_refused <- invalid_parameters(held)
    return not explosive_valid && ar_score == refused && ar_gapped == refused && arma_score == refused && ar1_score == refused && iid_score == refused && held_refused

test "the log density is minus infinity and the conditional score is refused at parameters that valid refuses" [numbers=float64] =
    expect refused_densities()
```

Two properties check the laws at 40 drawn cases each, in which the four residuals and both masks are drawn, $\phi$ is one of $-4/5$, $0$ and $1/2$, and $\theta$ is one of $-7/10$, $1/4$ and $3/2$, the last of which is not invertible. The first rebuilds the state space matrices from the entries of the ARMA(1,1) chain and requires the weight of the chain to equal `log_likelihood_varying` of `std.statespace` to within $10^{-9}$ relative to one plus its magnitude.

The second runs the two conditions of the interface at `Arma11`, at an AR(2) with coefficients $(\phi, 0.15)$ and at an AR(3) with coefficients $(\phi, -0.2, 0.1)$, all with an innovation scale of $1.5$. `factorizes` requires each law to be the product of its one-step predictive densities. `marginal_consistent` requires each masked density to be the Gaussian marginal, on the recorded samples, of the joint law that the predictions under the full mask define, which is the condition under which `conditional_log_density` is a conditional density.

```qvr
# The ARMA(1,1) chain against the standard library's Kalman filter over the
# same entries.
define statespace_arma[n : Nat](residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], sd : Real, ar : Real, ma : Real) : Real !{} =
    let entries <- arma_entries[n](observed, first, sd, ar, ma)
    let transitions = for t : Fin n, i : Fin 2, j : Fin 2. entries[t, 2 * int(i) + int(j)]
    let factors = for t : Fin n, i : Fin 2, j : Fin 2. entries[t, 4 + 2 * int(i) + int(j)]
    let noises = for t : Fin n, i : Fin 2, j : Fin 2. factors[t, i, 0] * factors[t, j, 0] + factors[t, i, 1] * factors[t, j, 1]
    let offsets = for t : Fin n, i : Fin 2. 0.0
    let loadings = for t : Fin n, i : Fin 1, j : Fin 2. select(j == 0, 1.0, 0.0)
    let observation_offsets = for t : Fin n, i : Fin 1. 0.0
    let observation_noises = for t : Fin n, i : Fin 1, j : Fin 1. 0.0
    let ys = for t : Fin n, i : Fin 1. select(observed[t], residual[t], 0.0)
    SS.log_likelihood_varying[2, 1, n](transitions, offsets, noises, loadings, observation_offsets, observation_noises, [0.0, 0.0], [[0.0, 0.0], [0.0, 0.0]], ys, select(observed, 1.0, 0.0))

define chain_agrees(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], ar : Real, ma : Real) : Bool !{} =
    let p : Arma11.Parameters = {innovation_sd = 1.5, ar = ar, ma = ma}
    let chain <- I.log_density[4](Arma11, p, residual, observed, first)
    let filtered <- statespace_arma[4](residual, observed, first, 1.5, ar, ma)
    return abs(chain - filtered) <= 1e-9 * (1.0 + abs(filtered))

property "the ARMA(1,1) chain has the score of the Kalman filter" [numbers=float64, cases=40, seed=29] forall (residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], ar : Real in [-4/5, 0, 1/2], ma : Real in [-7/10, 1/4, 3/2]) =
    expect chain_agrees(residual, observed, first, ar, ma)

define higher_order_laws(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], ar : Real, ma : Real) : Bool !{} =
    let arma : Arma11.Parameters = {innovation_sd = 1.5, ar = ar, ma = ma}
    let ar2 <- Ar.parameters[2](1.5, [ar, 0.15])
    let ar3 <- Ar.parameters[3](1.5, [ar, -0.2, 0.1])
    let a <- I.factorizes[4](Arma11, arma, residual, observed, first)
    let b <- I.factorizes[4](Ar, ar2, residual, observed, first)
    let c <- I.factorizes[4](Ar, ar3, residual, observed, first)
    let d <- I.marginal_consistent[4](Arma11, arma, residual, observed, first)
    let e <- I.marginal_consistent[4](Ar, ar2, residual, observed, first)
    let f <- I.marginal_consistent[4](Ar, ar3, residual, observed, first)
    return a && b && c && d && e && f

property "the AR(p) and ARMA(1,1) laws are the products of their one-step predictions, and their masked densities are marginals of one joint law" [numbers=float64, cases=40, seed=31] forall (residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], ar : Real in [-4/5, 0, 1/2], ma : Real in [-7/10, 1/4, 3/2]) =
    expect higher_order_laws(residual, observed, first, ar, ma)
```

## References

- Barndorff-Nielsen, O., & Schou, G. (1973). On the parametrization of autoregressive models by partial autocorrelations. *Journal of Multivariate Analysis*, 3(4), 408–419. [doi:10.1016/0047-259X(73)90030-4](https://doi.org/10.1016/0047-259X(73)90030-4)
- Jones, R. H. (1980). Maximum likelihood fitting of ARMA models to time series with missing observations. *Technometrics*, 22(3), 389–395. [doi:10.1080/00401706.1980.10486171](https://doi.org/10.1080/00401706.1980.10486171)
