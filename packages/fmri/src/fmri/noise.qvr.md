---
title: "Autoregressive noise with independent measurement error"
description: "Scores fMRI residuals under AR(1) plus white noise as a marginalized Gaussian chain, relates it to the equivalent ARMA(1,1) process, and whitens any noise covariance."
---

The residuals of a regression must be scored under noise that is partly correlated over time and partly not. Noise in fMRI has at least two sources: slow drifts and physiological fluctuations are correlated from one volume to the next, while thermal noise in the scanner is not. A first-order autoregression alone cannot represent their sum, since it forces the correlation to decay geometrically from lag zero ([Purdon and Weisskoff, 1998](https://doi.org/10.1002/%28SICI%291097-0193%281998%296:4%3C239::AID-HBM4%3E3.0.CO;2-4)). This module scores a series under the sum.

## The model and its equivalent ARMA process

Let the residual be $Y_t = A_t + W_t$, where

$$A_t = \rho A_{t-1} + U_t, \qquad U_t \sim \mathcal{N}(0, \sigma_a^2), \qquad W_t \sim \mathcal{N}(0, \sigma_w^2),$$

with all $U_t$ and $W_t$ independent and $|\rho| < 1$. The covariance at lag $h$ is

$$\operatorname{Cov}(Y_t, Y_{t+h}) = \frac{\sigma_a^2\, \rho^{|h|}}{1 - \rho^2} + \sigma_w^2\, [h = 0].$$

Subtracting $\rho Y_{t-1}$ from $Y_t$ gives $U_t + W_t - \rho W_{t-1}$, which has variance and lag-one covariance

$$K = \sigma_a^2 + \sigma_w^2 (1 + \rho^2), \qquad q = -\rho\, \sigma_w^2,$$

and is uncorrelated at longer lags. It is thus a first-order moving average, and $Y$ is an autoregressive moving-average process, ARMA(1,1), with the same $\rho$, innovation variance $v$, and moving-average coefficient $\theta$, where

$$v = \frac{K + \sqrt{K^2 - 4q^2}}{2} = \frac{\big(\sqrt{K - 2|q|} + \sqrt{K + 2|q|}\big)^2}{4}, \qquad \theta = \frac{q}{v}.$$

Taking the larger root for $v$ gives $|\theta| \leq 1$, the invertible representation. The implementation uses the second form with $K \mp 2|q| = \sigma_a^2 + \sigma_w^2(1 \mp |\rho|)^2$, which involves no subtraction of nearly equal numbers when $|\rho|$ is near one.

`ArPlusWhite` has the parameters `innovation_sd` ($\sigma_a$), `white_sd` ($\sigma_w$), and `rho`. Its `law` runs the program `ar_plus_white`, which states the model directly as a chain: each slow value $A_t$ is drawn from a normal law around $\rho$ times its predecessor, the residual is observed around it with standard deviation $\sigma_w$, and the slow values are marginalized. The entries of the chain come from `ar1_entries` of [`observation.series`](../../../observation/src/observation/series.qvr.md), so that a volume that begins a run draws its slow value from the stationary law and a missing volume has weight zero.

When either standard deviation is zero, the model is the remaining component alone, and the properties at the end of this module check that the score is then that of `Iid` or `Ar1`. The parameters are valid when both standard deviations are nonnegative, $|\rho| < 1$, and the remaining component accepts its own parameters: `Iid` when $\sigma_a = 0$, `Ar1` when $\sigma_w = 0$, and otherwise [`Arma11`](../../../observation/src/observation/series/arma.qvr.md) at the equivalent process. At parameters that are not valid, the law is `refused_law` of the interface, whose score is $-\infty$.

`ArPlusWhite` is ascribed [`GaussianSeriesNoise`](../../../observation/src/observation/series/interface.qvr.md), and so the type checker establishes that it provides `valid`, `law` and `predictions` at the types of that signature. Its `predictions` are the one-step means and standard deviations of the same chain, computed by `kalman_predictions` with the white noise as the measurement noise of the slow process. Since the chain is one joint Gaussian law, its masked log densities are marginals of one distribution, and `conditional_log_density` of the interface is the difference of two of them. The block below defines the program, the equivalent ARMA parameters and the module.

```qvr
import observation.series as S
import observation.series.arma as Arma
import std.data as D
import std.math as Math

object NoiseEntry : Real 3
object Slow : Real 1

# Entry columns: the coefficient on the previous slow value, the spread of the
# new one, and the weight of the residual (zero for a missing volume).
program slow_cell(entry, previous) : NoiseEntry * Slow -> Slow
    let center = entry[0] * previous
    let spread = entry[1]
    let weight = entry[2]
    marginalize slow : Slow <- Normal(loc=center, scale=spread)
        observe residual <- Normal(loc=slow, scale=white) [weights=weight]
    return slow

define slow_chain = scan(slow_cell, init=start)

program ar_plus_white(start : Real[Fin 1], white : Real) : NoiseEntry -> Slow
    let path <- apply slow_chain [start, white]
    return start

export ar_plus_white

define arma_equivalent(innovation_sd : Real, white_sd : Real, rho : Real) : Arma.Arma11.Parameters !{} =
    let state = innovation_sd * innovation_sd
    let white = white_sd * white_sd
    let lower = 1.0 - abs(rho)
    let upper = 1.0 + abs(rho)
    let small = state + white * lower * lower
    let large = state + white * upper * upper
    let variance = 0.25 * small + 0.25 * large + 0.5 * sqrt(small) * sqrt(large)
    return {innovation_sd = sqrt(variance), ar = rho, ma = -rho * white / variance}

export module ArPlusWhite : S.GaussianSeriesNoise
    export family Parameters : Type = {innovation_sd : Real, white_sd : Real, rho : Real}

    define equivalent(p : Parameters) : Arma.Arma11.Parameters !{} =
        arma_equivalent(p.innovation_sd, p.white_sd, p.rho)

    export define valid(p : Parameters) : Bool !{} =
        if not (p.innovation_sd >= 0.0 && p.white_sd >= 0.0 && abs(p.rho) < 1.0) then
            return false
        else
            if p.innovation_sd == 0.0 then
                S.Iid.valid(p.white_sd)
            else
                if p.white_sd == 0.0 then
                    S.Ar1.valid({innovation_sd = p.innovation_sd, rho = p.rho})
                else
                    let arma <- equivalent(p)
                    Arma.Arma11.valid(arma)

    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        let ok <- valid(p)
        if ok then
            let entries <- S.ar1_entries[n](observed, first, p.innovation_sd, p.rho)
            let present = for i : Fin n, j : Fin 1. select(observed[i], residual[i], 0.0)
            let slow <- ar_plus_white(entries, [0.0], p.white_sd, present)
            return residual
        else
            S.refused_law[n](residual)

    # The prediction recursion of the same entries, with the white noise as
    # measurement noise of the slow process.
    export define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
        let entries <- S.ar1_entries[n](observed, first, p.innovation_sd, p.rho)
        let transitions = for t : Fin n, i : Fin 1, j : Fin 1. entries[t, 0]
        let noises = for t : Fin n, i : Fin 1, j : Fin 1. entries[t, 1] * entries[t, 1]
        S.kalman_predictions[1, n](transitions, noises, p.white_sd * p.white_sd, select(observed, residual, 0.0), observed)

define chain_log_density[n : Nat](innovation_sd : Real, white_sd : Real, rho : Real, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
    let p : ArPlusWhite.Parameters = {innovation_sd = innovation_sd, white_sd = white_sd, rho = rho}
    S.log_density[n](ArPlusWhite, p, residual, observed, first)

```

## Whitening

An alternative to scoring one step at a time is to transform the whole series so that its noise is independent. If the noise has covariance $V = L L^{\mathsf T}$, with $L$ lower triangular, then $L^{-1} y$ has the identity as its covariance, and applying $L^{-1}$ to both the data and the design turns generalized least squares into ordinary least squares. `whitening` returns $L^{-1}$ for any symmetric positive definite covariance, which it does not check beyond what the Cholesky factorization requires. Its cost grows with the cube of the number of volumes, while the chain above takes one step for each volume.

```qvr
export define whitening[n : Nat](covariance : Real[Fin n, Fin n]) : Real[Fin n, Fin n] !{} =
    let lower = cholesky(covariance)
    let identity = diag(for i : Fin n. 1.0)
    return triangular_solve(lower, identity, lower=true)
```

## Examples

With $\rho = 1/2$, $\sigma_a = 1$, and $\sigma_w = 1/2$, the covariances at lags zero, one, and two are $4/3 + 1/4 = 19/12$, $2/3$, and $1/3$. The first test has two parts. One compares the score of three volumes under `ArPlusWhite` with the Gaussian log density computed from this covariance matrix through its Cholesky factor and the whitening transformation. The other sets $\sigma_w = 0$ and checks that the score with a missing volume is that of the AR(1) model.

The second test scores the earliest volume given only the last and compares the result with the normal log density at the conditional mean and variance derived from the same covariance matrix. Each comparison is to within $10^{-12}$, on a single series of three residuals.

```qvr
define dense_example() : Bool !{} =
    let p : ArPlusWhite.Parameters = {innovation_sd = 1.0, white_sd = 0.5, rho = 0.5}
    let covariance : Real[Fin 3, Fin 3] = [[19.0 / 12.0, 2.0 / 3.0, 1.0 / 3.0], [2.0 / 3.0, 19.0 / 12.0, 2.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0, 19.0 / 12.0]]
    let residual : Real[Fin 3] = [2.0, -0.25, 0.5]
    let score <- S.log_density[3](ArPlusWhite, p, residual, [true, true, true], [true, false, false])
    let lower_factor = cholesky(covariance)
    let transform <- whitening[3](covariance)
    let standardized = matmul(transform, residual)
    let diagonal_terms = diagonal(lower_factor)
    let log_det = sum(log(diagonal_terms))
    let expected = -2.756815599614018 - log_det - 0.5 * sum(standardized * standardized)
    return abs(score - expected) < 1e-12

define missing_example() : Bool !{} =
    let p : ArPlusWhite.Parameters = {innovation_sd = 1.0, white_sd = 0.0, rho = 0.5}
    let residual : Real[Fin 3] = [2.0, 0.0, 0.5]
    let observed : Bool[Fin 3] = [true, false, true]
    let first : Bool[Fin 3] = [true, false, false]
    let score <- S.log_density[3](ArPlusWhite, p, residual, observed, first)
    let expected <- S.log_density[3](S.Ar1, {innovation_sd = 1.0, rho = 0.5}, residual, observed, first)
    return abs(score - expected) < 1e-12

test "AR plus white noise matches a dense covariance and its zero-white limit" [numbers=float64] =
    expect dense_example()
    expect missing_example()

define conditional_example() : Bool !{} =
    let p : ArPlusWhite.Parameters = {innovation_sd = 1.0, white_sd = 0.5, rho = 0.5}
    let score <- S.conditional_log_density[3](ArPlusWhite, p, [2.0, -0.25, 0.5], [false, false, true], [true, false, false], [true, false, false])
    let variance = 19.0 / 12.0
    let covariance = 1.0 / 3.0
    let expected <- S.normal(2.0, covariance * 0.5 / variance, sqrt(variance - covariance * covariance / variance))
    case score
        D.Ok(value) =>
            return abs(value - expected) < 1e-12
        D.Err(_) =>
            return false

test "conditional AR plus white noise agrees with the dense covariance through a gap" [numbers=float64] =
    expect conditional_example()
```

## The chain and the ARMA recursion

The three properties below compare the weight of the chain with scores computed by other routes, at generated series of four residuals, three masks of observed volumes and two patterns of run starts. The first, on 60 cases, compares the chain with the score of `Arma11` at the equivalent process of the first section, and, where $\sigma_a = 0$, with the score of `Iid`. The second, on 30 cases, sets $\sigma_w = 0$ and compares the chain with the score of `Ar1`. Both require the difference to be at most $10^{-10}$ relative to the size of the score.

The third property, on 30 cases, evaluates at `ArPlusWhite` the two conditions that [`observation.series.interface`](../../../observation/src/observation/series/interface.qvr.md) places on a `GaussianSeriesNoise`. `factorizes` requires the weight of the chain to equal the sum of the normal log densities of the observed residuals under its one-step predictions. `marginal_consistent` requires the masked log density to equal the log density of the Gaussian marginal, on the observed volumes, of the joint law that the predictions under the full mask define. `conditional_log_density` is a conditional density only where this second condition holds. The property also requires a score of $-\infty$ for a slow process with $\rho = 3/2$.

```qvr
define arma_agrees(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], innovation_sd : Real, white_sd : Real, rho : Real) : Bool !{} =
    let chain <- chain_log_density[4](innovation_sd, white_sd, rho, residual, observed, first)
    let size = 1.0 + abs(chain)
    if innovation_sd == 0.0 then
        let iid <- S.log_density[4](S.Iid, white_sd, residual, observed, first)
        return abs(chain - iid) <= 1e-10 * size
    else
        if white_sd == 0.0 then
            let ar <- S.log_density[4](S.Ar1, {innovation_sd = innovation_sd, rho = rho}, residual, observed, first)
            return abs(chain - ar) <= 1e-10 * size
        else
            let arma <- arma_equivalent(innovation_sd, white_sd, rho)
            let recursion <- S.log_density[4](Arma.Arma11, arma, residual, observed, first)
            return abs(chain - recursion) <= 1e-10 * size

property "the chain scores what the equivalent ARMA recursion scores" [numbers=float64, cases=60, seed=43] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, true, false]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false]], innovation_sd : Real in [0, 1/2, 1], white_sd : Real in [1/4, 2], rho : Real in [-4/5, 0, 1/2]) =
    expect arma_agrees(residual, observed, first, innovation_sd, white_sd, rho)

property "without white noise the chain scores the first-order autoregression" [numbers=float64, cases=30, seed=47] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, true, false]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false]], innovation_sd : Real in [1/2, 1], rho : Real in [-4/5, 0, 1/2]) =
    expect arma_agrees(residual, observed, first, innovation_sd, 0.0, rho)

# The chain is Gaussian, so its weight is the sum of the normal densities of its
# one-step predictions, whose variance adds the white variance to the slow one.
define white_factorizes(residual : Real[Fin 4], observed : Bool[Fin 4], first : Bool[Fin 4], innovation_sd : Real, white_sd : Real, rho : Real) : Bool !{} =
    let p : ArPlusWhite.Parameters = {innovation_sd = innovation_sd, white_sd = white_sd, rho = rho}
    let product <- S.factorizes[4](ArPlusWhite, p, residual, observed, first)
    let marginal <- S.marginal_consistent[4](ArPlusWhite, p, residual, observed, first)
    let explosive : ArPlusWhite.Parameters = {innovation_sd = innovation_sd, white_sd = white_sd, rho = 1.5}
    let refused <- S.log_density[4](ArPlusWhite, explosive, residual, observed, first)
    let infinity <- Math.inf()
    return product && marginal && refused == 0.0 - infinity

property "the chain is the product of its one-step predictions, its masked densities are marginals of one joint law, and it refuses an explosive slow process" [numbers=float64, cases=30, seed=53] forall (residual : Real[Fin 4], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, true], [false, true, true, false]], first : Bool[Fin 4] in [[true, false, false, false], [true, false, true, false]], innovation_sd : Real in [1/2, 1], white_sd : Real in [1/4, 2], rho : Real in [-4/5, 0, 1/2]) =
    expect white_factorizes(residual, observed, first, innovation_sd, white_sd, rho)
```


## References

- Purdon, P. L., & Weisskoff, R. M. (1998). Effect of temporal autocorrelation due to physiological noise and stimulus paradigm on voxel-level false-positive rates in fMRI. *Human Brain Mapping*, 6(4), 239–249. [doi:10.1002/(SICI)1097-0193(1998)6:4<239::AID-HBM4>3.0.CO;2-4](https://doi.org/10.1002/%28SICI%291097-0193%281998%296:4%3C239::AID-HBM4%3E3.0.CO;2-4)
