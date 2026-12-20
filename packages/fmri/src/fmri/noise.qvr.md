---
title: "Autoregressive noise with independent measurement error"
description: "Scores fMRI residuals under AR(1) plus white noise via the equivalent ARMA(1,1) process, and whitens any noise covariance."
---

Noise in fMRI has at least two sources. Slow drifts and physiological fluctuations are correlated from one volume to the next, while thermal noise in the scanner is not. A first-order autoregression alone cannot represent their sum, since it forces the correlation to decay geometrically from lag zero ([Purdon & Weisskoff, 1998](https://doi.org/10.1002/%28SICI%291097-0193%281998%296:4%3C239::AID-HBM4%3E3.0.CO;2-4)). This module scores a series under the sum.

## The model and its equivalent ARMA process

Let the residual be $Y_t = A_t + W_t$, where

$$A_t = \rho A_{t-1} + U_t, \qquad U_t \sim \mathcal{N}(0, \sigma_a^2), \qquad W_t \sim \mathcal{N}(0, \sigma_w^2),$$

with all $U_t$ and $W_t$ independent. The covariance at lag $h$ is

$$\operatorname{Cov}(Y_t, Y_{t+h}) = \frac{\sigma_a^2\, \rho^{|h|}}{1 - \rho^2} + \sigma_w^2\, [h = 0].$$

Subtracting $\rho Y_{t-1}$ from $Y_t$ gives $U_t + W_t - \rho W_{t-1}$, which has variance and lag-one covariance

$$K = \sigma_a^2 + \sigma_w^2 (1 + \rho^2), \qquad q = -\rho\, \sigma_w^2,$$

and is uncorrelated at longer lags. It is thus a first-order moving average, and $Y$ is an ARMA(1,1) process with the same $\rho$, innovation variance $v$, and moving-average coefficient $\theta$, where

$$v = \frac{K + \sqrt{K^2 - 4q^2}}{2} = \frac{\big(\sqrt{K - 2|q|} + \sqrt{K + 2|q|}\big)^2}{4}, \qquad \theta = \frac{q}{v}.$$

The implementation uses the second form with $K \mp 2|q| = \sigma_a^2 + \sigma_w^2(1 \mp |\rho|)^2$, which involves no subtraction of nearly equal numbers when $|\rho|$ is near one. `ArPlusWhite` then scores the series with [`Arma11`](https://github.com/quivers-dev/timeseries/blob/main/packages/observation/src/observation/series/arma.qvr.md), including its treatment of missing volumes and run starts. Both representations have the same joint Gaussian law, so the difference of masked log densities gives the conditional log density. When either variance is zero, the model is the remaining component alone.

```qvr
import observation.series as S
import observation.series.arma as Arma

export module ArPlusWhite : S.ConditionalSeriesNoise
    export family Parameters : Type = {innovation_sd : Real, white_sd : Real, rho : Real}

    define equivalent(p : Parameters) : Arma.Arma11.Parameters !{} =
        let state = p.innovation_sd * p.innovation_sd
        let white = p.white_sd * p.white_sd
        let lower = 1.0 - abs(p.rho)
        let upper = 1.0 + abs(p.rho)
        let small = state + white * lower * lower
        let large = state + white * upper * upper
        let variance = 0.25 * small + 0.25 * large + 0.5 * sqrt(small) * sqrt(large)
        return {innovation_sd = sqrt(variance), ar = p.rho, ma = -p.rho * white / variance}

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

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        if p.innovation_sd == 0.0 then
            S.Iid.log_density[n](p.white_sd, residual, observed, first)
        else
            if p.white_sd == 0.0 then
                S.Ar1.log_density[n]({innovation_sd = p.innovation_sd, rho = p.rho}, residual, observed, first)
            else
                let arma <- equivalent(p)
                Arma.Arma11.log_density[n](arma, residual, observed, first)

    export define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        S.conditional_from_marginals[n](residual, conditioning, held_out, marginal)
    where
        define marginal(values : Real[Fin n], mask : Bool[Fin n]) : Real !{} =
            log_density[n](p, values, mask, first)
```

## Whitening

An alternative to scoring one step at a time is to transform the whole series so that its noise is independent. If the noise has covariance $V = L L^{\mathsf T}$, with $L$ lower triangular, then $L^{-1} y$ has the identity as its covariance, and applying $L^{-1}$ to both the data and the design turns generalized into ordinary least squares. `whitening` returns $L^{-1}$. Its cost grows with the cube of the number of volumes, while the ARMA likelihood takes linear time.

```qvr
export define whitening[n : Nat](covariance : Real[Fin n, Fin n]) : Real[Fin n, Fin n] !{} =
    let lower = cholesky(covariance)
    let identity = diag(for i : Fin n. 1.0)
    return triangular_solve(lower, identity, lower=true)
```

## Examples

With $\rho = 1/2$, $\sigma_a = 1$, and $\sigma_w = 1/2$, the covariances at lags zero, one, and two are $4/3 + 1/4 = 19/12$, $2/3$, and $1/3$. The first test compares the ARMA score of three volumes with the Gaussian density computed from this covariance matrix and the whitening transformation. The second sets $\sigma_w = 0$ and checks that the score with a missing volume is that of the AR(1) model. The third scores the earliest volume given only the last and checks the predicted mean and variance from the same dense covariance.

```qvr
define dense_example() : Bool !{} =
    let p : ArPlusWhite.Parameters = {innovation_sd = 1.0, white_sd = 0.5, rho = 0.5}
    let covariance : Real[Fin 3, Fin 3] = [[19.0 / 12.0, 2.0 / 3.0, 1.0 / 3.0], [2.0 / 3.0, 19.0 / 12.0, 2.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0, 19.0 / 12.0]]
    let residual : Real[Fin 3] = [2.0, -0.25, 0.5]
    let score <- ArPlusWhite.log_density[3](p, residual, [true, true, true], [true, false, false])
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
    let score <- ArPlusWhite.log_density[3](p, residual, observed, first)
    let expected <- S.Ar1.log_density[3]({innovation_sd = 1.0, rho = 0.5}, residual, observed, first)
    return abs(score - expected) < 1e-12

test "AR plus white noise matches a dense covariance and its zero-white limit" [numbers=float64] =
    expect dense_example()
    expect missing_example()

define conditional_example() : Bool !{} =
    let p : ArPlusWhite.Parameters = {innovation_sd = 1.0, white_sd = 0.5, rho = 0.5}
    let score <- ArPlusWhite.conditional_log_density[3](p, [2.0, -0.25, 0.5], [false, false, true], [true, false, false], [true, false, false])
    let variance = 19.0 / 12.0
    let covariance = 1.0 / 3.0
    let expected <- S.normal(2.0, covariance * 0.5 / variance, sqrt(variance - covariance * covariance / variance))
    return abs(score - expected) < 1e-12

test "conditional AR plus white noise agrees with the dense covariance through a gap" [numbers=float64] =
    expect conditional_example()
```

## References

- Purdon, P. L., & Weisskoff, R. M. (1998). Effect of temporal autocorrelation due to physiological noise and stimulus paradigm on voxel-level false-positive rates in fMRI. *Human Brain Mapping*, 6(4), 239–249. [doi:10.1002/(SICI)1097-0193(1998)6:4<239::AID-HBM4>3.0.CO;2-4](https://doi.org/10.1002/%28SICI%291097-0193%281998%296:4%3C239::AID-HBM4%3E3.0.CO;2-4)
