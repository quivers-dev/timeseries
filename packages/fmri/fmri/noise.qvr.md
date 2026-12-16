# Autoregressive noise with independent measurement error

Let the observational error be $Y_t=A_t+W_t$, where
$A_t=\rho A_{t-1}+U_t$, and $U_t$ and $W_t$ are independent Gaussian
white noise. The covariance at lag $h$ is
$\sigma_a^2\rho^{|h|}/(1-\rho^2)+\sigma_w^2\mathbb 1[h=0]$.

Applying $1-\rho L$ to $Y_t$ gives an MA(1) process. Its variance is
$K=\sigma_a^2+\sigma_w^2(1+\rho^2)$, and its lag-one covariance is
$q=-\rho\sigma_w^2$. The innovation variance
$v=(K+\sqrt{K^2-4q^2})/2$ and MA coefficient $q/v$ identify the
equivalent ARMA(1,1) process. The calculation forms $K-2|q|$ and
$K+2|q|$ from squared sums to avoid subtraction near $|\rho|=1$.
The equivalent process uses the same innovation likelihood for observed,
missing, and run-start volumes.

```qvr
import observation.series as S

export module ArPlusWhite : S.SeriesNoise
    export family Parameters : Type = {innovation_sd : Real, white_sd : Real, rho : Real}

    define equivalent(p : Parameters) : S.Arma11.Parameters !{} =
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
                    S.Arma11.valid(arma)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        if p.innovation_sd == 0.0 then
            S.Iid.log_density[n](p.white_sd, residual, observed, first)
        else
            if p.white_sd == 0.0 then
                S.Ar1.log_density[n]({innovation_sd = p.innovation_sd, rho = p.rho}, residual, observed, first)
            else
                let arma <- equivalent(p)
                S.Arma11.log_density[n](arma, residual, observed, first)
```

For positive definite covariance $V=LL^\top$, multiplying observations by
$L^{-1}$ gives unit covariance. The triangular solve finds that transform
without separately inverting (V).

```qvr
export define whitening[n : Nat](covariance : Real[Fin n, Fin n]) : Real[Fin n, Fin n] !{} =
    let lower = cholesky(covariance)
    let identity = diag(for i : Fin n. 1.0)
    return triangular_solve(lower, identity, lower=true)
```

## Tests

With $\rho=1/2$, unit state innovation and half-unit measurement scale,
the covariance at lags zero, one, and two is $19/12, 2/3, 1/3$. A
three-volume covariance factor gives an independent score. With zero
measurement noise, the first and third volumes have the same score as
the base AR(1) process with the middle volume missing.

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
```
