---
title: "Latency laws"
description: "Log-normal, ex-Gaussian, Wald, gamma, and Weibull distributions of response times, each packaged as an instance of the latency-law interface."
---

A model of response times must choose a family of distributions. Distributions of response times are skewed to the right, and several families are in common use for them. This module states five of them as instances of the [`LatencyLaw` interface](../chronometry.qvr.md#latency-laws), and it exports each with the program that records a time from it.

The table gives the parameters of each exported law, the distribution that they define and its mean.

| Module | Parameters | Law of $T$ | Mean |
|---|---|---|---|
| `LogNormalLaw` | $\mu$, $\sigma$ | $\log T \sim \mathcal{N}(\mu, \sigma^2)$ | $e^{\mu + \sigma^2/2}$ |
| `ExGaussianLaw` | $\mu$, $\sigma$, $\tau$ | $T = X + Y$ with $X \sim \mathcal{N}(\mu, \sigma^2)$ and $Y$ exponential with mean $\tau$ | $\mu + \tau$ |
| `Wald` | $v$, $a$ | first time at which $v t + B_t = a$, for Brownian motion $B$ | $a/v$ |
| `GammaLaw` | $k$, $\beta$ | density proportional to $t^{k-1} e^{-\beta t}$ | $k/\beta$ |
| `WeibullLaw` | $k$, $\lambda$ | $P(T > t) = e^{-(t/\lambda)^k}$ | $\lambda\,\Gamma(1 + 1/k)$ |

The parameter records use the field names `mu`, `sigma` and `tau`; `drift` for $v$ and `threshold` for $a$; `shape` and `rate` for the gamma law; and `shape` and `scale` for the Weibull law. Each `valid` requires every scale, rate, shape, drift and threshold to be positive and finite and every location to be finite.

The Wald law describes a process that accumulates evidence at rate $v$, with unit diffusion, until it reaches a threshold $a$. It is inverse Gaussian with mean $a/v$ and shape $a^2$. The [`accumulators`](https://github.com/aaronstevenwhite/process-models/tree/v0.1.0/packages/accumulators) package of the Process models workspace treats processes with more than one possible response.

The ex-Gaussian gives some probability to negative times. When that probability is not negligible, a model of positive latencies should condition on $T > 0$, which [`Selected`](composition.qvr.md) does.

The block below states each family once, as a module ascribed to `LatencyLaw`: `LogNormalFamily`, `ExGaussianFamily`, `WaldFamily`, `GammaFamily` and `WeibullFamily`. Each law of the table is `C.Recorded` applied to its family, and it is thus a `RecordedLatency` whose `record` observes a time under the `law` of that family. The type checker establishes that each family implements the signature.

```qvr
import chronometry as C
import std.math as M

module LogNormalFamily : C.LatencyLaw
    record Parameters {mu : Real, sigma : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return LogNormal(loc=p.mu, scale=p.sigma)
    export define valid(p : Params) : Bool !{} =
        let location <- M.finite(p.mu)
        let spread <- C.positive(p.sigma)
        return location && spread

module ExGaussianFamily : C.LatencyLaw
    record Parameters {mu : Real, sigma : Real, tau : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return ExGaussian(loc=p.mu, scale=p.sigma, rate=1.0 / p.tau)
    export define valid(p : Params) : Bool !{} =
        let location <- M.finite(p.mu)
        let spread <- C.positive(p.sigma)
        let tail <- C.positive(p.tau)
        return location && spread && tail

module WaldFamily : C.LatencyLaw
    record Parameters {drift : Real, threshold : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return InverseGaussian(mu=p.threshold / p.drift, shape=p.threshold * p.threshold)
    export define valid(p : Params) : Bool !{} =
        let drift <- C.positive(p.drift)
        let threshold <- C.positive(p.threshold)
        return drift && threshold

module GammaFamily : C.LatencyLaw
    record Parameters {shape : Real, rate : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return Gamma(concentration=p.shape, rate=p.rate)
    export define valid(p : Params) : Bool !{} =
        let shape <- C.positive(p.shape)
        let rate <- C.positive(p.rate)
        return shape && rate

module WeibullFamily : C.LatencyLaw
    record Parameters {shape : Real, scale : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return Weibull(concentration=p.shape, scale=p.scale)
    export define valid(p : Params) : Bool !{} =
        let shape <- C.positive(p.shape)
        let scale <- C.positive(p.scale)
        return shape && scale

export LogNormalFamily
export ExGaussianFamily
export WaldFamily
export GammaFamily
export WeibullFamily

# Each family with the program that records a time from its law.
export module LogNormalLaw = C.Recorded(LogNormalFamily)
export module ExGaussianLaw = C.Recorded(ExGaussianFamily)
export module Wald = C.Recorded(WaldFamily)
export module GammaLaw = C.Recorded(GammaFamily)
export module WeibullLaw = C.Recorded(WeibullFamily)
```

The property below applies `record_laws` of the [root module](../chronometry.qvr.md#the-law-of-a-recorded-latency) to each of the five recorded laws at one setting of its parameters, at three times and two interval widths (6 assignments). At those points it checks that each `record` weighs an exact time by the log density of its law and a censored time by the log mass of the recorded event.

The tests of [`chronometry.events`](events.qvr.md) and [`chronometry.composition`](composition.qvr.md) evaluate the log-normal and Weibull laws numerically. The first three tests below check the other three laws against closed forms to within $10^{-12}$: the ex-Gaussian density with $\mu = 0.3$, $\sigma = 0.8$ and $\tau = 2$ at $t = 1$, the Wald density with drift 2 and threshold 3 at $1.5$ and at $1$, and the gamma density and survival function with shape 2 and rate 3 at $0.7$. These tests call each law module directly, since `laws` cannot import `events` without a cycle.

The last test runs the `valid` check of each of the five laws on one valid setting and on settings with a zero, a negative, an infinite and an undefined parameter.

```qvr
define recorded_laws(time : Real, width : Real) : Bool !{} =
    let upper = time + width
    let lognormal <- C.record_laws(LogNormalLaw, {mu = -1.0, sigma = 0.5}, time, upper)
    let exgaussian <- C.record_laws(ExGaussianLaw, {mu = 0.3, sigma = 0.8, tau = 2.0}, time, upper)
    let wald <- C.record_laws(Wald, {drift = 2.0, threshold = 3.0}, time, upper)
    let gamma <- C.record_laws(GammaLaw, {shape = 2.0, rate = 3.0}, time, upper)
    let weibull <- C.record_laws(WeibullLaw, {shape = 1.5, scale = 0.8}, time, upper)
    return lognormal && exgaussian && wald && gamma && weibull

property "each recorded law weighs a time by the density or the mass its code names" [numbers=float64] forall (time : Real in [1/5, 7/10, 2], width : Real in [1/10, 1]) =
    expect recorded_laws(time, width)

define ex_gaussian_density() : Bool !{} =
    let p : ExGaussianLaw.Params = {mu = 0.3, sigma = 0.8, tau = 2.0}
    let law <- ExGaussianLaw.law(p)
    let value = weight_value(log_prob(law, 1.0))
    return abs(value - (-log(2.0) - 0.27 - 0.3818367005703773)) < 1e-12

define wald_density() : Bool !{} =
    let p : Wald.Params = {drift = 2.0, threshold = 3.0}
    let law <- Wald.law(p)
    let at_mean = weight_value(log_prob(law, 1.5))
    let off_mean = weight_value(log_prob(law, 1.0))
    let expected_mean = 0.5 * log(9.0 / (2.0 * 3.141592653589793 * 3.375))
    let expected_off = 0.5 * log(9.0 / (2.0 * 3.141592653589793)) - 0.5
    return abs(at_mean - expected_mean) < 1e-12 && abs(off_mean - expected_off) < 1e-12

define gamma_density() : Bool !{} =
    let p : GammaLaw.Params = {shape = 2.0, rate = 3.0}
    let upper <- M.inf()
    let law <- GammaLaw.law(p)
    let density = weight_value(log_prob(law, 0.7))
    let survival = weight_value(log_mass(Restrict(base=law, low=0.7, high=upper)))
    return abs(density - (log(6.3) - 2.1)) < 1e-12 && abs(survival - (log(3.1) - 2.1)) < 1e-12

define validity_checks() : Bool !{} =
    let infinity <- M.inf()
    let nan = infinity - infinity
    let lognormal_ok <- LogNormalLaw.valid({mu = -1.0, sigma = 1.0})
    let lognormal_zero <- LogNormalLaw.valid({mu = 0.0, sigma = 0.0})
    let lognormal_negative <- LogNormalLaw.valid({mu = 0.0, sigma = -1.0})
    let lognormal_infinite <- LogNormalLaw.valid({mu = infinity, sigma = 1.0})
    let lognormal_nan <- LogNormalLaw.valid({mu = 0.0, sigma = nan})
    let ex_ok <- ExGaussianLaw.valid({mu = -1.0, sigma = 1.0, tau = 2.0})
    let ex_zero <- ExGaussianLaw.valid({mu = 0.0, sigma = 1.0, tau = 0.0})
    let ex_negative <- ExGaussianLaw.valid({mu = 0.0, sigma = -1.0, tau = 2.0})
    let ex_infinite <- ExGaussianLaw.valid({mu = 0.0, sigma = 1.0, tau = infinity})
    let ex_nan <- ExGaussianLaw.valid({mu = nan, sigma = 1.0, tau = 2.0})
    let wald_ok <- Wald.valid({drift = 2.0, threshold = 3.0})
    let wald_zero <- Wald.valid({drift = 0.0, threshold = 3.0})
    let wald_negative <- Wald.valid({drift = 2.0, threshold = -3.0})
    let wald_infinite <- Wald.valid({drift = infinity, threshold = 3.0})
    let wald_nan <- Wald.valid({drift = 2.0, threshold = nan})
    let gamma_ok <- GammaLaw.valid({shape = 2.0, rate = 3.0})
    let gamma_zero <- GammaLaw.valid({shape = 0.0, rate = 3.0})
    let gamma_negative <- GammaLaw.valid({shape = 2.0, rate = -3.0})
    let gamma_infinite <- GammaLaw.valid({shape = 2.0, rate = infinity})
    let gamma_nan <- GammaLaw.valid({shape = nan, rate = 3.0})
    let weibull_ok <- WeibullLaw.valid({shape = 2.0, scale = 1.0})
    let weibull_zero <- WeibullLaw.valid({shape = 2.0, scale = 0.0})
    let weibull_negative <- WeibullLaw.valid({shape = -2.0, scale = 1.0})
    let weibull_infinite <- WeibullLaw.valid({shape = infinity, scale = 1.0})
    let weibull_nan <- WeibullLaw.valid({shape = 2.0, scale = nan})
    let accepted = lognormal_ok && ex_ok && wald_ok && gamma_ok && weibull_ok
    let refused = lognormal_zero || lognormal_negative || lognormal_infinite || lognormal_nan || ex_zero || ex_negative || ex_infinite || ex_nan || wald_zero || wald_negative || wald_infinite || wald_nan || gamma_zero || gamma_negative || gamma_infinite || gamma_nan || weibull_zero || weibull_negative || weibull_infinite || weibull_nan
    return accepted && not refused

test "the ex-Gaussian law maps its tail mean to the exponential rate" [numbers=float64] =
    expect ex_gaussian_density()

test "the Wald law has mean threshold over drift and shape threshold squared" [numbers=float64] =
    expect wald_density()

test "the gamma law takes its shape as concentration and its rate as rate" [numbers=float64] =
    expect gamma_density()

test "each law refuses a zero, negative, infinite, or undefined parameter" [numbers=float64] =
    expect validity_checks()
```

## The log-normal law as a pushforward

The table defines the log-normal law through $\log T \sim \mathcal{N}(\mu, \sigma^2)$, that is, as the image of a normal law under the exponential map. The property below checks that `LogNormalLaw` is that image: at three times, three locations and three scales (27 assignments), the log density of `LogNormalLaw.law(p)` equals that of `Transformed(Normal(mu, sigma), Exp)` to within $10^{-10}$ relative to its size. The transformed law applies the change of variables itself, so the agreement also checks the term $-\log t$ that the closed forms in the tests of [`chronometry.events`](events.qvr.md) include.

```qvr
define pushforward(t : Real, mu : Real, sigma : Real) : Bool !{} =
    let p : LogNormalLaw.Params = {mu = mu, sigma = sigma}
    let law <- LogNormalLaw.law(p)
    let declared = weight_value(log_prob(law, t))
    let image = weight_value(log_prob(Transformed(base=Normal(loc=mu, scale=sigma), transforms=Exp), t))
    return abs(declared - image) <= 1e-10 * (1.0 + abs(image))

property "the log-normal law is the exponential image of the normal law" [numbers=float64] forall (t : Real in [1/4, 1, 7/2], mu : Real in [-1, 0, 1/2], sigma : Real in [3/10, 1, 2]) =
    expect pushforward(t, mu, sigma)
```
