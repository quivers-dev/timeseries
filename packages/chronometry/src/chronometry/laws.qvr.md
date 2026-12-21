---
title: "Latency laws"
description: "Log-normal, ex-Gaussian, Wald, gamma, and Weibull distributions of response times, each packaged as an instance of the latency-law interface."
---

Which distribution should a model assign to a response time? Distributions of response times are skewed to the right, and several families are in common use for them. This module gives five as instances of the [`LatencyLaw` interface](../chronometry.qvr.md#latency-laws).

The table gives the parameters of each module, the law that they define and its mean.

| Module | Parameters | Law of $T$ | Mean |
|---|---|---|---|
| `LogNormalLaw` | $\mu$, $\sigma$ | $\log T \sim \mathcal{N}(\mu, \sigma^2)$ | $e^{\mu + \sigma^2/2}$ |
| `ExGaussianLaw` | $\mu$, $\sigma$, $\tau$ | $T = X + Y$ with $X \sim \mathcal{N}(\mu, \sigma^2)$ and $Y$ exponential with mean $\tau$ | $\mu + \tau$ |
| `Wald` | $v$, $a$ | first time at which $v t + B_t = a$, for Brownian motion $B$ | $a/v$ |
| `GammaLaw` | $k$, $\beta$ | density proportional to $t^{k-1} e^{-\beta t}$ | $k/\beta$ |
| `WeibullLaw` | $k$, $\lambda$ | $P(T > t) = e^{-(t/\lambda)^k}$ | $\lambda\,\Gamma(1 + 1/k)$ |

The parameter records use the field names `mu`, `sigma` and `tau`; `drift` for $v$ and `threshold` for $a$; `shape` and `rate` for the gamma law; and `shape` and `scale` for the Weibull law. Each `valid` requires every scale, rate, shape, drift and threshold to be positive and finite and every location to be finite.

The Wald law describes a process that accumulates evidence at rate $v$, with unit diffusion, until it reaches a threshold $a$. It is inverse Gaussian with mean $a/v$ and shape $a^2$. [`accumulators`](https://github.com/aaronstevenwhite/process-models/blob/main/packages/accumulators/src/accumulators.qvr.md) treats processes with more than one possible response.

The ex-Gaussian gives some probability to negative times. When that probability is not negligible, a model of positive latencies should condition on $T > 0$, which [`Selected`](composition.qvr.md) does.

The block below defines the five modules. The type checker establishes that each implements the signature. The tests of [`chronometry.events`](events.qvr.md) and [`chronometry.composition`](composition.qvr.md) evaluate the log-normal and Weibull laws numerically, and no test in the package evaluates the other three.

```qvr
import chronometry as C
import std.math as M

module LogNormalLaw : C.LatencyLaw
    record Parameters {mu : Real, sigma : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return LogNormal(loc=p.mu, scale=p.sigma)
    export define valid(p : Params) : Bool !{} =
        let location <- M.finite(p.mu)
        let spread <- C.positive(p.sigma)
        return location && spread

module ExGaussianLaw : C.LatencyLaw
    record Parameters {mu : Real, sigma : Real, tau : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return ExGaussian(loc=p.mu, scale=p.sigma, rate=1.0 / p.tau)
    export define valid(p : Params) : Bool !{} =
        let location <- M.finite(p.mu)
        let spread <- C.positive(p.sigma)
        let tail <- C.positive(p.tau)
        return location && spread && tail

module Wald : C.LatencyLaw
    record Parameters {drift : Real, threshold : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return InverseGaussian(mu=p.threshold / p.drift, shape=p.threshold * p.threshold)
    export define valid(p : Params) : Bool !{} =
        let drift <- C.positive(p.drift)
        let threshold <- C.positive(p.threshold)
        return drift && threshold

module GammaLaw : C.LatencyLaw
    record Parameters {shape : Real, rate : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return Gamma(concentration=p.shape, rate=p.rate)
    export define valid(p : Params) : Bool !{} =
        let shape <- C.positive(p.shape)
        let rate <- C.positive(p.rate)
        return shape && rate

module WeibullLaw : C.LatencyLaw
    record Parameters {shape : Real, scale : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return Weibull(concentration=p.shape, scale=p.scale)
    export define valid(p : Params) : Bool !{} =
        let shape <- C.positive(p.shape)
        let scale <- C.positive(p.scale)
        return shape && scale

export LogNormalLaw
export ExGaussianLaw
export Wald
export GammaLaw
export WeibullLaw
```
