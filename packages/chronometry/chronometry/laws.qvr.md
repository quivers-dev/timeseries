# Latency laws

The log-normal law draws a normal log duration with center $\mu$ and
standard deviation $\sigma$. The ex-Gaussian adds an independent
exponential component with mean $\tau$ to a normal component. The Wald
law is the first-passage time to threshold $a>0$ for Brownian motion with
positive drift $v$ and unit diffusion variance. It has inverse Gaussian
parameters $(a/v,a^2)$. The gamma instance uses shape and rate. The
Weibull instance uses shape and scale.

The instances compose with [event scoring](events.qvr.md). The ex-Gaussian
law is defined on the real line, so a model that conditions on a positive
time must normalize by the corresponding interval mass.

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
