---
title: "Hemodynamic responses"
description: "Double-gamma, perturbation, and linearized vascular response bases whose closed-form integrals allow exact convolution at scan times."
---

The blood oxygenation signal rises for several seconds after a brief event, falls, and undershoots its baseline. If the responses to successive events add, then the predicted signal is the convolution of the events with a hemodynamic response function (HRF). This module defines HRFs and provides what is needed to convolve them exactly.

Let $h$ be a response as a function of lag and $H(\ell) = \int_{-\infty}^{\ell} h(t)\,\mathrm{d}t$ its integral. An event at time $a$ contributes $h(t - a)$ at time $t$. A stimulus that is held from $a$ to $b$ contributes

$$\int_a^b h(t - s)\,\mathrm{d}s = H(t - a) - H(t - b).$$

With both functions available in closed form, the prediction can be evaluated at the times the scanner measured, without first sampling the stimulus on a fine grid. A `ResponseBasis` provides the two for one or more functions at once, so that a response can be modeled as a weighted sum of them.

```qvr
import convolution.linear as L
import std.math as Math
import fmri.vascular as Vascular

export signature ResponseBasis
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define values(p : Parameters, lag : Real) : Real[Component] !{}
    define integrals(p : Parameters, lag : Real) : Real[Component] !{}
```

## The Erlang integral

For a gamma density with integer shape $k$ and unit scale, the integral has a finite form,

$$H(\ell) = 1 - e^{-\ell} \sum_{j=0}^{k-1} \frac{\ell^j}{j!}, \qquad \ell > 0.$$

`erlang_cdf[order]` computes it for $k = \mathtt{order} + 1$, summing in log space.

```qvr
#! The Erlang CDF with shape order + 1 and unit scale.
export define erlang_cdf[order : Nat](lag : Real) : Real !{} =
    let bound <- Math.inf()
    if lag <= 0.0 then
        return 0.0
    else
        if lag == bound then
            return 1.0
        else
            let terms = for j : Fin nat_add(order, 1). real(j) * log(lag) - lgamma(real(j) + 1.0)
            return -expm1(min(logsumexp(terms) - lag, 0.0))

```

## The double-gamma response

The most common HRF is the difference of two gamma densities ([Friston et al., 1998](https://doi.org/10.1006/nimg.1997.0306)), one for the peak and one for the undershoot,

$$h(\ell) = g(\ell - \delta;\, d_1, w_1) - \frac{1}{r}\, g(\ell - \delta;\, d_2, w_2),$$

where $\delta$ is an onset and $r$ the ratio of the two areas. Each density is parameterized by a delay $d$ and a dispersion $w$, both in seconds,

$$g(\ell;\, d, w) = \frac{1}{w\,\Gamma(d/w)} \Big(\frac{\ell}{w}\Big)^{d/w - 1} e^{-\ell/w}, \qquad \ell > 0.$$

This is a gamma density with shape $d/w$ and scale $w$, so its mean is $d$ and its variance $dw$. The integral of $h$ over all lags is $1 - 1/r$.

```qvr
define positive_finite(x : Real) : Bool !{} =
    let bound <- Math.inf()
    return x > 0.0 && x < bound

define gamma_density(shape : Real, scale : Real, lag : Real) : Real !{} =
    let scaled = lag / scale
    let bound <- Math.inf()
    if scaled < bound then
        return exp((shape - 1.0) * log(scaled) - scaled - lgamma(shape)) / scale
    else
        return 0.0

export module GammaDifference : ResponseBasis
    export object Component : {response}
    export family Parameters : Type = {peak_delay : Real, undershoot_delay : Real, peak_dispersion : Real, undershoot_dispersion : Real, ratio : Real, onset : Real}

    export define valid(p : Parameters) : Bool !{} =
        let peak <- positive_finite(p.peak_delay)
        let undershoot <- positive_finite(p.undershoot_delay)
        let peak_width <- positive_finite(p.peak_dispersion)
        let undershoot_width <- positive_finite(p.undershoot_dispersion)
        let ratio <- positive_finite(p.ratio)
        let onset <- Math.finite(p.onset)
        return peak && undershoot && peak_width && undershoot_width && ratio && onset

    export define values(p : Parameters, lag : Real) : Real[Component] !{} =
        let shifted = lag - p.onset
        if shifted > 0.0 then
            let peak <- gamma_density(p.peak_delay / p.peak_dispersion, p.peak_dispersion, shifted)
            let undershoot <- gamma_density(p.undershoot_delay / p.undershoot_dispersion, p.undershoot_dispersion, shifted)
            return [peak - undershoot / p.ratio]
        else
            return [0.0]

    export define integrals(p : Parameters, lag : Real) : Real[Component] !{} =
        let shifted = lag - p.onset
        if shifted > 0.0 then
            let peak = gammainc(p.peak_delay / p.peak_dispersion, shifted / p.peak_dispersion)
            let undershoot = gammainc(p.undershoot_delay / p.undershoot_dispersion, shifted / p.undershoot_dispersion)
            return [peak - undershoot / p.ratio]
        else
            return [0.0]

export define double_gamma(p : GammaDifference.Parameters, lag : Real) : Real !{} =
    let value <- GammaDifference.values(p, lag)
    return sum(value)

export define double_gamma_integral(p : GammaDifference.Parameters, lag : Real) : Real !{} =
    let value <- GammaDifference.integrals(p, lag)
    return sum(value)
```


## Variation in onset and width

Responses differ across regions and people. A common way to allow for this, without fitting a nonlinear model, is to add columns that approximate the effect of a change in onset and in width (Friston et al., 1998). `GammaPerturbations` gives the reference response $h$ with two finite differences,

$$\frac{h - h_{\delta + \Delta}}{\Delta}, \qquad \frac{h - h_{w_1 + \Delta'}}{\Delta'},$$

where $h_{\delta + \Delta}$ has its onset delayed by $\Delta$ and $h_{w_1 + \Delta'}$ has its peak dispersion increased by $\Delta'$. The first approximates the derivative of $h$ with respect to time. A regression on the three columns then approximates a response whose onset and width differ slightly from the reference.

[SPM12](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_get_bf.m) uses the same differences, with $\Delta = 1$ and $\Delta' = 0.01$ seconds. It also normalizes each sampled response and orthogonalizes the columns, which this module does not, so coefficients from the two are on different scales. Finite impulse response, Fourier, and spline bases are in [`convolution`](https://github.com/quivers-dev/timeseries/blob/main/packages/convolution/src/convolution.qvr.md).

```qvr
export module GammaPerturbations : ResponseBasis
    export object Component : {response, onset, dispersion}
    export family Parameters : Type = {reference : GammaDifference.Parameters, onset_step : Real, dispersion_step : Real}

    define alternatives(p : Parameters) : GammaDifference.Parameters * GammaDifference.Parameters !{} =
        let baseline = p.reference
        let later = (baseline \ onset) ++ {onset = baseline.onset + p.onset_step}
        let wider = (baseline \ peak_dispersion) ++ {peak_dispersion = baseline.peak_dispersion + p.dispersion_step}
        return (later, wider)

    export define valid(p : Parameters) : Bool !{} =
        let (later, wider) <- alternatives(p)
        let reference <- GammaDifference.valid(p.reference)
        let valid_later <- GammaDifference.valid(later)
        let valid_wider <- GammaDifference.valid(wider)
        let onset <- positive_finite(p.onset_step)
        let dispersion <- positive_finite(p.dispersion_step)
        return reference && valid_later && valid_wider && onset && dispersion

    export define values(p : Parameters, lag : Real) : Real[Component] !{} =
        let (later, wider) <- alternatives(p)
        let center <- GammaDifference.values(p.reference, lag)
        let delayed <- GammaDifference.values(later, lag)
        let dispersed <- GammaDifference.values(wider, lag)
        let h = sum(center)
        return [h, (h - sum(delayed)) / p.onset_step, (h - sum(dispersed)) / p.dispersion_step]

    export define integrals(p : Parameters, lag : Real) : Real[Component] !{} =
        let (later, wider) <- alternatives(p)
        let center <- GammaDifference.integrals(p.reference, lag)
        let delayed <- GammaDifference.integrals(later, lag)
        let dispersed <- GammaDifference.integrals(wider, lag)
        let h = sum(center)
        return [h, (h - sum(delayed)) / p.onset_step, (h - sum(dispersed)) / p.dispersion_step]
```

## Responses derived from a vascular model

A [vascular model](vascular.qvr.md) is nonlinear, but its response to a weak input is linear and can be used as an HRF. If the model near rest has state derivative $A$, input derivative $b$, and readout gradient $c$, then

$$h(\ell) = c^{\mathsf T} e^{A\ell}\, b, \qquad H(\ell) = c^{\mathsf T} \int_0^{\ell} e^{As}\, b\,\mathrm{d}s, \qquad \ell \geq 0.$$

The integral is computed from the exponential of an augmented matrix,

$$
\exp\!\left(\ell\begin{pmatrix}A&b\\0&0\end{pmatrix}\right) = \begin{pmatrix} e^{A\ell} & \int_0^{\ell} e^{As}\,b\,\mathrm{d}s\\ 0 & 1\end{pmatrix},
$$

which does not require $A$ to be invertible. [`convolution.linear`](https://github.com/quivers-dev/timeseries/blob/main/packages/convolution/src/convolution/linear.qvr.md) gives the construction. The parameters of the response are then those of the physiological model, such as the transit time of blood, instead of delays and dispersions.

```qvr
export module Linearized(V : Vascular.VascularModel) : ResponseBasis
    export object Component : {response}
    export family Parameters : Type = V.Parameters
    module Response = L.LinearResponse(V)

    export define valid(p : Parameters) : Bool !{} =
        V.valid(p)

    export define values(p : Parameters, lag : Real) : Real[Component] !{} =
        let m <- V.linearization(p)
        let response <- Response.impulse(m.dynamics, m.drive, m.readout, lag)
        return [response]

    export define integrals(p : Parameters, lag : Real) : Real[Component] !{} =
        let m <- V.linearization(p)
        let integral <- Response.antiderivative(m.dynamics, m.drive, m.readout, lag)
        return [integral]

```

## Tests

At an integer shape the Erlang form is the regularized incomplete gamma function, so the property compares `erlang_cdf[3]` with `gammainc` at shape four over drawn lags, including negative ones. The double-gamma response is zero before its onset, and its integral approaches $1 - 1/r$ at long lags.

```qvr
define erlang_matches_gamma(lag : Real) : Bool !{} =
    let closed <- erlang_cdf[3](lag)
    let incomplete = select(lag > 0.0, gammainc(4.0, max(lag, 0.0)), 0.0)
    return abs(closed - incomplete) <= 1e-12

property "the Erlang form equals the incomplete gamma function at shape four" [numbers=float64, cases=60, seed=19] forall (lag : Real) =
    expect erlang_matches_gamma(lag)

define double_gamma_limits() : Bool !{} =
    let p : GammaDifference.Parameters = {peak_delay = 6.0, undershoot_delay = 16.0, peak_dispersion = 1.0, undershoot_dispersion = 1.0, ratio = 6.0, onset = 0.5}
    let before <- double_gamma(p, 0.25)
    let at_onset <- double_gamma_integral(p, 0.5)
    let total <- double_gamma_integral(p, 200.0)
    return before == 0.0 && at_onset == 0.0 && abs(total - (1.0 - 1.0 / 6.0)) < 1e-12

test "the double-gamma response starts at its onset and integrates to one minus the inverse ratio" [numbers=float64] =
    expect double_gamma_limits()
```

## References

- Friston, K. J., Fletcher, P., Josephs, O., Holmes, A., Rugg, M. D., & Turner, R. (1998). Event-related fMRI: Characterizing differential responses. *NeuroImage*, 7(1), 30–40. [doi:10.1006/nimg.1997.0306](https://doi.org/10.1006/nimg.1997.0306)
