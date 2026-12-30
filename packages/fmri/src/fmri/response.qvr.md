---
title: "Hemodynamic responses"
description: "Double-gamma, perturbation, and linearized vascular response bases whose closed-form integrals allow exact convolution at scan times."
---

A model of fMRI data must predict, from a sequence of events, the signal at the times the scanner measured. The blood oxygenation signal rises for several seconds after a brief event, falls, and undershoots its baseline. If the responses to successive events add, then the predicted signal is the convolution of the events with a hemodynamic response function (HRF). This module defines HRFs together with their integrals, since an exact convolution requires both.

## Responses and their integrals

Let $h$ be a response as a function of lag, in seconds, and let $H(\ell) = \int_{-\infty}^{\ell} h(t)\,\mathrm{d}t$ be its integral. An event at time $a$ contributes $h(t - a)$ at time $t$, and a stimulus that is held from $a$ to $b$ contributes

$$\int_a^b h(t - s)\,\mathrm{d}s = H(t - a) - H(t - b).$$

With both functions available in closed form, the prediction can be evaluated at the measurement times themselves, without first sampling the stimulus on a fine grid.

A `ResponseBasis` provides the two functions for one or more components at once, so that a response can be modeled as a weighted sum of the components. An implementation gives the set `Component`, a parameter type with a validity predicate, `values` and `integrals`, each of which returns one number per component at a lag, and the bounds `low` and `high` outside which every component is zero. The signature fixes only these types. That `integrals` is the integral of `values` is a property of each implementation, which the Tests section checks at chosen lags through the laws of a lag basis.

```qvr
import convolution as Cv
import std.data as D
import convolution.linear as L
import std.math as Math
import fmri.vascular as Vascular

export signature ResponseBasis
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define values(p : Parameters, lag : Real) : Real[Component] !{}
    define integrals(p : Parameters, lag : Real) : Real[Component] !{}
    define low(p : Parameters) : Real !{}
    define high(p : Parameters) : Real !{}
```

## The double-gamma response

The most common HRF is the difference of two gamma densities ([Friston et al., 1998](https://doi.org/10.1006/nimg.1997.0306)), one for the peak and one for the undershoot,

$$h(\ell) = g(\ell - \delta;\, d_1, w_1) - \frac{1}{r}\, g(\ell - \delta;\, d_2, w_2),$$

where $\delta$ is an onset and $r$ is the ratio of the area of the peak to that of the undershoot. Each density is parameterized by a delay $d$ and a dispersion $w$, both in seconds,

$$g(\ell;\, d, w) = \frac{1}{w\,\Gamma(d/w)} \Big(\frac{\ell}{w}\Big)^{d/w - 1} e^{-\ell/w}, \qquad \ell > 0.$$

This is a gamma density with shape $d/w$ and scale $w$, so its mean is $d$ and its variance is $dw$. Since each density integrates to one, the integral of $h$ over all lags is $1 - 1/r$, and the amplitude of the response is left to the coefficient that multiplies it.

`GammaDifference` is the `ResponseBasis` with this single component. Its parameters are valid when the two delays, the two dispersions, and the ratio are positive and finite and the onset is finite. Both `values` and `integrals` return zero at any lag that does not exceed the onset, and the integral is computed from the regularized incomplete gamma function `gammainc`. The lower bound of the basis is the onset, and its upper bound is infinite.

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

    export define low(p : Parameters) : Real !{} =
        return p.onset

    export define high(p : Parameters) : Real !{} =
        Math.inf()
```

## Variation in onset and width

Responses differ across regions and people. A common way to allow for this, without fitting a nonlinear model, is to add columns that approximate the effect of a change in onset ([Friston et al., 1998](https://doi.org/10.1006/nimg.1997.0306)) and of a change in width. `GammaPerturbations` gives the reference response $h$ together with two finite differences,

$$\frac{h - h_{\delta + \Delta}}{\Delta}, \qquad \frac{h - h_{w_1 + \Delta'}}{\Delta'},$$

where $h_{\delta + \Delta}$ has its onset delayed by $\Delta$ and $h_{w_1 + \Delta'}$ has its peak dispersion increased by $\Delta'$. The first approximates the derivative of $h$ with respect to lag. The second approximates the derivative with respect to the peak dispersion with its sign reversed, so a positive coefficient on it corresponds to a narrower peak. Because the peak delay is held fixed, increasing $w_1$ also lowers the shape $d_1/w_1$ of the peak density. A regression on the three columns then approximates a response whose onset and width differ slightly from those of the reference.

The parameters are valid when the reference, the delayed response, and the widened response are each valid and both steps are positive and finite. Since differencing is linear, `integrals` applies the same differences to the three integrals.

We follow [SPM12](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_get_bf.m), revision 7771, in the form of the two differences, which it computes with $\Delta = 1$ and $\Delta' = 0.01$ seconds. SPM12 also normalizes each sampled response and orthogonalizes the columns, which this module does not do, and so coefficients from the two are on different scales. Finite impulse response, Fourier, and spline bases are in [`convolution`](../../../convolution/src/convolution.qvr.md).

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

    export define low(p : Parameters) : Real !{} =
        return p.reference.onset

    export define high(p : Parameters) : Real !{} =
        Math.inf()
```

## Responses derived from a vascular model

A [vascular model](vascular.qvr.md) is nonlinear, but its response to a weak input is linear and can be used as an HRF. If the model near rest has state derivative $A$, input derivative $b$, and readout gradient $c$, then

$$h(\ell) = c^{\mathsf T} e^{A\ell}\, b, \qquad H(\ell) = c^{\mathsf T} \int_0^{\ell} e^{As}\, b\,\mathrm{d}s, \qquad \ell \geq 0.$$

The integral is computed from the exponential of an augmented matrix,

$$
\exp\!\left(\ell\begin{pmatrix}A&b\\0&0\end{pmatrix}\right) = \begin{pmatrix} e^{A\ell} & \int_0^{\ell} e^{As}\,b\,\mathrm{d}s\\ 0 & 1\end{pmatrix},
$$

which does not require $A$ to be invertible. [`convolution.linear`](../../../convolution/src/convolution/linear.qvr.md) gives the construction.

`Linearized(V)` is the `ResponseBasis` whose single component is this response for a vascular model `V`. Its parameters are those of the physiological model (the transit time of blood, for instance) in place of delays and dispersions, and they are valid exactly when `V.valid` holds. Each call linearizes `V` at rest and passes the result to `convolution.linear`.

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

    export define low(p : Parameters) : Real !{} =
        return 0.0

    export define high(p : Parameters) : Real !{} =
        Math.inf()

```

## Response bases as component families

A response basis is also a [component family](../../../convolution/src/convolution.qvr.md#the-kernel-family) of `convolution` whose components are counted by position: component $k$ is the symbol of `Component` at position $k$. `Positional(R)` is that family for a basis `R`. Its parameters are valid for a count of components exactly when they are valid for `R` and the count is the size of `Component`, and its bounds are those of `R`. `Cv.components[K](Positional(R), p)` thus returns a `Cv.Basis[K]`, the type of lag basis that the rest of `convolution` takes, when `p` is valid and `K` is the size of `Component`, and it returns `Cv.InvalidParameters` otherwise.

```qvr
export module Positional(R : ResponseBasis) : Cv.ComponentFamily
    export family Parameters : Type = R.Parameters
    export define valid(p : Parameters, count : Int) : Bool !{} =
        let ok <- R.valid(p)
        let size = length(for c : R.Component. c)
        return ok && count == size
    export define value(p : Parameters, component : Int, lag : Real) : Real !{} =
        let row <- R.values(p, lag)
        return sum over c : R.Component. select(int(c) == component, row[c], 0.0)
    export define integral(p : Parameters, component : Int, lag : Real) : Real !{} =
        let row <- R.integrals(p, lag)
        return sum over c : R.Component. select(int(c) == component, row[c], 0.0)
    export define low(p : Parameters, count : Int) : Real !{} =
        R.low(p)
    export define high(p : Parameters, count : Int) : Real !{} =
        R.high(p)
```

## Tests

The test fixes a double-gamma response with an onset of half a second and a ratio of 6. It checks that the response is exactly zero before the onset, that the integral is exactly zero at the onset, and that the integral at a lag of 200 seconds is within $10^{-12}$ of $1 - 1/6$.

The test also builds a lag basis from the positional view of `GammaPerturbations`. It checks that the basis returns the three columns and their integrals in order at a lag of 5 seconds, by exact equality with the values of `GammaPerturbations` itself, that its lower bound is the onset, and that counts of two and four are refused with `InvalidParameters`.

The property evaluates `Cv.component_laws`, the [laws of a lag basis](../../../convolution/src/convolution.qvr.md#the-kernel-family) from `convolution`, at the positional views of both gamma bases, at six lags relative to each of three onsets (18 assignments). The laws require that every component and its integral be zero before the onset and that `integrals` be an antiderivative of `values`. They check the second requirement by a centered difference with step $10^{-5}$, to within $10^{-6}$ relative to the size of the values. The [classic vascular example](examples/classic_vascular.qvr.md) evaluates the same laws at `Positional(Linearized(Classic))`.

```qvr
module SingleGamma = Positional(GammaDifference)
module PerturbedGamma = Positional(GammaPerturbations)

define double_gamma_limits() : Bool !{} =
    let p : GammaDifference.Parameters = {peak_delay = 6.0, undershoot_delay = 16.0, peak_dispersion = 1.0, undershoot_dispersion = 1.0, ratio = 6.0, onset = 0.5}
    let before <- GammaDifference.values(p, 0.25)
    let at_onset <- GammaDifference.integrals(p, 0.5)
    let total <- GammaDifference.integrals(p, 200.0)
    return sum(abs(before)) == 0.0 && sum(abs(at_onset)) == 0.0 && abs(sum(total) - (1.0 - 1.0 / 6.0)) < 1e-12

define positional_columns() : Bool !{} =
    let reference : GammaDifference.Parameters = {peak_delay = 6.0, undershoot_delay = 16.0, peak_dispersion = 1.0, undershoot_dispersion = 1.0, ratio = 6.0, onset = 0.5}
    let p : GammaPerturbations.Parameters = {reference = reference, onset_step = 1.0, dispersion_step = 0.01}
    let made <- Cv.components[3](PerturbedGamma, p)
    let miscounted <- Cv.components[2](PerturbedGamma, p)
    let overcounted <- Cv.components[4](PerturbedGamma, p)
    let direct <- GammaPerturbations.values(p, 5.0)
    let area <- GammaPerturbations.integrals(p, 5.0)
    case (made, miscounted, overcounted)
        (D.Ok(b), D.Err(Cv.InvalidParameters), D.Err(Cv.InvalidParameters)) =>
            let at <- b.values(5.0)
            let integrated <- b.integrals(5.0)
            let first : Real[GammaPerturbations.Component] = [1.0, 0.0, 0.0]
            let second : Real[GammaPerturbations.Component] = [0.0, 1.0, 0.0]
            let third : Real[GammaPerturbations.Component] = [0.0, 0.0, 1.0]
            let values_ok = at[0] == sum(direct * first) && at[1] == sum(direct * second) && at[2] == sum(direct * third)
            let integrals_ok = integrated[0] == sum(area * first) && integrated[1] == sum(area * second) && integrated[2] == sum(area * third)
            return values_ok && integrals_ok && b.low == 0.5
        _ =>
            return false

test "the double-gamma response starts at its onset and integrates to one minus the inverse ratio" [numbers=float64] =
    expect double_gamma_limits()
    expect positional_columns()

define both_bases(lag : Real, onset : Real) : Bool !{} =
    let reference : GammaDifference.Parameters = {peak_delay = 6.0, undershoot_delay = 16.0, peak_dispersion = 1.0, undershoot_dispersion = 1.0, ratio = 6.0, onset = onset}
    let perturbed : GammaPerturbations.Parameters = {reference = reference, onset_step = 0.5, dispersion_step = 0.1}
    let single <- Cv.component_laws[1](SingleGamma, reference, onset + lag)
    let several <- Cv.component_laws[3](PerturbedGamma, perturbed, onset + lag)
    return single && several

property "each gamma basis obeys the laws of a lag basis" [numbers=float64] forall (lag : Real in [-1/4, 1/2, 3, 6, 15, 30], onset : Real in [0, 1/2, 2]) =
    expect both_bases(lag, onset)
```

## References

- Friston, K. J., Fletcher, P., Josephs, O., Holmes, A., Rugg, M. D., & Turner, R. (1998). Event-related fMRI: Characterizing differential responses. *NeuroImage*, 7(1), 30–40. [doi:10.1006/nimg.1997.0306](https://doi.org/10.1006/nimg.1997.0306)
