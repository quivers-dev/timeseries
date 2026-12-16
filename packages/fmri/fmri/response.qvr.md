# Hemodynamic responses

A response basis pairs each lag kernel $h$ with the integral
$H(\ell)=\int_{-\infty}^{\ell} h(t)\,dt$. An event at $a$ contributes
$h(t-a)$. A value held from $a$ to $b$ contributes $H(t-a)-H(t-b)$,
which follows by integrating the same kernel over the interval.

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

## The canonical double gamma

The density is the difference of unit-scale gamma densities with shapes
6 and 16 and an undershoot weight of $1/6$. For an integer shape $k$,
the cumulative gamma probability at positive $ell$ is
$1-e^{-\ell}\sum_{j=0}^{k-1}\ell^j/j!$. Subtracting the two cumulative
probabilities thus gives the exact integral of the density.

```qvr
# Difference of gamma densities with shapes 6 and 16, unit scale, and an undershoot of 1/6.
# Its lag is in seconds. Fit an amplitude separately or pass a study-specific HRF.
export define double_gamma(lag : Real) : Real !{} =
    if lag > 0.0 then
        let ln = log(lag)
        let peak = exp(5.0 * ln - lag - log(120.0))
        let undershoot = exp(15.0 * ln - lag - log(1307674368000.0))
        return peak - undershoot / 6.0
    else
        return 0.0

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

export define double_gamma_integral(lag : Real) : Real !{} =
    let peak <- erlang_cdf[5](lag)
    let undershoot <- erlang_cdf[15](lag)
    return peak - undershoot / 6.0
```

## A parameterized response

The shape of each gamma density is its positive delay divided by its
positive dispersion. The dispersion is the scale, in seconds. An onset
shifts both densities, leaving both the response and its integral zero
through the onset.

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

export define spm_canonical() : GammaDifference.Parameters !{} =
    return {peak_delay = 6.0, undershoot_delay = 16.0, peak_dispersion = 1.0, undershoot_dispersion = 1.0, ratio = 6.0, onset = 0.0}
```


## Canonical and perturbed responses

The onset and dispersion columns use the same difference rule as SPM12.
Each is the reference response minus the response at an increased
parameter, divided by that increase. The default increments are one
second for onset and 0.01 seconds for peak dispersion. The same
differences of the kernel integrals give the columns for interval inputs.
These operators evaluate continuous kernels. SPM12 normalizes each
sampled response before taking the differences and orthogonalizes the
sampled basis afterward. [SPM12 basis construction](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_get_bf.m)

The finite-impulse, Fourier, spline, and tabulated constructions are
available as lag bases in the shared `convolution` package.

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

export define spm_continuous_perturbations() : GammaPerturbations.Parameters !{} =
    let reference <- spm_canonical()
    return {reference = reference, onset_step = 1.0, dispersion_step = 0.01}
```

## First-order vascular responses

A vascular linearization with state derivative $A$, drive derivative $b$,
and readout gradient $c$ gives the impulse response $c^\top e^{A\ell}b$
for $\ell\ge 0$. The last column of the augmented exponential

$$
\exp\!\left(\ell\begin{pmatrix}A&b\\0&0\end{pmatrix}\right)
$$

holds $\int_0^\ell e^{As} b\,ds$ in its state entries. This computes the
integral even when $A$ is singular.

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

The canonical density at lag five is approximately $0.17544116219546388$.
Its integral is approximately $0.3840278437932944$ at that lag and
$0.8334433170882383$ at lag 32. The parameterized response at the same
shape and scale agrees with both values.

```qvr
define canonical_values() : Bool !{} =
    let canonical <- spm_canonical()
    let p <- GammaDifference.values(canonical, 5.0)
    let integral <- GammaDifference.integrals(canonical, 5.0)
    let h <- double_gamma(5.0)
    let early <- double_gamma_integral(5.0)
    let late <- double_gamma_integral(32.0)
    return abs(h - 0.17544116219546388) < 1e-12 && abs(early - 0.3840278437932944) < 1e-12 && abs(late - 0.8334433170882383) < 1e-12 && abs(sum(p) - h) < 1e-12 && abs(sum(integral) - early) < 1e-12

test "the double-gamma density and integral agree with the gamma basis" [numbers=float64] =
    expect canonical_values()
    expect double_gamma(0.0) == 0.0 within 0.0
    expect double_gamma(-1.0) == 0.0 within 0.0
    expect double_gamma(12.0) > 0.0
    expect double_gamma(12.1) < 0.0
```


At the classic vascular parameters, the integral at 60 seconds agrees
with the steady gain $-c^\top A^{-1}b$, approximately $0.12738170068792845$.
The central difference of the integrated response at five seconds also
agrees with its impulse response to within $10^{-8}$.

```qvr
module ClassicBasis = Linearized(Vascular.Classic)

define classic_response_example() : Bool !{} =
    let p <- Vascular.classic_parameters()
    let linearization <- Vascular.Classic.linearization(p)
    let integrated <- ClassicBasis.integrals(p, 60.0)
    let left <- ClassicBasis.integrals(p, 4.9999)
    let right <- ClassicBasis.integrals(p, 5.0001)
    let value <- ClassicBasis.values(p, 5.0)
    let gain = -sum(linearization.readout * solve(linearization.dynamics, linearization.drive))
    let difference = (sum(right) - sum(left)) / 0.0002
    return abs(sum(integrated) - gain) < 1e-6 && abs(gain - 0.12738170068792845) < 1e-12 && abs(difference - sum(value)) < 1e-8

test "the vascular impulse integral has the stated steady gain" [numbers=float64] =
    expect classic_response_example()
```


The onset column at lag five seconds compares the canonical responses at
lags five and four seconds. The three integrals differentiate to their
respective lag kernels on a smooth part of the response.

```qvr
define perturbation_example() : Bool !{} =
    let p <- spm_continuous_perturbations()
    let valid <- GammaPerturbations.valid(p)
    let value <- GammaPerturbations.values(p, 5.0)
    let before <- GammaPerturbations.integrals(p, 5.0 - 1e-4)
    let after <- GammaPerturbations.integrals(p, 5.0 + 1e-4)
    let h <- double_gamma(5.0)
    let shifted <- double_gamma(4.0)
    let at_onset : Real[GammaPerturbations.Component] = [0.0, 1.0, 0.0]
    let onset_column = sum(value * at_onset)
    return valid && abs(onset_column - (h - shifted)) < 1e-12 && sum(abs((after - before) / 0.0002 - value)) < 1e-8

test "the continuous onset and dispersion columns integrate the lag kernels" [numbers=float64] =
    expect perturbation_example()
```
