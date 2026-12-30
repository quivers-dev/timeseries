---
title: "Signal readouts"
description: "Classic and echo-time-dependent BOLD readouts of venous volume and deoxyhemoglobin, plus a perfusion signal for arterial spin labeling."
---

A readout gives the signal that the scanner measures from the state of the veins. This module gives three readouts that implement the [`Readout`](interfaces.qvr.md) signature: two parameterizations of the blood oxygenation level dependent (BOLD) signal, which share one equation, and a signal for perfusion imaging.

## The BOLD signal

Deoxyhemoglobin is paramagnetic and reduces the signal, both from the blood itself and from the surrounding tissue. Let $v$ and $q$ be venous volume and deoxyhemoglobin content relative to rest, and let $V_0$ be the resting venous volume fraction of the [baseline](interfaces.qvr.md). [Buxton, Wong and Frank (1998)](https://doi.org/10.1002/mrm.1910390602) model the fractional change in the signal as

$$
y=V_0\Big[k_1(1-q)+k_2\Big(1-\frac{q}{v}\Big)+k_3(1-v)\Big],
$$

where the three terms represent, in order, the tissue outside the vessels, the blood inside them, and the exchange of one for the other as the veins expand. At rest, where $v = q = 1$, the signal is $y = 0$ and its derivatives are $\partial y/\partial v = V_0 (k_2 - k_3)$ and $\partial y/\partial q = -V_0 (k_1 + k_2)$.

The two BOLD modules differ only in the dimensionless coefficients $k_1$, $k_2$ and $k_3$, which the following table gives in terms of the resting extraction fraction $E_0$ and each module's parameters.

| Module | $k_1$ | $k_2$ | $k_3$ |
|---|---|---|---|
| `ClassicReadout` | $7 E_0$ | $2$ | $2 E_0 - 0.2$ |
| `RevisedReadout` | $4.3\, \vartheta_0 E_0 T_E$ | $\varepsilon r_0 E_0 T_E$ | $1 - \varepsilon$ |

The classic coefficients, as used by [Friston, Mechelli, Turner and Price (2000)](https://doi.org/10.1006/nimg.2000.0630), hold for a field of 1.5 tesla and a particular echo time, and `ClassicReadout` thus has no parameters of its own. The revised coefficients, as parameterized by [Stephan, Weiskopf, Drysdale, Robinson and Friston (2007)](https://doi.org/10.1016/j.neuroimage.2007.07.040), depend on the echo time $T_E$ (`echo_time`), the frequency offset $\vartheta_0$ at the surface of a fully deoxygenated vessel (`frequency_offset`), the slope $r_0$ relating the relaxation rate of blood to oxygen extraction (`relaxation_slope`), and the ratio $\varepsilon$ of the signal from blood to the signal from tissue (`ratio`). Since the coefficients are dimensionless, an echo time in seconds requires $\vartheta_0$ and $r_0$ in inverse seconds.

`BoldCoefficients` is the signature of a set of coefficients. An implementation gives a type of parameters, `valid`, and `coefficients`, which returns $k_1$, $k_2$ and $k_3$ as a `Coefficients` record for the parameters and a baseline. `Bold(K)` is the readout with the coefficients `K`, and it states the equation and its gradient once for both modules. `ClassicReadout` is thus `Bold(ClassicCoefficients)`, and `RevisedReadout` is `Bold(RevisedCoefficients)`.

`valid` requires a valid baseline in both modules. `RevisedReadout` also requires $T_E$, $\vartheta_0$ and $r_0$ to be positive and finite and $\varepsilon$ to be nonnegative and finite. `value` evaluates the equation without checking the state, and so it assumes $v > 0$. `gradient` returns the two derivatives at rest, with zero for the derivatives in flow and oxygen metabolism, on which the BOLD equation does not depend directly.

```qvr
import std.math as Math
import fmri.vascular.interfaces as V

export record Coefficients {k1 : Real, k2 : Real, k3 : Real}

export signature BoldCoefficients
    family Parameters : Type
    define valid(p : Parameters, b : V.Baseline) : Bool !{}
    define coefficients(p : Parameters, b : V.Baseline) : Coefficients !{}

export module Bold(K : BoldCoefficients) : V.Readout
    export family Parameters : Type = K.Parameters

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        K.valid(p, b)

    export define value(p : Parameters, b : V.Baseline, state : V.VenousState) : Real !{} =
        let k <- K.coefficients(p, b)
        return b.resting_volume * (k.k1 * (1.0 - state.deoxy) + k.k2 * (1.0 - state.deoxy / state.volume) + k.k3 * (1.0 - state.volume))

    export define gradient(p : Parameters, b : V.Baseline) : V.ReadoutGradient !{} =
        let k <- K.coefficients(p, b)
        return {volume = b.resting_volume * (k.k2 - k.k3), deoxy = b.resting_volume * -(k.k1 + k.k2), inflow = 0.0, metabolism = 0.0}

export module ClassicCoefficients : BoldCoefficients
    export family Parameters : Type = Unit

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        V.valid_baseline(b)

    export define coefficients(p : Parameters, b : V.Baseline) : Coefficients !{} =
        return {k1 = 7.0 * b.extraction, k2 = 2.0, k3 = 2.0 * b.extraction - 0.2}

export module RevisedCoefficients : BoldCoefficients
    export family Parameters : Type = {echo_time : Real, ratio : Real, relaxation_slope : Real, frequency_offset : Real}

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        let baseline <- V.valid_baseline(b)
        let bound <- Math.inf()
        return baseline && p.echo_time > 0.0 && p.echo_time < bound && p.ratio >= 0.0 && p.ratio < bound && p.relaxation_slope > 0.0 && p.relaxation_slope < bound && p.frequency_offset > 0.0 && p.frequency_offset < bound

    export define coefficients(p : Parameters, b : V.Baseline) : Coefficients !{} =
        return {k1 = 4.3 * p.frequency_offset * b.extraction * p.echo_time, k2 = p.ratio * p.relaxation_slope * b.extraction * p.echo_time, k3 = 1.0 - p.ratio}

export module ClassicReadout = Bold(ClassicCoefficients)

export module RevisedReadout = Bold(RevisedCoefficients)
```

## The perfusion signal

Arterial spin labeling measures blood flow more directly than the BOLD signal does. `Perfusion` returns $y = a\,(f - 1)$ for flow $f$ relative to rest and a scale $a$ (`scale`), so that the signal depends on the [coupling](coupling.qvr.md) alone and ignores the state of the balloon. `valid` requires a valid baseline and a finite scale, which may be zero or negative. The gradient is $a$ in flow and zero in the other three quantities.

```qvr
export module Perfusion : V.Readout
    export family Parameters : Type = {scale : Real}

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        let baseline <- V.valid_baseline(b)
        let finite <- Math.finite(p.scale)
        return baseline && finite

    export define value(p : Parameters, b : V.Baseline, state : V.VenousState) : Real !{} =
        return p.scale * (state.inflow - 1.0)

    export define gradient(p : Parameters, b : V.Baseline) : V.ReadoutGradient !{} =
        return {volume = 0.0, deoxy = 0.0, inflow = p.scale, metabolism = 0.0}
```

## Example

With $E_0 = 0.4$, $V_0 = 0.04$, $T_E = 0.04$, $\vartheta_0 = 40.3$, $r_0 = 25$, and $\varepsilon = 1$, the revised coefficients are $k_1 = 2.77264$, $k_2 = 0.4$, and $k_3 = 0$. The slopes at rest are thus $V_0 (k_2 - k_3) = 0.016$ in $v$ and $-V_0 (k_1 + k_2)$ in $q$.

The test checks that the signal at rest is exactly zero, that raising $q$ by $0.01$ at $v = 1$ changes it by $-0.01\, V_0 (2.77264 + 0.4)$, and that `gradient` returns the two slopes, each to within $10^{-14}$. The equation is linear in $q$ at fixed $v$, and so the displaced value tests `value` against the coefficients themselves and involves no approximation. The test covers `RevisedReadout` at this one setting.

At the same extraction and resting volume, the classic coefficients give $k_2 = 2$ and $k_3 = 0.6$. Increasing $v$ from 1 to 1.25 at fixed $q = 1$ gives a signal of $0.04(2 \cdot 0.2 - 0.6 \cdot 0.25) = 0.01$. The slope in $v$ at rest is $0.056$. The second test checks that `ClassicReadout` returns this signal and this slope, each to within $10^{-14}$.

A property evaluates the readout laws of [`fmri.vascular.interfaces`](interfaces.qvr.md#laws-of-the-parts) at all three readouts, over 24 assignments of $E_0$, $V_0$, $T_E$ and the perfusion scale, with $\varepsilon = 0.6$ for the revised readout. The laws require a zero signal at rest and compare each entry of `gradient` with a central difference of `value`.

```qvr
define revised_example() : Bool !{} =
    let b : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let p : RevisedReadout.Parameters = {echo_time = 0.04, ratio = 1.0, relaxation_slope = 25.0, frequency_offset = 40.3}
    let rest <- RevisedReadout.value(p, b, {volume = 1.0, deoxy = 1.0, inflow = 1.0, metabolism = 1.0})
    let perturbed <- RevisedReadout.value(p, b, {volume = 1.0, deoxy = 1.01, inflow = 1.0, metabolism = 1.0})
    let gradient <- RevisedReadout.gradient(p, b)
    let expected = -0.04 * (2.77264 + 0.4)
    return rest == 0.0 && abs(perturbed - 0.01 * expected) < 1e-14 && abs(gradient.volume - 0.016) < 1e-14 && abs(gradient.deoxy - expected) < 1e-14

test "the revised coefficients predict the resting signal and readout slope" [numbers=float64] =
    expect revised_example()

define classic_example() : Bool !{} =
    let b : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let perturbed <- ClassicReadout.value(unit, b, {volume = 1.25, deoxy = 1.0, inflow = 1.0, metabolism = 1.0})
    let gradient <- ClassicReadout.gradient(unit, b)
    return abs(perturbed - 0.01) < 1e-14 && abs(gradient.volume - 0.056) < 1e-14

test "the classic readout predicts the change in signal with blood volume" [numbers=float64] =
    expect classic_example()

define every_readout(extraction : Real, resting_volume : Real, echo_time : Real, scale : Real) : Bool !{} =
    let b : V.Baseline = {extraction = extraction, resting_volume = resting_volume}
    let revised : RevisedReadout.Parameters = {echo_time = echo_time, ratio = 0.6, relaxation_slope = 25.0, frequency_offset = 40.3}
    let classic <- V.readout_laws(ClassicReadout, unit, b)
    let stephan <- V.readout_laws(RevisedReadout, revised, b)
    let perfusion <- V.readout_laws(Perfusion, {scale = scale}, b)
    return classic && stephan && perfusion

property "each readout meets the readout laws" [numbers=float64] forall (extraction : Real in [17/50, 2/5, 4/5], resting_volume : Real in [1/50, 1/25], echo_time : Real in [1/25, 3/100], scale : Real in [-1, 5/2]) =
    expect every_readout(extraction, resting_volume, echo_time, scale)
```

## References

- Buxton, R. B., Wong, E. C., & Frank, L. R. (1998). Dynamics of blood flow and oxygenation changes during brain activation: The balloon model. *Magnetic Resonance in Medicine*, 39(6), 855–864. [doi:10.1002/mrm.1910390602](https://doi.org/10.1002/mrm.1910390602)
- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
- Stephan, K. E., Weiskopf, N., Drysdale, P. M., Robinson, P. A., & Friston, K. J. (2007). Comparing hemodynamic models with DCM. *NeuroImage*, 38(3), 387–401. [doi:10.1016/j.neuroimage.2007.07.040](https://doi.org/10.1016/j.neuroimage.2007.07.040)
