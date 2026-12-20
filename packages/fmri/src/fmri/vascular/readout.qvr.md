---
title: "Signal readouts"
description: "Classic and echo-time-dependent BOLD readouts of venous volume and deoxyhemoglobin, plus a perfusion signal for arterial spin labeling."
---

The last step of a vascular model predicts the measured signal from the state of the veins. This module gives two versions of the blood oxygenation level dependent (BOLD) signal and a signal for perfusion imaging.

## The BOLD signal

Deoxyhemoglobin is paramagnetic and reduces the signal, both from the blood itself and from the surrounding tissue. The fractional change in the signal is modeled as ([Buxton et al., 1998](https://doi.org/10.1002/mrm.1910390602))

$$
y=V_0\Big[k_1(1-q)+k_2\Big(1-\frac{q}{v}\Big)+k_3(1-v)\Big],
$$

where the terms represent tissue, blood, and the exchange of one for the other as the veins expand. At rest, $y = 0$, $\partial y/\partial v = V_0 (k_2 - k_3)$, and $\partial y/\partial q = -V_0 (k_1 + k_2)$.

The two versions differ in the coefficients.

| Module | $k_1$ | $k_2$ | $k_3$ |
|---|---|---|---|
| `ClassicReadout` | $7 E_0$ | $2$ | $2 E_0 - 0.2$ |
| `RevisedReadout` | $4.3\, \vartheta_0 E_0 T_E$ | $\varepsilon r_0 E_0 T_E$ | $1 - \varepsilon$ |

The classic coefficients, as used by [Friston et al. (2000)](https://doi.org/10.1006/nimg.2000.0630), hold for a field of 1.5 tesla and a particular echo time. Those of [Stephan et al. (2007)](https://doi.org/10.1016/j.neuroimage.2007.07.040) depend on the echo time $T_E$, the frequency offset $\vartheta_0$ at the surface of a fully deoxygenated vessel, the slope $r_0$ relating relaxation to oxygen extraction, and the ratio $\varepsilon$ of the signals from blood and tissue.

```qvr
import std.math as Math
import fmri.vascular.interfaces as V

define bold(b : V.Baseline, state : V.VenousState, k1 : Real, k2 : Real, k3 : Real) : Real !{} =
    return b.resting_volume * (k1 * (1.0 - state.deoxy) + k2 * (1.0 - state.deoxy / state.volume) + k3 * (1.0 - state.volume))

define bold_gradient(b : V.Baseline, k1 : Real, k2 : Real, k3 : Real) : V.ReadoutGradient !{} =
    return {volume = b.resting_volume * (k2 - k3), deoxy = b.resting_volume * -(k1 + k2), inflow = 0.0, metabolism = 0.0}

export module ClassicReadout : V.Readout
    export family Parameters : Type = Unit

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        V.valid_baseline(b)

    export define value(p : Parameters, b : V.Baseline, state : V.VenousState) : Real !{} =
        bold(b, state, 7.0 * b.extraction, 2.0, 2.0 * b.extraction - 0.2)

    export define gradient(p : Parameters, b : V.Baseline) : V.ReadoutGradient !{} =
        bold_gradient(b, 7.0 * b.extraction, 2.0, 2.0 * b.extraction - 0.2)

export module RevisedReadout : V.Readout
    export family Parameters : Type = {echo_time : Real, ratio : Real, relaxation_slope : Real, frequency_offset : Real}

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        let baseline <- V.valid_baseline(b)
        let bound <- Math.inf()
        return baseline && p.echo_time > 0.0 && p.echo_time < bound && p.ratio >= 0.0 && p.ratio < bound && p.relaxation_slope > 0.0 && p.relaxation_slope < bound && p.frequency_offset > 0.0 && p.frequency_offset < bound

    export define value(p : Parameters, b : V.Baseline, state : V.VenousState) : Real !{} =
        let k1 = 4.3 * p.frequency_offset * b.extraction * p.echo_time
        let k2 = p.ratio * p.relaxation_slope * b.extraction * p.echo_time
        bold(b, state, k1, k2, 1.0 - p.ratio)

    export define gradient(p : Parameters, b : V.Baseline) : V.ReadoutGradient !{} =
        let k1 = 4.3 * p.frequency_offset * b.extraction * p.echo_time
        let k2 = p.ratio * p.relaxation_slope * b.extraction * p.echo_time
        bold_gradient(b, k1, k2, 1.0 - p.ratio)
```

## The perfusion signal

Arterial spin labeling measures blood flow more directly. `Perfusion` returns $y = a\,(f - 1)$ for a scale $a$, so the signal does not depend on the state of the balloon.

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

With $E_0 = 0.4$, $V_0 = 0.04$, $T_E = 0.04$, $\vartheta_0 = 40.3$, $r_0 = 25$, and $\varepsilon = 1$, the revised coefficients are $2.77264$, $0.4$, and $0$. The test checks that the signal at rest is zero and that raising $q$ by $0.01$ changes it by $-0.01\, V_0 (2.77264 + 0.4)$.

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
```

## References

- Buxton, R. B., Wong, E. C., & Frank, L. R. (1998). Dynamics of blood flow and oxygenation changes during brain activation: The balloon model. *Magnetic Resonance in Medicine*, 39(6), 855–864. [doi:10.1002/mrm.1910390602](https://doi.org/10.1002/mrm.1910390602)
- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
- Stephan, K. E., Weiskopf, N., Drysdale, P. M., Robinson, P. A., & Friston, K. J. (2007). Comparing hemodynamic models with DCM. *NeuroImage*, 38(3), 387–401. [doi:10.1016/j.neuroimage.2007.07.040](https://doi.org/10.1016/j.neuroimage.2007.07.040)
