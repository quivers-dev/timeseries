# Signal readouts

A blood oxygenation level dependent (BOLD) readout has the form

$$
y=V_0\big[k_1(1-q)+k_2(1-q/v)+k_3(1-v)\big].
$$

At rest the readout is zero and its derivatives in volume and
deoxyhemoglobin are $V_0(k_2-k_3)$ and $-V_0(k_1+k_2)$. The classic
coefficients are $(7E_0,2,2E_0-0.2)$. The revised readout's coefficients
are $(4.3\vartheta_0E_0T_E,\varepsilon r_0E_0T_E,1-\varepsilon)$ for
echo time $T_E$, frequency offset $\vartheta_0$, ratio $\varepsilon$,
and relaxation slope $r_0$.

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

export define spm_revised_1_5_tesla(ratio : Real) : RevisedReadout.Parameters !{} =
    return {echo_time = 0.04, ratio = ratio, relaxation_slope = 25.0, frequency_offset = 40.3}
```

A perfusion readout is proportional to the inflow change $f-1$. Its
gradient is concentrated on inflow, so the coupling enters the readout
directly.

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

## Tests

At $E_0=0.4$, $V_0=0.04$, and ratio one, the revised coefficients are
$2.77264$, $0.4$, and zero. The predicted change vanishes at rest. A
deoxyhemoglobin increase of 0.01 at unit volume changes the signal by
$-0.01 V_0(2.77264+0.4)$.

```qvr
define revised_example() : Bool !{} =
    let b : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let p <- spm_revised_1_5_tesla(1.0)
    let rest <- RevisedReadout.value(p, b, {volume = 1.0, deoxy = 1.0, inflow = 1.0, metabolism = 1.0})
    let perturbed <- RevisedReadout.value(p, b, {volume = 1.0, deoxy = 1.01, inflow = 1.0, metabolism = 1.0})
    let gradient <- RevisedReadout.gradient(p, b)
    let expected = -0.04 * (2.77264 + 0.4)
    return rest == 0.0 && abs(perturbed - 0.01 * expected) < 1e-14 && abs(gradient.volume - 0.016) < 1e-14 && abs(gradient.deoxy - expected) < 1e-14

test "the revised coefficients predict the resting signal and readout slope" [numbers=float64] =
    expect revised_example()
```
