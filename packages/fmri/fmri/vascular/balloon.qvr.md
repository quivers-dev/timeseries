---
title: "Venous volume and deoxyhemoglobin"
description: "Implements the Buxton balloon model of venous volume and deoxyhemoglobin driven by blood inflow, along with its derivatives at rest."
---

In the balloon model of [Buxton et al. (1998)](https://doi.org/10.1002/mrm.1910390602), the veins that drain a region expand as blood flows in, and the signal depends on how much deoxyhemoglobin they contain. This explains the initial rise and later undershoot of the signal: flow brings in more oxygen than is extracted, while volume returns to baseline more slowly than flow.

Let $v$ be venous volume, $q$ total deoxyhemoglobin, and $f$ inflow, each relative to its value at rest. Blood flows out at rate $v^{1/\alpha}$, where $\alpha$ is the stiffness exponent. The fraction of oxygen extracted depends on flow as

$$E(f) = 1 - (1 - E_0)^{1/f},$$

where $E_0$ is the fraction at rest. With mean transit time $\tau_0$, the state follows

$$
\tau_0\,\dot v = f - v^{1/\alpha},\qquad
\tau_0\,\dot q = f\, \frac{E(f)}{E_0} - v^{1/\alpha}\, \frac{q}{v}.
$$

The first term of each equation is what enters, and the second what leaves. Deoxyhemoglobin leaves at the concentration $q/v$ of the venous blood.

At rest, $v = q = f = 1$. The derivative there of the rate $m(f) = f E(f)/E_0$ at which deoxyhemoglobin enters is

$$m'(1) = 1 + \frac{(1 - E_0) \log(1 - E_0)}{E_0},$$

which lies between zero and one. Since $m'(1) < 1$, an increase in flow dilutes the deoxyhemoglobin in the veins. The derivatives of the rates with respect to $(v, q)$ are

$$\frac{1}{\tau_0} \begin{pmatrix} -1/\alpha & 0\\ 1 - 1/\alpha & -1 \end{pmatrix}.$$

```qvr
import std.math as Math
import fmri.vascular.interfaces as V

export module Windkessel : V.Balloon
    export object Component : {volume, deoxy}
    export family Parameters : Type = {transit : Real, stiffness : Real}

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        let baseline <- V.valid_baseline(b)
        let bound <- Math.inf()
        return baseline && p.transit > 0.0 && p.transit < bound && p.stiffness > 0.0 && p.stiffness < bound

    export define physical(x : Real[Component]) : Bool !{} =
        let bound <- Math.inf()
        return x[volume] > 0.0 && x[volume] < bound && x[deoxy] > 0.0 && x[deoxy] < bound

    export define rest(p : Parameters) : Real[Component] !{} =
        return [1.0, 1.0]

    define metabolism(b : V.Baseline, inflow : Real) : Real !{} =
        let extraction = 1.0 - exp(log(1.0 - b.extraction) / inflow)
        return inflow * extraction / b.extraction

    export define rates(p : Parameters, b : V.Baseline, x : Real[Component], inflow : Real) : Real[Component] !{} =
        let outflow = exp(log(x[volume]) / p.stiffness)
        let extracted <- metabolism(b, inflow)
        let volume_rate = (inflow - outflow) / p.transit
        let deoxy_rate = (extracted - outflow * x[deoxy] / x[volume]) / p.transit
        return [volume_rate, deoxy_rate]

    export define observables(p : Parameters, b : V.Baseline, x : Real[Component], inflow : Real) : V.VenousState !{} =
        let extracted <- metabolism(b, inflow)
        return {volume = x[volume], deoxy = x[deoxy], inflow = inflow, metabolism = extracted}

    export define jacobian(p : Parameters, b : V.Baseline) : V.BalloonJacobian[Component] !{} =
        let inverse_stiffness = 1.0 / p.stiffness
        let extraction_slope = 1.0 + (1.0 - b.extraction) * log(1.0 - b.extraction) / b.extraction
        let dynamics : Real[Component, Component] = [[-inverse_stiffness / p.transit, 0.0], [(1.0 - inverse_stiffness) / p.transit, -1.0 / p.transit]]
        return {dynamics = dynamics, inflow = [1.0 / p.transit, extraction_slope / p.transit], volume = [1.0, 0.0], deoxy = [0.0, 1.0], metabolism = extraction_slope}
```

## References

- Buxton, R. B., Wong, E. C., & Frank, L. R. (1998). Dynamics of blood flow and oxygenation changes during brain activation: The balloon model. *Magnetic Resonance in Medicine*, 39(6), 855–864. [doi:10.1002/mrm.1910390602](https://doi.org/10.1002/mrm.1910390602)
