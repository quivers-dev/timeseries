---
title: "Venous volume and deoxyhemoglobin"
description: "Implements the Buxton balloon model of venous volume and deoxyhemoglobin driven by blood inflow, along with its derivatives at rest."
---

The BOLD signal rises after a stimulus and then falls below baseline before it recovers. In the balloon model of [Buxton, Wong and Frank (1998)](https://doi.org/10.1002/mrm.1910390602), the veins that drain a region expand as blood flows in, and the signal depends on how much deoxyhemoglobin they contain. The rise follows because added flow brings in more oxygen than the tissue extracts, and the undershoot follows because venous volume returns to baseline more slowly than flow does.

## The state equations

Let $v$ be venous volume, $q$ the total deoxyhemoglobin content of the veins, and $f$ the inflow, each relative to its value at rest. Blood flows out at the rate $v^{1/\alpha}$, where the stiffness exponent $\alpha$ (`stiffness`) relates steady-state volume to flow as $v = f^{\alpha}$. The fraction of oxygen extracted from the blood falls as flow rises,

$$E(f) = 1 - (1 - E_0)^{1/f},$$

where $E_0$ is the fraction extracted at rest. With mean transit time $\tau_0$ (`transit`) through the venous compartment, the state follows

$$
\tau_0\,\dot v = f - v^{1/\alpha},\qquad
\tau_0\,\dot q = f\, \frac{E(f)}{E_0} - v^{1/\alpha}\, \frac{q}{v}.
$$

The first term of each equation is what enters the veins and the second is what leaves. Deoxyhemoglobin enters at the rate $m(f) = f E(f)/E_0$, which is the oxygen metabolism relative to rest, and leaves with the outflow at the concentration $q/v$ of the venous blood.

## Derivatives at rest

At rest, $v = q = f = 1$, and both rates are zero. The derivative of $m$ there is

$$m'(1) = 1 + \frac{(1 - E_0) \log(1 - E_0)}{E_0},$$

which lies strictly between zero and one for $0 < E_0 < 1$. Since $m'(1) < 1$, deoxyhemoglobin enters more slowly than in proportion to flow, and so an increase in flow dilutes the deoxyhemoglobin in the veins.

The derivatives of the rates with respect to $(v, q)$ are

$$\frac{1}{\tau_0} \begin{pmatrix} -1/\alpha & 0\\ 1 - 1/\alpha & -1 \end{pmatrix},$$

and those with respect to $f$ are $(1,\ m'(1))/\tau_0$.

## The module

`Windkessel` implements the [`Balloon`](interfaces.qvr.md) signature with the components `volume` and `deoxy`, in that order. `valid` requires a valid baseline and a positive, finite transit time and stiffness. `physical` requires both components to be positive and finite, since the equations take the logarithm of $v$ and divide by it.

`rates` and `observables` evaluate the equations without checking their arguments. Both divide by the inflow, and so they assume that it is positive. `observables` returns the state and the inflow unchanged, together with $m(f)$. `jacobian` returns the two sets of derivatives above, the gradients $(1, 0)$ and $(0, 1)$ of volume and deoxyhemoglobin in the state, and $m'(1)$.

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

## Tests

The test uses $\tau_0 = 2$, $\alpha = 0.32$ and $E_0 = 0.4$. It checks that the absolute values of the two rates at rest with unit inflow sum to less than $10^{-15}$.

A property evaluates the balloon laws of [`fmri.vascular.interfaces`](interfaces.qvr.md#laws-of-the-parts) at 18 settings of $\tau_0$, $\alpha$ and $E_0$. The laws compare each field of `jacobian` with a central difference of `rates` or `observables`, and they require every observable to be one at rest.

```qvr
define balloon_rest() : Bool !{} =
    let p : Windkessel.Parameters = {transit = 2.0, stiffness = 0.32}
    let b : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let x <- Windkessel.rest(p)
    let rate <- Windkessel.rates(p, b, x, 1.0)
    return sum(abs(rate)) < 1e-15

define windkessel_laws(transit : Real, stiffness : Real, extraction : Real) : Bool !{} =
    let p : Windkessel.Parameters = {transit = transit, stiffness = stiffness}
    let b : V.Baseline = {extraction = extraction, resting_volume = 0.04}
    V.balloon_laws(Windkessel, p, b)

test "the balloon rests at unit inflow" [numbers=float64] =
    expect balloon_rest()

property "the Windkessel balloon meets the balloon laws" [numbers=float64] forall (transit : Real in [49/50, 2], stiffness : Real in [8/25, 33/100, 1/2], extraction : Real in [17/50, 2/5, 4/5]) =
    expect windkessel_laws(transit, stiffness, extraction)
```

## References

- Buxton, R. B., Wong, E. C., & Frank, L. R. (1998). Dynamics of blood flow and oxygenation changes during brain activation: The balloon model. *Magnetic Resonance in Medicine*, 39(6), 855–864. [doi:10.1002/mrm.1910390602](https://doi.org/10.1002/mrm.1910390602)
