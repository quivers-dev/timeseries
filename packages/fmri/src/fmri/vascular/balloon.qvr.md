---
title: "Venous volume and deoxyhemoglobin"
description: "Implements the Buxton balloon model of venous volume and deoxyhemoglobin driven by blood inflow, along with its derivatives at rest."
---

Why does the BOLD signal rise after a stimulus and then fall below baseline before it recovers? In the balloon model of [Buxton, Wong and Frank (1998)](https://doi.org/10.1002/mrm.1910390602), the veins that drain a region expand as blood flows in, and the signal depends on how much deoxyhemoglobin they contain. The rise follows because added flow brings in more oxygen than the tissue extracts, and the undershoot follows because venous volume returns to baseline more slowly than flow does.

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

Both tests use $\tau_0 = 2$, $\alpha = 0.32$ and $E_0 = 0.4$. The first checks that the two rates at rest with unit inflow sum to less than $10^{-15}$ in absolute value.

The second compares `jacobian` with central differences of `rates` in volume, deoxyhemoglobin and inflow, and compares the metabolic slope with a central difference of `observables`, each with a step of $10^{-6}$ and a tolerance of $10^{-8}$. At this step the truncation and rounding errors of a central difference are both well below the tolerance, and so the test detects an error of more than about $10^{-8}$ in any entry.

```qvr
define balloon_rest() : Bool !{} =
    let p : Windkessel.Parameters = {transit = 2.0, stiffness = 0.32}
    let b : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let x <- Windkessel.rest(p)
    let rate <- Windkessel.rates(p, b, x, 1.0)
    return sum(abs(rate)) < 1e-15

define balloon_slopes() : Bool !{} =
    let p : Windkessel.Parameters = {transit = 2.0, stiffness = 0.32}
    let b : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let step = 1e-6
    let m <- Windkessel.jacobian(p, b)
    let more_volume : Real[Windkessel.Component] = [1.0 + step, 1.0]
    let less_volume : Real[Windkessel.Component] = [1.0 - step, 1.0]
    let more_deoxy : Real[Windkessel.Component] = [1.0, 1.0 + step]
    let less_deoxy : Real[Windkessel.Component] = [1.0, 1.0 - step]
    let rest <- Windkessel.rest(p)
    let up_volume <- Windkessel.rates(p, b, more_volume, 1.0)
    let down_volume <- Windkessel.rates(p, b, less_volume, 1.0)
    let up_deoxy <- Windkessel.rates(p, b, more_deoxy, 1.0)
    let down_deoxy <- Windkessel.rates(p, b, less_deoxy, 1.0)
    let up_inflow <- Windkessel.rates(p, b, rest, 1.0 + step)
    let down_inflow <- Windkessel.rates(p, b, rest, 1.0 - step)
    let high <- Windkessel.observables(p, b, rest, 1.0 + step)
    let low <- Windkessel.observables(p, b, rest, 1.0 - step)
    let volume_direction : Real[Windkessel.Component] = [1.0, 0.0]
    let deoxy_direction : Real[Windkessel.Component] = [0.0, 1.0]
    let volume_error = sum(abs((up_volume - down_volume) / (2.0 * step) - matmul(m.dynamics, volume_direction)))
    let deoxy_error = sum(abs((up_deoxy - down_deoxy) / (2.0 * step) - matmul(m.dynamics, deoxy_direction)))
    let inflow_error = sum(abs((up_inflow - down_inflow) / (2.0 * step) - m.inflow))
    let metabolism_error = abs((high.metabolism - low.metabolism) / (2.0 * step) - m.metabolism)
    return volume_error < 1e-8 && deoxy_error < 1e-8 && inflow_error < 1e-8 && metabolism_error < 1e-8

test "the balloon rests at unit inflow" [numbers=float64] =
    expect balloon_rest()

test "the balloon Jacobian matches central differences of its rates" [numbers=float64] =
    expect balloon_slopes()
```

## References

- Buxton, R. B., Wong, E. C., & Frank, L. R. (1998). Dynamics of blood flow and oxygenation changes during brain activation: The balloon model. *Magnetic Resonance in Medicine*, 39(6), 855–864. [doi:10.1002/mrm.1910390602](https://doi.org/10.1002/mrm.1910390602)
