---
title: "Flow-inducing coupling"
description: "Neural drive sets blood flow through a decaying vasodilatory signal opposed by feedback, with the system's derivatives at rest."
---

Blood flow follows a change in neural activity with a delay and then returns to rest. In the model of [Friston, Mechelli, Turner and Price (2000)](https://doi.org/10.1006/nimg.2000.0630), activity does not act on flow directly. It produces a vasodilatory signal $s$ that drives flow, decays on its own, and is opposed by a feedback that restores flow to its resting level.

## The state equations

Let $u$ be the neural drive and $f$ the blood flow relative to its resting value, so that $f = 1$ at rest. The signal and the flow follow

$$
\dot s=\epsilon u-\frac{s}{\tau_s}-\frac{f-1}{\tau_f},\qquad \dot f=s.
$$

The parameters are the efficacy $\epsilon$ with which the drive raises the signal (`efficacy`), the time constant $\tau_s$ of the signal's decay (`signal_decay`), and the time constant $\tau_f$ of the feedback from flow (`feedback`). Since $\dot f = s$, the signal has units of inverse time. With time in seconds, $\tau_s$ is thus in seconds and $\tau_f$ in seconds squared.

Eliminating $s$ gives the second-order equation $\ddot f + \dot f/\tau_s + (f - 1)/\tau_f = \epsilon u$, which is a damped oscillator in $f$. It oscillates when $\tau_f < 4\tau_s^2$, and in that case flow falls below its resting level after a brief input before it settles. Under a constant drive, flow settles at $f = 1 + \epsilon \tau_f u$ with $s = 0$.

The rates are linear in the state and the drive, and so their derivatives at rest, where $(s, f) = (0, 1)$, are the coefficients themselves:

$$A_C = \begin{pmatrix} -1/\tau_s & -1/\tau_f\\ 1 & 0 \end{pmatrix}, \qquad b_C = \begin{pmatrix} \epsilon\\ 0 \end{pmatrix}.$$

## The module

`FlowInducing` implements the [`Coupling`](interfaces.qvr.md) signature with the components `signal` and `flow`, in that order. `valid` requires all three parameters to be positive and finite. `physical` requires a finite signal and a positive, finite flow, since the [balloon](balloon.qvr.md) divides by flow. `rates` evaluates the equations above without checking its arguments, `inflow` returns the flow component, and `jacobian` returns $A_C$, $b_C$ and the gradient $(0, 1)$ of flow in the state.

```qvr
import std.math as Math
import fmri.vascular.interfaces as V

export module FlowInducing : V.Coupling
    export object Component : {signal, flow}
    export family Parameters : Type = {efficacy : Real, signal_decay : Real, feedback : Real}

    export define valid(p : Parameters) : Bool !{} =
        let bound <- Math.inf()
        return p.efficacy > 0.0 && p.efficacy < bound && p.signal_decay > 0.0 && p.signal_decay < bound && p.feedback > 0.0 && p.feedback < bound

    export define physical(x : Real[Component]) : Bool !{} =
        let bound <- Math.inf()
        return x[signal] > -bound && x[signal] < bound && x[flow] > 0.0 && x[flow] < bound

    export define rest(p : Parameters) : Real[Component] !{} =
        return [0.0, 1.0]

    export define rates(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{} =
        let signal_rate = p.efficacy * drive - x[signal] / p.signal_decay - (x[flow] - 1.0) / p.feedback
        return [signal_rate, x[signal]]

    export define inflow(p : Parameters, x : Real[Component]) : Real !{} =
        return x[flow]

    export define jacobian(p : Parameters) : V.CouplingJacobian[Component] !{} =
        let dynamics : Real[Component, Component] = [[-1.0 / p.signal_decay, -1.0 / p.feedback], [1.0, 0.0]]
        return {dynamics = dynamics, drive = [p.efficacy, 0.0], inflow = [0.0, 1.0]}
```

## Tests

Since the rates are linear, they equal their linearization at rest for every state and drive. The first property checks this identity with exact equality on 60 generated rational triples of signal, flow and drive at one parameter setting. A discrepancy of any size between a coefficient of `jacobian` and the corresponding coefficient of `rates` would thus fail it, though an error made identically in both would pass.

The test checks the steady state without reference to `jacobian`. At the same parameters and a constant drive $u = 3$, the rates at the state $(0,\ 1 + \epsilon \tau_f u)$ are exactly zero.

A second property evaluates the coupling laws of [`fmri.vascular.interfaces`](interfaces.qvr.md#laws-of-the-parts) at 18 settings of $\epsilon$, $\tau_s$ and $\tau_f$. These laws compare `jacobian` with central differences of `rates` and `inflow`, and so they also check the gradient of flow, which the first property does not use.

```qvr
define linear_rates(signal : Real, flow : Real, drive : Real) : Bool !{} =
    let p : FlowInducing.Parameters = {efficacy = 0.5, signal_decay = 0.8, feedback = 2.5}
    let state : Real[FlowInducing.Component] = [signal, flow]
    let rest <- FlowInducing.rest(p)
    let rate <- FlowInducing.rates(p, state, drive)
    let m <- FlowInducing.jacobian(p)
    let predicted = matmul(m.dynamics, state - rest) + drive * m.drive
    return sum(abs(rate - predicted)) == 0.0

property "the coupling rates equal their linearization at rest" [cases=60, seed=23] forall (signal : Real, flow : Real, drive : Real) =
    expect linear_rates(signal, flow, drive)

define steady_flow() : Bool !{} =
    let p : FlowInducing.Parameters = {efficacy = 0.5, signal_decay = 0.8, feedback = 2.5}
    let state : Real[FlowInducing.Component] = [0.0, 1.0 + 0.5 * 2.5 * 3.0]
    let rate <- FlowInducing.rates(p, state, 3.0)
    return sum(abs(rate)) == 0.0

test "a constant drive holds flow at one plus efficacy times feedback times drive" =
    expect steady_flow()

define flow_laws(efficacy : Real, signal_decay : Real, feedback : Real) : Bool !{} =
    let p : FlowInducing.Parameters = {efficacy = efficacy, signal_decay = signal_decay, feedback = feedback}
    V.coupling_laws(FlowInducing, p)

property "the flow-inducing coupling meets the coupling laws" [numbers=float64] forall (efficacy : Real in [1/2, 1, 3], signal_decay : Real in [4/5, 77/50], feedback : Real in [41/25, 123/50, 4]) =
    expect flow_laws(efficacy, signal_decay, feedback)
```

## References

- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
