---
title: "Flow-inducing coupling"
description: "Neural drive sets blood flow through a decaying vasodilatory signal opposed by feedback, with the system's derivatives at rest."
---

Neural activity does not change blood flow instantly. In the model of [Friston et al. (2000)](https://doi.org/10.1006/nimg.2000.0630), it produces a vasodilatory signal $s$ that drives flow, decays, and is opposed by a feedback that restores flow to its resting level.

With drive $u$ and normalized flow $f$,

$$
\dot s=\epsilon u-\frac{s}{\tau_s}-\frac{f-1}{\tau_f},\qquad \dot f=s.
$$

The parameters are the efficacy $\epsilon$, the decay time $\tau_s$ (`signal_decay`), and the feedback constant $\tau_f$ (`feedback`). The system is a damped oscillator in $f$, so flow can fall below its resting level after a brief input. Under a constant drive, it settles at $f = 1 + \epsilon \tau_f u$.

The rates are linear in the state and the drive, so the derivatives at rest, where $(s, f) = (0, 1)$, are the coefficients themselves:

$$A_C = \begin{pmatrix} -1/\tau_s & -1/\tau_f\\ 1 & 0 \end{pmatrix}, \qquad b_C = \begin{pmatrix} \epsilon\\ 0 \end{pmatrix}.$$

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

The rates are linear, so they equal their linearization at rest for every state and drive, which the property checks exactly on drawn rational values. Under a constant drive $u$ the state $(0,\ 1 + \epsilon \tau_f u)$ is stationary.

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
```

## References

- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
