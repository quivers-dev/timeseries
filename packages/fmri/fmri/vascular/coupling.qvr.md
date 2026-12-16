# Flow-inducing coupling

The signal $s$ increases with drive $u$, decays at rate $1/\tau_s$, and is
inhibited by inflow above its resting value. The normalized flow $f$
changes at rate $s$.

$$
\dot s=\epsilon u-s/\tau_s-(f-1)/\tau_f,\qquad \dot f=s.
$$

At rest $(s,f)=(0,1)$. The derivatives of the vector field with respect
to state and drive give the two rows of the coupling Jacobian.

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
