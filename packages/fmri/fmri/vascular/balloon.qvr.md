# Venous volume and deoxyhemoglobin

The venous compartment receives flow $f$ and drains flow $v^{1/\alpha}$,
where volume $v$ is relative to rest. Oxygen extraction at inflow $f$ is
$E(f)=1-(1-E_0)^{1/f}$. Normalized deoxyhemoglobin $q$ enters at rate
$fE(f)/E_0$ and leaves with outflow at concentration $q/v$.

$$
\tau_0\dot v=f-v^{1/\alpha},\qquad
\tau_0\dot q=fE(f)/E_0-v^{1/\alpha}q/v.
$$

The metabolism derivative entering the readout at rest is
$1+(1-E_0)\log(1-E_0)/E_0$. The two state derivatives of the outflow
term use $v^{1/\alpha-1}q$, so both are evaluated at $v=q=1$.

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
