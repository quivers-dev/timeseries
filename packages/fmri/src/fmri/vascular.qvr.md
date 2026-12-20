---
title: "Composing the vascular model"
description: "Combines a chosen coupling, balloon, and readout into one vascular model with checked rates and a linearization at rest."
---

Neural activity changes the fMRI signal through several physiological steps. It increases blood flow, the flow expands the veins and changes how much deoxygenated blood they hold, and that blood alters the magnetic resonance signal. Models of the steps have been proposed and revised separately, so this module lets each be chosen separately and composes them.

A vascular model has three parts, whose [interfaces](vascular/interfaces.qvr.md) are in a module of their own:

- a [coupling](vascular/coupling.qvr.md), from neural drive $u$ to blood flow $f$,
- a [balloon](vascular/balloon.qvr.md), from blood flow to venous volume $v$ and deoxyhemoglobin $q$,
- and a [readout](vascular/readout.qvr.md), from these quantities to a signal $y$.

`Compose` returns a model whose state consists of the states of the first two. Its `rates` and `readout` check the parameters and the state before they evaluate the equations.

## Linearization

For a weak input, the model behaves as a linear system, which [`fmri.response`](response.qvr.md#responses-derived-from-a-vascular-model) uses as a response function. Let $A_C$ and $b_C$ be the derivatives of the coupling's rates with respect to its state and the drive, $\varphi_C$ the gradient of flow with respect to the coupling's state, and $A_B$ and $a_B$ the derivatives of the balloon's rates with respect to its state and flow, all evaluated at rest. By the chain rule, the composed system has

$$
A=\begin{pmatrix} A_C &0\\ a_B\varphi_C^{\mathsf T}&A_B\end{pmatrix},\qquad
b=\begin{pmatrix} b_C\\0\end{pmatrix}.
$$

The zero block reflects that the balloon does not affect the coupling. The gradient of the readout is computed in the same way. It reaches the coupling's state through flow and oxygen metabolism, and the balloon's state through $v$ and $q$.

```qvr
import std.data as D
import std.math as Math
import fmri.vascular.interfaces as V
import fmri.vascular.coupling as Coupling
import fmri.vascular.balloon as Balloon
import fmri.vascular.readout as Readout

export import fmri.vascular.interfaces

export module Compose(C : V.Coupling, B : V.Balloon, R : V.Readout)
    export family Component : Type = <coupled : C.Component, venous : B.Component>
    export family Parameters : Type = {baseline : V.Baseline, coupling : C.Parameters, balloon : B.Parameters, readout : R.Parameters}

    export define valid(p : Parameters) : Bool !{} =
        let c <- C.valid(p.coupling)
        let b <- B.valid(p.balloon, p.baseline)
        let r <- R.valid(p.readout, p.baseline)
        return c && b && r

    export define rest(p : Parameters) : Real[Component] !{} =
        let xc <- C.rest(p.coupling)
        let xb <- B.rest(p.balloon)
        let select_state = case { coupled(c) => xc[c], venous(v) => xb[v] }
        return for k : Component. select_state(k)

    define parts(x : Real[Component]) : Real[C.Component] * Real[B.Component] !{} =
        let xc = for c : C.Component. x[<coupled = c>]
        let xb = for v : B.Component. x[<venous = v>]
        return (xc, xb)

    define physical(xc : Real[C.Component], xb : Real[B.Component]) : Bool !{} =
        let c <- C.physical(xc)
        let b <- B.physical(xb)
        return c && b

    export define rates(p : Parameters, x : Real[Component], drive : Real) : D.Result[V.VascularProblem, Real[Component]] !{} =
        let params <- valid(p)
        if params then
            let (xc, xb) <- parts(x)
            let state <- physical(xc, xb)
            let input <- Math.finite(drive)
            if state && input then
                let f <- C.inflow(p.coupling, xc)
                let dc <- C.rates(p.coupling, xc, drive)
                let db <- B.rates(p.balloon, p.baseline, xb, f)
                let select_rate = case { coupled(c) => dc[c], venous(v) => db[v] }
                let result = for k : Component. select_rate(k)
                return D.Ok(result)
            else
                return D.Err(V.InvalidState)
        else
            return D.Err(V.InvalidParameters)

    export define readout(p : Parameters, x : Real[Component]) : D.Result[V.VascularProblem, Real] !{} =
        let params <- valid(p)
        if params then
            let (xc, xb) <- parts(x)
            let state <- physical(xc, xb)
            if state then
                let f <- C.inflow(p.coupling, xc)
                let observables <- B.observables(p.balloon, p.baseline, xb, f)
                let result <- R.value(p.readout, p.baseline, observables)
                return D.Ok(result)
            else
                return D.Err(V.InvalidState)
        else
            return D.Err(V.InvalidParameters)

    export define linearization(p : Parameters) : V.Linearization[Component] !{} =
        let c <- C.jacobian(p.coupling)
        let b <- B.jacobian(p.balloon, p.baseline)
        let r <- R.gradient(p.readout, p.baseline)
        let coupling_identity = diag(for i : C.Component. 1.0)
        let venous_identity = diag(for i : B.Component. 1.0)
        let coupling_zero = for i : C.Component. 0.0
        let venous_zero = for i : B.Component. 0.0
        let embed_coupling = case { coupled(i) => coupling_identity[i], venous(_) => coupling_zero }
        let embed_venous = case { coupled(_) => venous_zero, venous(i) => venous_identity[i] }
        let coupling = for i : Component. embed_coupling(i)
        let venous = for i : Component. embed_venous(i)
        let cross = outer(b.inflow, c.inflow)
        let coupling_dynamics = matmul(matmul(coupling, c.dynamics), transpose(coupling))
        let venous_dynamics = matmul(matmul(venous, b.dynamics), transpose(venous))
        let coupling_to_venous = matmul(matmul(venous, cross), transpose(coupling))
        let dynamics = coupling_dynamics + venous_dynamics + coupling_to_venous
        let drive = matmul(coupling, c.drive)
        let readout_inflow = r.inflow + r.metabolism * b.metabolism
        let coupling_readout = matmul(coupling, readout_inflow * c.inflow)
        let venous_readout = matmul(venous, r.volume * b.volume + r.deoxy * b.deoxy)
        let readout = coupling_readout + venous_readout
        return {dynamics = dynamics, drive = drive, readout = readout}

    export define linearize(p : Parameters) : D.Result[V.VascularProblem, V.Linearization[Component]] !{} =
        let params <- valid(p)
        if params then
            let result <- linearization(p)
            return D.Ok(result)
        else
            return D.Err(V.InvalidParameters)
```

## Tests

The test assembles the flow-inducing coupling, the Windkessel balloon and the revised readout. Its linearization has no block from the balloon's state to the coupling's rates, the drive enters only the coupling, and the model rests at zero drive.

```qvr
module Assembled = Compose(Coupling.FlowInducing, Balloon.Windkessel, Readout.RevisedReadout)

define block_structure() : Bool !{} =
    let baseline : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let coupling : Coupling.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : Balloon.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    let readout : Readout.RevisedReadout.Parameters = {echo_time = 0.04, ratio = 1.0, relaxation_slope = 25.0, frequency_offset = 40.3}
    let p : Assembled.Parameters = {baseline = baseline, coupling = coupling, balloon = balloon, readout = readout}
    let m <- Assembled.linearization(p)
    let rest <- Assembled.rest(p)
    let rates <- Assembled.rates(p, rest, 0.0)
    let on_coupled = case { coupled(_) => 1.0, venous(_) => 0.0 }
    let coupled = for k : Assembled.Component. on_coupled(k)
    let venous = 1.0 - coupled
    let upper = sum(sum(abs(matmul(matmul(diag(coupled), m.dynamics), diag(venous)))))
    let driven = sum(abs(m.drive * venous))
    case rates
        D.Ok(values) =>
            return upper == 0.0 && driven == 0.0 && sum(abs(values)) < 1e-12
        D.Err(_) =>
            return false

test "the balloon does not feed back on the coupling and the drive enters the coupling alone" [numbers=float64] =
    expect block_structure()
```
