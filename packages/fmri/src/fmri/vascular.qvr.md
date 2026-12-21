---
title: "Composing the vascular model"
description: "Combines a chosen coupling, balloon, and readout into one vascular model with checked rates and a linearization at rest."
---

How does neural activity at a location become a change in the fMRI signal measured there? The hemodynamic models that this package follows divide the answer into three physiological steps: activity raises blood flow, the added flow distends the veins and changes how much deoxyhemoglobin they hold, and the deoxyhemoglobin alters the magnetic resonance signal. Models of the three steps have been proposed and revised separately, and so this module takes each step as an argument and composes them.

A vascular model thus has three parts, whose [interfaces](vascular/interfaces.qvr.md) are defined in a module of their own: (i) a [coupling](vascular/coupling.qvr.md), which maps a neural drive $u$ to blood flow $f$; (ii) a [balloon](vascular/balloon.qvr.md), which maps blood flow to venous volume $v$ and deoxyhemoglobin content $q$; and (iii) a [readout](vascular/readout.qvr.md), which maps these quantities to a signal $y$. Flow, volume and deoxyhemoglobin are each stated relative to their resting values, so that $f = v = q = 1$ at rest, and the signal is a change from rest, so that $y = 0$ there.

`Compose(C, B, R)` returns a model whose state is indexed by the disjoint union of the coupling's components and the balloon's components, since a readout has no state of its own. Its `valid` is the conjunction of the three parts' checks, and its `rest` joins the two resting states.

`rates` and `readout` check their arguments before they evaluate the equations. Both return `InvalidParameters` when `valid` fails, and both return `InvalidState` when either part's `physical` check rejects its share of the state. `rates` returns `InvalidState` for a drive that is not finite as well. The balloon receives the coupling's flow without a further check, so a coupling is responsible for returning a positive flow on every state that its own `physical` accepts.

## Linearization

To first order in a small drive, the model is a linear system in the displacement of the state $x$ from its resting value $x_0$,

$$
\dot x = A\,(x - x_0) + b\,u, \qquad y = c^{\mathsf T}(x - x_0),
$$

which [`fmri.response`](response.qvr.md#responses-derived-from-a-vascular-model) uses as a response function. `linearization` returns $A$, $b$ and $c$ as the fields `dynamics`, `drive` and `readout`.

Let $A_C$ and $b_C$ be the derivatives of the coupling's rates with respect to its state and the drive, $\varphi_C$ the gradient of flow with respect to the coupling's state, and $A_B$ and $a_B$ the derivatives of the balloon's rates with respect to its state and flow, all evaluated at rest. By the chain rule, the composed system has

$$
A=\begin{pmatrix} A_C &0\\ a_B\varphi_C^{\mathsf T}&A_B\end{pmatrix},\qquad
b=\begin{pmatrix} b_C\\0\end{pmatrix}.
$$

The upper right block is zero because the balloon does not act on the coupling, and the lower block of $b$ is zero because the drive enters the balloon only through flow. The gradient $c$ follows from the chain rule in the same way. Its coupling block is $\varphi_C$ scaled by the readout's sensitivity to flow plus its sensitivity to oxygen metabolism times the balloon's metabolic slope, and its balloon block combines the readout's sensitivities to $v$ and $q$ with the gradients of those two observables in the balloon's state.

`linearization` assumes valid parameters and does not check them. `linearize` checks them first and returns `InvalidParameters` when they fail.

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

The test assembles the flow-inducing coupling, the Windkessel balloon and the revised readout at one parameter setting. It checks (i) that the linearization has no block from the balloon's state to the coupling's rates; (ii) that the drive enters only the coupling's components; and (iii) that the rates at the resting state under zero drive sum to less than $10^{-12}$ in absolute value. The first two comparisons are exact.

This test does not examine the lower left block or the readout gradient. The [classic vascular example](examples/classic_vascular.qvr.md) compares the flow and volume columns of $A$, and the sensitivity of the signal to $q$, with displaced evaluations of `rates` and `readout`.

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
