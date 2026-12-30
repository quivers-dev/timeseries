---
title: "Composing the vascular model"
description: "Combines a chosen coupling, balloon, and readout into one vascular model with checked rates and a linearization at rest."
---

A vascular model describes how neural activity at a location becomes a change in the fMRI signal measured there. The hemodynamic models that this package follows divide the process into three physiological steps: activity raises blood flow, the added flow distends the veins and changes how much deoxyhemoglobin they hold, and the deoxyhemoglobin alters the magnetic resonance signal. Models of the three steps have been proposed and revised separately, and so this module takes each step as an argument and composes them.

A vascular model thus has three parts, whose [interfaces](vascular/interfaces.qvr.md) are defined in a module of their own: (i) a [coupling](vascular/coupling.qvr.md), which maps a neural drive $u$ to blood flow $f$; (ii) a [balloon](vascular/balloon.qvr.md), which maps blood flow to venous volume $v$ and deoxyhemoglobin content $q$; and (iii) a [readout](vascular/readout.qvr.md), which maps these quantities to a signal $y$. Flow, volume and deoxyhemoglobin are each stated relative to their resting values, so that $f = v = q = 1$ at rest, and the signal is a change from rest, so that $y = 0$ there.

`Compose(C, B, R)` returns a model whose state is indexed by the disjoint union of the coupling's components and the balloon's components, since a readout has no state of its own. Its `valid` is the conjunction of the three parts' checks, and its `rest` joins the two resting states.

`rates` and `readout` check their arguments before they evaluate the equations. Both return `InvalidParameters` when `valid` fails, and both return `InvalidState` when either part's `physical` check rejects its share of the state. `rates` returns `InvalidState` for a drive that is not finite as well.

After the state check, both functions evaluate the coupling's flow and return `InvalidState` unless it is finite and positive. The balloon thus receives no flow outside its domain from either function, even when a coupling's own `physical` accepts a state at which its flow is not positive. `field` evaluates the same equations without any check, and `rates` returns the value of `field` once the checks pass. `linearization` and `linearize` evaluate only the Jacobians at rest and make no such check.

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
                let flowing <- Math.finite(f)
                if flowing && f > 0.0 then
                    let result <- field(p, x, drive)
                    return D.Ok(result)
                else
                    return D.Err(V.InvalidState)
            else
                return D.Err(V.InvalidState)
        else
            return D.Err(V.InvalidParameters)

    export define field(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{} =
        let (xc, xb) <- parts(x)
        let f <- C.inflow(p.coupling, xc)
        let dc <- C.rates(p.coupling, xc, drive)
        let db <- B.rates(p.balloon, p.baseline, xb, f)
        let select_rate = case { coupled(c) => dc[c], venous(v) => db[v] }
        return for k : Component. select_rate(k)

    export define readout(p : Parameters, x : Real[Component]) : D.Result[V.VascularProblem, Real] !{} =
        let params <- valid(p)
        if params then
            let (xc, xb) <- parts(x)
            let state <- physical(xc, xb)
            if state then
                let f <- C.inflow(p.coupling, xc)
                let flowing <- Math.finite(f)
                if flowing && f > 0.0 then
                    let observables <- B.observables(p.balloon, p.baseline, xb, f)
                    let result <- R.value(p.readout, p.baseline, observables)
                    return D.Ok(result)
                else
                    return D.Err(V.InvalidState)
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

The first test assembles the flow-inducing coupling, the Windkessel balloon and the revised readout at one parameter setting. It checks (i) that the linearization has no block from the balloon's state to the coupling's rates; (ii) that the drive enters only the coupling's components; and (iii) that the absolute values of the rates at the resting state under zero drive sum to less than $10^{-12}$. The first two comparisons are exact.

Four further tests examine the remaining blocks and the refusals. The second and third tests compare derivatives with central differences, using a step of $10^{-6}$ and a tolerance of $10^{-8}$.

The second test composes the same coupling and balloon with two readouts that isolate one path each: `Perfusion`, whose signal depends on flow alone, and `Metabolic`, a readout defined for this test with $y = a\,(m - 1)$, which depends on oxygen metabolism alone. It compares each entry of both readout gradients with a central difference of `readout`. It also compares the gradient under `Perfusion` exactly with $(0, a, 0, 0)$ for $a = 2.5$, and it requires the flow entry of the gradient under `Metabolic` to be positive.

The third test compares all four columns of the dynamics and all four entries of the readout gradient of the assembled model with central differences of `rates` and `readout`. The fourth checks the problem that each function reports: `InvalidParameters` from `rates`, `readout` and `linearize` for a transit time of zero, and `InvalidState` from `rates` and `readout` for a flow of zero and from `rates` for a negative volume and an infinite drive. It also requires `linearize` to return a value at the valid parameters.

The fifth test uses `Shifted`, a coupling defined for this test whose flow is $x_f - 1$ and whose `physical` accepts any finite state. Composed with the balloon and the revised readout, it gives `InvalidState` from `rates` and `readout` at a flow of zero and at a negative flow, and zero rates and zero signal at unit flow.

A property evaluates the readout laws of [`fmri.vascular.interfaces`](vascular/interfaces.qvr.md#laws-of-the-parts) at `Metabolic` and the coupling laws at `Shifted`, at three extraction fractions and two scales (6 assignments). The model laws of that module cannot be evaluated at an application of `Compose`, which is not ascribed `VascularModel`: the `Component` of the signature is an enumerated set, while the state of `Compose` is indexed by a variant of the two parts' components. The second and third tests thus make their comparisons directly. The [classic vascular example](examples/classic_vascular.qvr.md) wraps one application in a module that is ascribed `VascularModel` and evaluates the model laws there.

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

module Metabolic : V.Readout
    export family Parameters : Type = {scale : Real}

    export define valid(p : Parameters, b : V.Baseline) : Bool !{} =
        let baseline <- V.valid_baseline(b)
        let finite <- Math.finite(p.scale)
        return baseline && finite

    export define value(p : Parameters, b : V.Baseline, state : V.VenousState) : Real !{} =
        return p.scale * (state.metabolism - 1.0)

    export define gradient(p : Parameters, b : V.Baseline) : V.ReadoutGradient !{} =
        return {volume = 0.0, deoxy = 0.0, inflow = 0.0, metabolism = p.scale}

module Shifted : V.Coupling
    export object Component : {signal, flow}
    export family Parameters : Type = Unit

    export define valid(p : Parameters) : Bool !{} =
        return true

    export define physical(x : Real[Component]) : Bool !{} =
        let finite_signal <- Math.finite(x[signal])
        let finite_flow <- Math.finite(x[flow])
        return finite_signal && finite_flow

    export define rest(p : Parameters) : Real[Component] !{} =
        return [0.0, 1.0]

    export define rates(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{} =
        return [0.0, x[signal]]

    export define inflow(p : Parameters, x : Real[Component]) : Real !{} =
        return x[flow] - 1.0

    export define jacobian(p : Parameters) : V.CouplingJacobian[Component] !{} =
        let dynamics : Real[Component, Component] = [[0.0, 0.0], [1.0, 0.0]]
        return {dynamics = dynamics, drive = [0.0, 0.0], inflow = [0.0, 1.0]}

module Flow = Compose(Coupling.FlowInducing, Balloon.Windkessel, Readout.Perfusion)
module Oxygen = Compose(Coupling.FlowInducing, Balloon.Windkessel, Metabolic)
module Unchecked = Compose(Shifted, Balloon.Windkessel, Readout.RevisedReadout)

define slope_matches(up : D.Result[V.VascularProblem, Real], down : D.Result[V.VascularProblem, Real], step : Real, expected : Real) : Bool !{} =
    case (up, down)
        (D.Ok(high), D.Ok(low)) =>
            return abs((high - low) / (2.0 * step) - expected) < 1e-8
        _ =>
            return false

define column_matches(
    up : D.Result[V.VascularProblem, Real[Assembled.Component]],
    down : D.Result[V.VascularProblem, Real[Assembled.Component]],
    step : Real, expected : Real[Assembled.Component],
) : Bool !{} =
    case (up, down)
        (D.Ok(high), D.Ok(low)) =>
            return sum(abs((high - low) / (2.0 * step) - expected)) < 1e-8
        _ =>
            return false

define is_problem[A : Type](result : D.Result[V.VascularProblem, A], expected : V.VascularProblem) : Bool !{} =
    case result
        D.Err(problem) =>
            return problem == expected
        D.Ok(_) =>
            return false

define flow_readout() : Bool !{} =
    let baseline : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let coupling : Coupling.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : Balloon.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    let p : Flow.Parameters = {baseline = baseline, coupling = coupling, balloon = balloon, readout = {scale = 2.5}}
    let step = 1e-6
    let m <- Flow.linearization(p)
    let up_signal <- Flow.readout(p, [step, 1.0, 1.0, 1.0])
    let down_signal <- Flow.readout(p, [-step, 1.0, 1.0, 1.0])
    let up_flow <- Flow.readout(p, [0.0, 1.0 + step, 1.0, 1.0])
    let down_flow <- Flow.readout(p, [0.0, 1.0 - step, 1.0, 1.0])
    let up_volume <- Flow.readout(p, [0.0, 1.0, 1.0 + step, 1.0])
    let down_volume <- Flow.readout(p, [0.0, 1.0, 1.0 - step, 1.0])
    let up_deoxy <- Flow.readout(p, [0.0, 1.0, 1.0, 1.0 + step])
    let down_deoxy <- Flow.readout(p, [0.0, 1.0, 1.0, 1.0 - step])
    let signal <- slope_matches(up_signal, down_signal, step, m.readout[0])
    let flow <- slope_matches(up_flow, down_flow, step, m.readout[1])
    let volume <- slope_matches(up_volume, down_volume, step, m.readout[2])
    let deoxy <- slope_matches(up_deoxy, down_deoxy, step, m.readout[3])
    let expected : Real[Flow.Component] = [0.0, 2.5, 0.0, 0.0]
    return signal && flow && volume && deoxy && sum(abs(m.readout - expected)) == 0.0

define oxygen_readout() : Bool !{} =
    let baseline : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let coupling : Coupling.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : Balloon.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    let p : Oxygen.Parameters = {baseline = baseline, coupling = coupling, balloon = balloon, readout = {scale = 2.5}}
    let step = 1e-6
    let m <- Oxygen.linearization(p)
    let up_signal <- Oxygen.readout(p, [step, 1.0, 1.0, 1.0])
    let down_signal <- Oxygen.readout(p, [-step, 1.0, 1.0, 1.0])
    let up_flow <- Oxygen.readout(p, [0.0, 1.0 + step, 1.0, 1.0])
    let down_flow <- Oxygen.readout(p, [0.0, 1.0 - step, 1.0, 1.0])
    let up_volume <- Oxygen.readout(p, [0.0, 1.0, 1.0 + step, 1.0])
    let down_volume <- Oxygen.readout(p, [0.0, 1.0, 1.0 - step, 1.0])
    let up_deoxy <- Oxygen.readout(p, [0.0, 1.0, 1.0, 1.0 + step])
    let down_deoxy <- Oxygen.readout(p, [0.0, 1.0, 1.0, 1.0 - step])
    let signal <- slope_matches(up_signal, down_signal, step, m.readout[0])
    let flow <- slope_matches(up_flow, down_flow, step, m.readout[1])
    let volume <- slope_matches(up_volume, down_volume, step, m.readout[2])
    let deoxy <- slope_matches(up_deoxy, down_deoxy, step, m.readout[3])
    return signal && flow && volume && deoxy && m.readout[1] > 0.0

define assembled_derivatives() : Bool !{} =
    let baseline : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let coupling : Coupling.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : Balloon.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    let readout : Readout.RevisedReadout.Parameters = {echo_time = 0.04, ratio = 1.0, relaxation_slope = 25.0, frequency_offset = 40.3}
    let p : Assembled.Parameters = {baseline = baseline, coupling = coupling, balloon = balloon, readout = readout}
    let step = 1e-6
    let m <- Assembled.linearization(p)
    let e_signal : Real[Assembled.Component] = [1.0, 0.0, 0.0, 0.0]
    let e_flow : Real[Assembled.Component] = [0.0, 1.0, 0.0, 0.0]
    let e_volume : Real[Assembled.Component] = [0.0, 0.0, 1.0, 0.0]
    let e_deoxy : Real[Assembled.Component] = [0.0, 0.0, 0.0, 1.0]
    let rest <- Assembled.rest(p)
    let up_signal <- Assembled.rates(p, rest + step * e_signal, 0.0)
    let down_signal <- Assembled.rates(p, rest - step * e_signal, 0.0)
    let up_flow <- Assembled.rates(p, rest + step * e_flow, 0.0)
    let down_flow <- Assembled.rates(p, rest - step * e_flow, 0.0)
    let up_volume <- Assembled.rates(p, rest + step * e_volume, 0.0)
    let down_volume <- Assembled.rates(p, rest - step * e_volume, 0.0)
    let up_deoxy <- Assembled.rates(p, rest + step * e_deoxy, 0.0)
    let down_deoxy <- Assembled.rates(p, rest - step * e_deoxy, 0.0)
    let signal_column <- column_matches(up_signal, down_signal, step, matmul(m.dynamics, e_signal))
    let flow_column <- column_matches(up_flow, down_flow, step, matmul(m.dynamics, e_flow))
    let volume_column <- column_matches(up_volume, down_volume, step, matmul(m.dynamics, e_volume))
    let deoxy_column <- column_matches(up_deoxy, down_deoxy, step, matmul(m.dynamics, e_deoxy))
    let up_signal_readout <- Assembled.readout(p, rest + step * e_signal)
    let down_signal_readout <- Assembled.readout(p, rest - step * e_signal)
    let up_flow_readout <- Assembled.readout(p, rest + step * e_flow)
    let down_flow_readout <- Assembled.readout(p, rest - step * e_flow)
    let up_volume_readout <- Assembled.readout(p, rest + step * e_volume)
    let down_volume_readout <- Assembled.readout(p, rest - step * e_volume)
    let up_deoxy_readout <- Assembled.readout(p, rest + step * e_deoxy)
    let down_deoxy_readout <- Assembled.readout(p, rest - step * e_deoxy)
    let signal_slope <- slope_matches(up_signal_readout, down_signal_readout, step, m.readout[0])
    let flow_slope <- slope_matches(up_flow_readout, down_flow_readout, step, m.readout[1])
    let volume_slope <- slope_matches(up_volume_readout, down_volume_readout, step, m.readout[2])
    let deoxy_slope <- slope_matches(up_deoxy_readout, down_deoxy_readout, step, m.readout[3])
    let columns = signal_column && flow_column && volume_column && deoxy_column
    let slopes = signal_slope && flow_slope && volume_slope && deoxy_slope
    return columns && slopes

define rejections() : Bool !{} =
    let baseline : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let coupling : Coupling.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : Balloon.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    let stalled_balloon : Balloon.Windkessel.Parameters = {transit = 0.0, stiffness = 0.33}
    let readout : Readout.RevisedReadout.Parameters = {echo_time = 0.04, ratio = 1.0, relaxation_slope = 25.0, frequency_offset = 40.3}
    let p : Assembled.Parameters = {baseline = baseline, coupling = coupling, balloon = balloon, readout = readout}
    let stalled : Assembled.Parameters = {baseline = baseline, coupling = coupling, balloon = stalled_balloon, readout = readout}
    let infinity <- Math.inf()
    let rest <- Assembled.rest(p)
    let no_flow <- Assembled.rates(p, [0.0, 0.0, 1.0, 1.0], 0.0)
    let negative_volume <- Assembled.rates(p, [0.0, 1.0, -1.0, 1.0], 0.0)
    let unbounded_drive <- Assembled.rates(p, rest, infinity)
    let invalid_rates <- Assembled.rates(stalled, rest, 0.0)
    let no_flow_signal <- Assembled.readout(p, [0.0, 0.0, 1.0, 1.0])
    let invalid_signal <- Assembled.readout(stalled, rest)
    let invalid_linearization <- Assembled.linearize(stalled)
    let checked_linearization <- Assembled.linearize(p)
    let a <- is_problem(no_flow, V.InvalidState)
    let b <- is_problem(negative_volume, V.InvalidState)
    let c <- is_problem(unbounded_drive, V.InvalidState)
    let d <- is_problem(invalid_rates, V.InvalidParameters)
    let e <- is_problem(no_flow_signal, V.InvalidState)
    let f <- is_problem(invalid_signal, V.InvalidParameters)
    let g <- is_problem(invalid_linearization, V.InvalidParameters)
    let h <- D.is_ok(checked_linearization)
    return a && b && c && d && e && f && g && h

define coupled_flow_checked() : Bool !{} =
    let baseline : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let balloon : Balloon.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    let readout : Readout.RevisedReadout.Parameters = {echo_time = 0.04, ratio = 1.0, relaxation_slope = 25.0, frequency_offset = 40.3}
    let p : Unchecked.Parameters = {baseline = baseline, coupling = unit, balloon = balloon, readout = readout}
    let zero_rates <- Unchecked.rates(p, [0.0, 1.0, 1.0, 1.0], 0.0)
    let negative_rates <- Unchecked.rates(p, [0.0, 0.5, 1.0, 1.0], 0.0)
    let zero_signal <- Unchecked.readout(p, [0.0, 1.0, 1.0, 1.0])
    let negative_signal <- Unchecked.readout(p, [0.0, 0.5, 1.0, 1.0])
    let unit_rates <- Unchecked.rates(p, [0.0, 2.0, 1.0, 1.0], 0.0)
    let unit_signal <- Unchecked.readout(p, [0.0, 2.0, 1.0, 1.0])
    let a <- is_problem(zero_rates, V.InvalidState)
    let b <- is_problem(negative_rates, V.InvalidState)
    let c <- is_problem(zero_signal, V.InvalidState)
    let d <- is_problem(negative_signal, V.InvalidState)
    case (unit_rates, unit_signal)
        (D.Ok(rates), D.Ok(signal)) =>
            return a && b && c && d && sum(abs(rates)) < 1e-12 && signal == 0.0
        _ =>
            return false

test "the composed readout gradient matches central differences, including the flow and metabolism paths" [numbers=float64] =
    expect flow_readout()
    expect oxygen_readout()

test "every column of the composed dynamics and every entry of its readout gradient match central differences" [numbers=float64] =
    expect assembled_derivatives()

define test_part_laws(extraction : Real, scale : Real) : Bool !{} =
    let baseline : V.Baseline = {extraction = extraction, resting_volume = 0.04}
    let metabolic <- V.readout_laws(Metabolic, {scale = scale}, baseline)
    let shifted <- V.coupling_laws(Shifted, unit)
    return metabolic && shifted

property "the parts defined for these tests meet the laws of their signatures" [numbers=float64] forall (extraction : Real in [17/50, 2/5, 4/5], scale : Real in [-1, 5/2]) =
    expect test_part_laws(extraction, scale)

test "composed rates, readout and linearize report invalid parameters and unphysical states" [numbers=float64] =
    expect rejections()

test "a coupling's flow must be positive and finite before the balloon receives it" [numbers=float64] =
    expect coupled_flow_checked()
```
