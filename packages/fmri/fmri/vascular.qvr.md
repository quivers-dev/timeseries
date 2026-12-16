# Composing the vascular model

The coupling, balloon, and readout have separate parameters. The
composed state joins the coupling state to the venous state. It feeds
inflow from the coupling into the balloon and passes the resulting
observables to the readout. The classic model presents its four
components in signal, flow, volume, and deoxyhemoglobin order.

The derivative at rest is block lower triangular. Let $A_C$ and $A_B$
be the coupling and balloon state derivatives, $b_C$ the drive
derivative, $a_B$ the balloon's inflow derivative, and $\varphi_C$ the
coupling's inflow gradient. Then

$$
A=\begin{pmatrix} A_C &0\\ a_B\varphi_C^\top&A_B\end{pmatrix},\qquad
b=\begin{pmatrix} b_C\\0\end{pmatrix}.
$$

The readout gradient applies the chain rule to volume, deoxyhemoglobin,
inflow, and metabolism. Inflow and metabolism enter the coupling part
of the gradient through $\varphi_C$. Volume and deoxyhemoglobin enter
the balloon part.

```qvr
import std.data as D
import std.math as Math
import fmri.vascular.interfaces as V
import fmri.vascular.coupling as CouplingModel
import fmri.vascular.balloon as BalloonModel
import fmri.vascular.readout as ReadoutModel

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

module ClassicParts = Compose(CouplingModel.FlowInducing, BalloonModel.Windkessel, ReadoutModel.ClassicReadout)

export module Classic : V.VascularModel
    export object Component : {signal, flow, volume, deoxy}
    export family Parameters : Type = ClassicParts.Parameters
    family PartComponent : Type = ClassicParts.Component

    define to_parts(state : Real[Component]) : Real[PartComponent] !{} =
        let order : Int[PartComponent] = [0, 1, 2, 3]
        return gather(state, order, axis=0)

    define from_parts(state : Real[PartComponent]) : Real[Component] !{} =
        let order : Int[Component] = [0, 1, 2, 3]
        return gather(state, order, axis=0)

    export define valid(p : Parameters) : Bool !{} =
        ClassicParts.valid(p)

    export define rest(p : Parameters) : Real[Component] !{} =
        let state <- ClassicParts.rest(p)
        from_parts(state)

    export define rates(p : Parameters, x : Real[Component], drive : Real) : D.Result[V.VascularProblem, Real[Component]] !{} =
        let state <- to_parts(x)
        let result <- ClassicParts.rates(p, state, drive)
        case result
            D.Ok(value) =>
                let rate <- from_parts(value)
                return D.Ok(rate)
            D.Err(problem) =>
                return D.Err(problem)

    export define readout(p : Parameters, x : Real[Component]) : D.Result[V.VascularProblem, Real] !{} =
        let state <- to_parts(x)
        ClassicParts.readout(p, state)

    export define linearization(p : Parameters) : V.Linearization[Component] !{} =
        let m <- ClassicParts.linearization(p)
        let column_order : Int[PartComponent, Component] = [[0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3]]
        let row_order : Int[Component, Component] = [[0, 0, 0, 0], [1, 1, 1, 1], [2, 2, 2, 2], [3, 3, 3, 3]]
        let columns = gather(m.dynamics, column_order, axis=1)
        let dynamics = gather(columns, row_order, axis=0)
        let drive <- from_parts(m.drive)
        let readout <- from_parts(m.readout)
        return {dynamics = dynamics, drive = drive, readout = readout}

    export define linearize(p : Parameters) : D.Result[V.VascularProblem, V.Linearization[Component]] !{} =
        let valid_parameters <- ClassicParts.valid(p)
        if valid_parameters then
            let m <- linearization(p)
            return D.Ok(m)
        else
            return D.Err(V.InvalidParameters)


export define classic_parameters() : Classic.Parameters !{} =
    let baseline : V.Baseline = {extraction = 0.34, resting_volume = 0.02}
    let coupling : CouplingModel.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : BalloonModel.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    return {baseline = baseline, coupling = coupling, balloon = balloon, readout = unit}

```

## Tests

The classic model has zero derivatives and zero BOLD signal at rest.
At a constant drive of $u=0.1$ its steady state has
$f=1+\epsilon\tau_f u$, $v=f^\alpha$, and $q=vE(f)/E_0$. Both tests check
the composed equations. A third example perturbs inflow and volume by
$10^{-6}$ to check the corresponding columns of the Jacobian.

```qvr
define matches_rates(
    measured : D.Result[V.VascularProblem, Real[Classic.Component]],
    expected : Real[Classic.Component], tolerance : Real,
) : Bool !{} =
    let valid <- D.is_ok(measured)
    let optional <- D.result_to_option(measured)
    let actual <- D.option_get_or(optional, expected)
    let magnitude = sum(abs(actual - expected))
    return valid && magnitude < tolerance

define matches_signal(measured : D.Result[V.VascularProblem, Real], expected : Real) : Bool !{} =
    let valid <- D.is_ok(measured)
    let optional <- D.result_to_option(measured)
    let actual <- D.option_get_or(optional, expected)
    let error = abs(actual - expected)
    return valid && error < 1e-12

define resting_example() : Bool !{} =
    let p <- classic_parameters()
    let x <- Classic.rest(p)
    let rates <- Classic.rates(p, x, 0.0)
    let signal <- Classic.readout(p, x)
    let m <- Classic.linearization(p)
    let checked <- Classic.linearize(p)
    let valid <- D.is_ok(checked)
    let shifted <- Classic.readout(p, [0.0, 1.0, 1.0, 1.01])
    let displacement : Real[Classic.Component] = [0.0, 0.0, 0.0, 0.01]
    let rates_match <- matches_rates(rates, [0.0, 0.0, 0.0, 0.0], 1e-12)
    let rest_matches <- matches_signal(signal, 0.0)
    let shift_matches <- matches_signal(shifted, sum(m.readout * displacement))
    return valid && rates_match && rest_matches && shift_matches

define steady_example() : Bool !{} =
    let p <- classic_parameters()
    let flow = 1.0 + p.coupling.efficacy * p.coupling.feedback * 0.1
    let volume = exp(p.balloon.stiffness * log(flow))
    let extraction = 1.0 - exp(log(1.0 - p.baseline.extraction) / flow)
    let slopes <- Classic.rates(p, [0.0, flow, volume, volume * extraction / p.baseline.extraction], 0.1)
    let correct <- matches_rates(slopes, [0.0, 0.0, 0.0, 0.0], 1e-12)
    return correct

define jacobian_example() : Bool !{} =
    let p <- classic_parameters()
    let delta = 1e-6
    let m <- Classic.linearization(p)
    let by_inflow <- Classic.rates(p, [0.0, 1.0 + delta, 1.0, 1.0], 0.0)
    let by_volume <- Classic.rates(p, [0.0, 1.0, 1.0 + delta, 1.0], 0.0)
    let driven <- Classic.rates(p, [0.0, 1.0, 1.0, 1.0], 1.0)
    let inflow : Real[Classic.Component] = [0.0, delta, 0.0, 0.0]
    let volume : Real[Classic.Component] = [0.0, 0.0, delta, 0.0]
    let inflow_matches <- matches_rates(by_inflow, matmul(m.dynamics, inflow), 1e-9)
    let volume_matches <- matches_rates(by_volume, matmul(m.dynamics, volume), 1e-9)
    let drive_matches <- matches_rates(driven, m.drive, 1e-12)
    return inflow_matches && volume_matches && drive_matches

test "rest and constant drive give the stated steady states" [numbers=float64] =
    expect resting_example()
    expect steady_example()

test "the classic linearization agrees with the rate derivatives" [numbers=float64] =
    expect jacobian_example()
```
