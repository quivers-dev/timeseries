---
title: "A classic vascular response"
description: "Assembles the Friston balloon model from vascular parts, checks its resting and steady states, and derives its linear response function."
---

A physiological model of the vasculature implies a response function. This example builds the hemodynamic model of [Friston, Mechelli, Turner and Price (2000)](https://doi.org/10.1006/nimg.2000.0630) from the parts in [`fmri.vascular`](../vascular.qvr.md): the [flow-inducing coupling](../vascular/coupling.qvr.md), the [balloon](../vascular/balloon.qvr.md), and the [classic BOLD readout](../vascular/readout.qvr.md). It then checks the model's resting and steady states and derives a response function from its linearization.

## Assembling the model

`Compose` indexes the state by the disjoint union of the two parts' components. `Classic` renames them as `signal`, `flow`, `volume` and `deoxy`, in that order, and otherwise passes every operation to the composed model, reordering states and the rows and columns of the linearization by position. Its ascription to `V.VascularModel` is checked by the type checker.

The example fixes one parameter setting: $\epsilon = 1$, $\tau_s = 1.54$, $\tau_f = 2.46$, $\tau_0 = 0.98$, $\alpha = 0.33$, $E_0 = 0.34$, and $V_0 = 0.02$. The classic readout has no parameters, and so its entry is `unit`.

```qvr
import std.data as D
import fmri.vascular as Model
import fmri.vascular.interfaces as V
import fmri.response as Response
import convolution as Cv
import fmri.vascular.coupling as CouplingModel
import fmri.vascular.balloon as BalloonModel
import fmri.vascular.readout as ReadoutModel

module ClassicParts = Model.Compose(CouplingModel.FlowInducing, BalloonModel.Windkessel, ReadoutModel.ClassicReadout)

module Classic : V.VascularModel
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

    export define field(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{} =
        let state <- to_parts(x)
        let rate <- ClassicParts.field(p, state, drive)
        from_parts(rate)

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


define classic_parameters() : Classic.Parameters !{} =
    let baseline : V.Baseline = {extraction = 0.34, resting_volume = 0.02}
    let coupling : CouplingModel.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : BalloonModel.Windkessel.Parameters = {transit = 0.98, stiffness = 0.33}
    return {baseline = baseline, coupling = coupling, balloon = balloon, readout = unit}

```

## Rest, steady state, and derivatives

At rest, the rates and the signal are zero. Under a constant drive $u$, setting the rates to zero gives

$$s = 0, \qquad f = 1 + \epsilon \tau_f u, \qquad v = f^{\alpha}, \qquad q = v\, \frac{E(f)}{E_0},$$

where $E(f) = 1 - (1 - E_0)^{1/f}$ is the extraction fraction of the balloon.

The first test checks both statements to within $10^{-12}$, the second for $u = 0.1$. It also checks that `linearize` accepts the parameters and that displacing $q$ by $0.01$ from rest changes the signal by the corresponding entry of the readout gradient times $0.01$, which holds without approximation because the signal is linear in $q$ at $v = 1$.

A property evaluates the model laws of [`fmri.vascular.interfaces`](../vascular/interfaces.qvr.md#laws-of-the-parts) at `Classic` at four parameter settings. The laws compare every column of the linearization and every entry of the readout gradient with central differences of `rates` and `readout`.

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

test "rest and constant drive give the stated steady states" [numbers=float64] =
    expect resting_example()
    expect steady_example()

define classic_laws(transit : Real, extraction : Real) : Bool !{} =
    let baseline : V.Baseline = {extraction = extraction, resting_volume = 0.02}
    let coupling : CouplingModel.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.54, feedback = 2.46}
    let balloon : BalloonModel.Windkessel.Parameters = {transit = transit, stiffness = 0.33}
    let q : Classic.Parameters = {baseline = baseline, coupling = coupling, balloon = balloon, readout = unit}
    V.model_laws(Classic, q)

property "the classic model meets the model laws" [numbers=float64] forall (transit : Real in [49/50, 2], extraction : Real in [17/50, 2/5]) =
    expect classic_laws(transit, extraction)
```

## The derived response

A stable linear system held at a unit input settles at the output $-c^{\mathsf T} A^{-1} b$, which is also the integral of its impulse response over all lags. For these parameters it is about $0.1274$.

`Response.Linearized(Classic)` is the response basis with one component that [`fmri.response`](../response.qvr.md#responses-derived-from-a-vascular-model) derives from the linearization. The test makes four comparisons: (i) that the integral of the response up to 60 seconds is within $10^{-6}$ of $-c^{\mathsf T} A^{-1} b$; (ii) that this quantity is $0.12738170068792845$ to within $10^{-12}$, the value that `checks/test_vascular_gain.py` derives in closed form from the steady state of the model; (iii) that a central difference of the integral around 5 seconds, with a step of $10^{-4}$ seconds, is within $10^{-8}$ of the response at 5 seconds; and (iv) that the response at 5 seconds is $0.021995291541257089$ to within $10^{-12}$, the value that the same check computes from the matrix exponential of the linearized equations.

The gain does not depend on the time constants of the signal and of the transit, while the response at 5 seconds depends on both. The two numbers are output for this one parameter setting and illustrate the calculation.

`Response.Positional(ClassicBasis)` is the same basis as a component family of `convolution`. The property evaluates `Cv.component_laws`, the [laws of a lag basis](../response.qvr.md#response-bases-as-component-families) that `fmri.response` evaluates at the gamma bases, at this family for five lags, one of which is negative. The laws thus check the antiderivative relation of (iii) at each of the four positive lags, and they check at the negative lag that the response and its integral are zero.

```qvr
module ClassicBasis = Response.Linearized(Classic)
module ClassicKernel = Response.Positional(ClassicBasis)

define classic_response_example() : Bool !{} =
    let p <- classic_parameters()
    let linearization <- Classic.linearization(p)
    let integrated <- ClassicBasis.integrals(p, 60.0)
    let left <- ClassicBasis.integrals(p, 4.9999)
    let right <- ClassicBasis.integrals(p, 5.0001)
    let value <- ClassicBasis.values(p, 5.0)
    let gain = -sum(linearization.readout * solve(linearization.dynamics, linearization.drive))
    let difference = (sum(right) - sum(left)) / 0.0002
    return abs(sum(integrated) - gain) < 1e-6 && abs(gain - 0.12738170068792845) < 1e-12 && abs(difference - sum(value)) < 1e-8 && abs(sum(value) - 0.021995291541257089) < 1e-12

test "the vascular impulse integral has the stated steady gain" [numbers=float64] =
    expect classic_response_example()

define classic_kernel_laws(lag : Real) : Bool !{} =
    let p <- classic_parameters()
    Cv.component_laws[1](ClassicKernel, p, lag)

property "the classic response obeys the laws of a lag basis" [numbers=float64] forall (lag : Real in [-1, 1/2, 5, 12, 40]) =
    expect classic_kernel_laws(lag)
```

## Simulation

`V.simulate` integrates the model from rest, and the test below checks two simulated paths. Under the constant drive $u = 0.1$, it requires every component of the state at 80 seconds to be within $10^{-6}$ of the steady state given above. Under the small drive $u = 10^{-4}$, it requires the signal at 60 seconds to be within $10^{-3}$ of $u$ times the steady gain above, relative to that value, as the linearization predicts for a drive this small.

```qvr
define tenth(t : Real) : Real !{} =
    return 0.1

define faint(t : Real) : Real !{} =
    return 0.0001

define simulated_example() : Bool !{} =
    let p <- classic_parameters()
    let flow = 1.0 + p.coupling.efficacy * p.coupling.feedback * 0.1
    let volume = exp(p.balloon.stiffness * log(flow))
    let extraction = 1.0 - exp(log(1.0 - p.baseline.extraction) / flow)
    let steady : Real[Classic.Component] = [0.0, flow, volume, volume * extraction / p.baseline.extraction]
    let held <- V.simulate[3](Classic, p, tenth, [0.0, 40.0, 80.0])
    let small <- V.simulate[2](Classic, p, faint, [0.0, 60.0])
    case (held, small)
        (D.Ok(path), D.Ok(weak)) =>
            let signal <- Classic.readout(p, weak[1])
            let expected = 0.0001 * 0.12738170068792845
            let settled = max(abs(path[2] - steady)) <= 1e-6
            case signal
                D.Ok(value) =>
                    return settled && abs(value - expected) <= 1e-3 * expected
                D.Err(_) =>
                    return false
        _ =>
            return false

test "a simulated path settles at the steady state and a faint drive follows the linear gain" [numbers=float64] =
    expect simulated_example()
```

## References

- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
