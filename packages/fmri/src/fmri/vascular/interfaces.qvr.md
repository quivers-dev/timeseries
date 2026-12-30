---
title: "The vascular interfaces"
description: "Signatures for interchangeable coupling, balloon, and readout parts, the shared baseline constants, the composed vascular model, the laws of each signature, and the simulation of a composed model."
---

Each part of a [vascular model](../vascular.qvr.md) should be replaceable without changing the other two. This module gives three signatures, `Coupling`, `Balloon` and `Readout`, the records that the parts exchange, and a fourth signature, `VascularModel`, for the composed model. It also states the laws that an implementation of each signature must satisfy, and it defines `simulate`, which integrates a composed model from rest.

## Shared quantities

Two physiological constants are shared by the balloon and the readout. A `Baseline` holds the fraction $E_0$ of oxygen extracted from the blood at rest (`extraction`) and the fraction $V_0$ of a voxel that venous blood occupies at rest (`resting_volume`). `valid_baseline` accepts a baseline exactly when both fractions lie strictly between zero and one.

The parts exchange only a few quantities. A coupling gives blood flow, and a balloon gives a `VenousState` of volume, deoxyhemoglobin, flow and oxygen metabolism, each relative to its value at rest, from which a readout computes the signal.

## What each part provides

Every part has a type of `Parameters` and a `valid` check on them, which for a balloon and a readout also receives the baseline. A coupling and a balloon each have, in addition, a finite set of state components (`Component`), a `physical` check on a state, a resting state (`rest`), the `rates` at which the state changes, and a `jacobian` of those rates at rest. A coupling's `inflow` reads flow from its state, and a balloon's `observables` returns the `VenousState` for a state and a flow. A readout has a `value` and its `gradient` at rest.

The three records of derivatives have one field for each quantity through which a part is connected to the others. A `CouplingJacobian` holds the derivatives of the rates with respect to the state (`dynamics`) and the drive (`drive`), and the gradient of flow in the state (`inflow`). A `BalloonJacobian` holds the derivatives of the rates with respect to the state and flow, the gradients of volume and deoxyhemoglobin in the state, and the derivative of oxygen metabolism with respect to flow. A `ReadoutGradient` holds the derivative of the signal with respect to each field of a `VenousState`.

The signatures fix types only. That `rest` is a stationary point at zero drive, and that `jacobian` and `gradient` are the derivatives of `rates` and `value` there, are obligations on each implementation that the type checker does not establish. The section on the laws of the parts states these obligations as functions, and the modules that define the parts evaluate those functions at their instances.

## The composed model

`VascularModel` is the interface of the composed model, and a `Linearization` holds the matrices of its linear approximation at rest. `rates` and `readout` return a `VascularProblem` in place of a value when the parameters are invalid (`InvalidParameters`) or the state is not physical (`InvalidState`). `field` gives the same rates without these checks, as a function that an ODE solver can integrate, and `rates` agrees with `field` wherever `rates` returns a value. `linearization` assumes valid parameters, while `linearize` checks them first.

The block below declares the records, the two problems, `valid_baseline` and the four signatures.

```qvr
import std.data as D
import std.math as Math

export record Baseline {extraction : Real, resting_volume : Real}

export record VenousState {volume : Real, deoxy : Real, inflow : Real, metabolism : Real}

export family CouplingJacobian[A : Type] : Type = {dynamics : Real[A, A], drive : Real[A], inflow : Real[A]}

export family BalloonJacobian[A : Type] : Type = {dynamics : Real[A, A], inflow : Real[A], volume : Real[A], deoxy : Real[A], metabolism : Real}

export record ReadoutGradient {volume : Real, deoxy : Real, inflow : Real, metabolism : Real}

export family Linearization[A : Type] : Type = {dynamics : Real[A, A], drive : Real[A], readout : Real[A]}

export family VascularProblem : Type deriving (Eq)
    constructor InvalidParameters : VascularProblem
    constructor InvalidState : VascularProblem

export define valid_baseline(b : Baseline) : Bool !{} =
    return b.extraction > 0.0 && b.extraction < 1.0 && b.resting_volume > 0.0 && b.resting_volume < 1.0

export signature Coupling
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define physical(x : Real[Component]) : Bool !{}
    define rest(p : Parameters) : Real[Component] !{}
    define rates(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{}
    define inflow(p : Parameters, x : Real[Component]) : Real !{}
    define jacobian(p : Parameters) : CouplingJacobian[Component] !{}

export signature Balloon
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters, b : Baseline) : Bool !{}
    define physical(x : Real[Component]) : Bool !{}
    define rest(p : Parameters) : Real[Component] !{}
    define rates(p : Parameters, b : Baseline, x : Real[Component], inflow : Real) : Real[Component] !{}
    define observables(p : Parameters, b : Baseline, x : Real[Component], inflow : Real) : VenousState !{}
    define jacobian(p : Parameters, b : Baseline) : BalloonJacobian[Component] !{}

export signature Readout
    family Parameters : Type
    define valid(p : Parameters, b : Baseline) : Bool !{}
    define value(p : Parameters, b : Baseline, state : VenousState) : Real !{}
    define gradient(p : Parameters, b : Baseline) : ReadoutGradient !{}

export signature VascularModel
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define rest(p : Parameters) : Real[Component] !{}
    define rates(p : Parameters, x : Real[Component], drive : Real) : D.Result[VascularProblem, Real[Component]] !{}
    define field(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{}
    define readout(p : Parameters, x : Real[Component]) : D.Result[VascularProblem, Real] !{}
    define linearization(p : Parameters) : Linearization[Component] !{}
    define linearize(p : Parameters) : D.Result[VascularProblem, Linearization[Component]] !{}
```


## Laws of the parts

Four functions state the obligations, one against each signature, and the module that defines a part evaluates the corresponding function at its instances. Each function takes a module and its parameters, together with the baseline for a balloon or a readout, and returns whether the obligations hold there.

Each function compares an analytic derivative with a central difference of step $10^{-6}$, to within $10^{-8}$ relative to the size of the derivatives. The three functions whose signature has rates require the rates at rest to be zero to within $10^{-12}$. The obligations of each signature are as follows.

- `coupling_laws` requires that `rest` be a stationary point at zero drive, and that `jacobian` hold the derivatives of `rates` in the state and the drive and the gradient of `inflow` in the state.
- `balloon_laws` requires that `rest` be a stationary point at unit inflow, that the observables there all be one to within $10^{-12}$, and that `jacobian` hold the derivatives of `rates` in the state and the inflow, the gradients of volume and deoxyhemoglobin in the state, and the derivative of oxygen metabolism in the inflow.
- `readout_laws` requires that the signal at the resting venous state be zero to within $10^{-12}$, and that `gradient` hold the derivatives of `value` in each of the four quantities there.
- `model_laws` requires that `rest` be a stationary point of the composed model at zero drive with zero signal, that `linearize` return `linearization` for the parameters it is given, that `linearization` hold the derivatives of `rates` in the state and the drive and of `readout` in the state, and that `field` equal `rates` at rest under zero drive and under a small drive. A model that refuses the resting state or one of the perturbed states fails the law.

The block below defines the four functions and the private comparison `close`, which `readout_laws` applies to each derivative.

```qvr
define close(derivative : Real, difference : Real) : Bool !{} =
    return abs(derivative - difference) <= 1e-8 * (1.0 + abs(derivative))

export define coupling_laws(module C : Coupling, p : C.Parameters) : Bool !{} =
    let step = 0.000001
    let rest <- C.rest(p)
    let m <- C.jacobian(p)
    let still <- C.rates(p, rest, 0.0)
    let directions = diag(for i : C.Component. 1.0)
    let ups <- traverse(directions, e -> C.rates(p, rest + step * e, 0.0))
    let downs <- traverse(directions, e -> C.rates(p, rest - step * e, 0.0))
    let pushed <- C.rates(p, rest, step)
    let pulled <- C.rates(p, rest, -step)
    let flows_up <- traverse(directions, e -> C.inflow(p, rest + step * e))
    let flows_down <- traverse(directions, e -> C.inflow(p, rest - step * e))
    let jacobian = transpose((ups - downs) / (2.0 * step))
    let drive = (pushed - pulled) / (2.0 * step)
    let inflow = (flows_up - flows_down) / (2.0 * step)
    let size = 1.0 + max(max(abs(m.dynamics))) + max(abs(m.drive)) + max(abs(m.inflow))
    let stationary = max(abs(still)) <= 1e-12
    let dynamics_ok = max(max(abs(jacobian - m.dynamics))) <= 1e-8 * size
    let drive_ok = max(abs(drive - m.drive)) <= 1e-8 * size
    let inflow_ok = max(abs(inflow - m.inflow)) <= 1e-8 * size
    return stationary && dynamics_ok && drive_ok && inflow_ok

export define balloon_laws(module B : Balloon, p : B.Parameters, b : Baseline) : Bool !{} =
    let step = 0.000001
    let rest <- B.rest(p)
    let m <- B.jacobian(p, b)
    let still <- B.rates(p, b, rest, 1.0)
    let resting <- B.observables(p, b, rest, 1.0)
    let directions = diag(for i : B.Component. 1.0)
    let ups <- traverse(directions, e -> B.rates(p, b, rest + step * e, 1.0))
    let downs <- traverse(directions, e -> B.rates(p, b, rest - step * e, 1.0))
    let more <- B.rates(p, b, rest, 1.0 + step)
    let less <- B.rates(p, b, rest, 1.0 - step)
    let volumes_up <- traverse(directions, e -> volume_at(rest + step * e))
    let volumes_down <- traverse(directions, e -> volume_at(rest - step * e))
    let deoxy_up <- traverse(directions, e -> deoxy_at(rest + step * e))
    let deoxy_down <- traverse(directions, e -> deoxy_at(rest - step * e))
    let richer <- B.observables(p, b, rest, 1.0 + step)
    let poorer <- B.observables(p, b, rest, 1.0 - step)
    let jacobian = transpose((ups - downs) / (2.0 * step))
    let inflow = (more - less) / (2.0 * step)
    let volume = (volumes_up - volumes_down) / (2.0 * step)
    let deoxy = (deoxy_up - deoxy_down) / (2.0 * step)
    let metabolism = (richer.metabolism - poorer.metabolism) / (2.0 * step)
    let size = 1.0 + max(max(abs(m.dynamics))) + max(abs(m.inflow)) + abs(m.metabolism)
    let stationary = max(abs(still)) <= 1e-12
    let ones = abs(resting.volume - 1.0) <= 1e-12 && abs(resting.deoxy - 1.0) <= 1e-12 && abs(resting.inflow - 1.0) <= 1e-12 && abs(resting.metabolism - 1.0) <= 1e-12
    let dynamics_ok = max(max(abs(jacobian - m.dynamics))) <= 1e-8 * size
    let inflow_ok = max(abs(inflow - m.inflow)) <= 1e-8 * size
    let observed_ok = max(abs(volume - m.volume)) <= 1e-8 * size && max(abs(deoxy - m.deoxy)) <= 1e-8 * size
    let metabolism_ok = abs(metabolism - m.metabolism) <= 1e-8 * size
    return stationary && ones && dynamics_ok && inflow_ok && observed_ok && metabolism_ok
where
    define volume_at(x : Real[B.Component]) : Real !{} =
        let seen <- B.observables(p, b, x, 1.0)
        return seen.volume
    define deoxy_at(x : Real[B.Component]) : Real !{} =
        let seen <- B.observables(p, b, x, 1.0)
        return seen.deoxy

export define readout_laws(module R : Readout, p : R.Parameters, b : Baseline) : Bool !{} =
    let step = 0.000001
    let g <- R.gradient(p, b)
    let at_rest <- R.value(p, b, {volume = 1.0, deoxy = 1.0, inflow = 1.0, metabolism = 1.0})
    let volume_up <- R.value(p, b, {volume = 1.0 + step, deoxy = 1.0, inflow = 1.0, metabolism = 1.0})
    let volume_down <- R.value(p, b, {volume = 1.0 - step, deoxy = 1.0, inflow = 1.0, metabolism = 1.0})
    let deoxy_up <- R.value(p, b, {volume = 1.0, deoxy = 1.0 + step, inflow = 1.0, metabolism = 1.0})
    let deoxy_down <- R.value(p, b, {volume = 1.0, deoxy = 1.0 - step, inflow = 1.0, metabolism = 1.0})
    let inflow_up <- R.value(p, b, {volume = 1.0, deoxy = 1.0, inflow = 1.0 + step, metabolism = 1.0})
    let inflow_down <- R.value(p, b, {volume = 1.0, deoxy = 1.0, inflow = 1.0 - step, metabolism = 1.0})
    let metabolism_up <- R.value(p, b, {volume = 1.0, deoxy = 1.0, inflow = 1.0, metabolism = 1.0 + step})
    let metabolism_down <- R.value(p, b, {volume = 1.0, deoxy = 1.0, inflow = 1.0, metabolism = 1.0 - step})
    let volume_ok <- close(g.volume, (volume_up - volume_down) / (2.0 * step))
    let deoxy_ok <- close(g.deoxy, (deoxy_up - deoxy_down) / (2.0 * step))
    let inflow_ok <- close(g.inflow, (inflow_up - inflow_down) / (2.0 * step))
    let metabolism_ok <- close(g.metabolism, (metabolism_up - metabolism_down) / (2.0 * step))
    return abs(at_rest) <= 1e-12 && volume_ok && deoxy_ok && inflow_ok && metabolism_ok

export define model_laws(module M : VascularModel, p : M.Parameters) : Bool !{} =
    let step = 0.000001
    let rest <- M.rest(p)
    let m <- M.linearization(p)
    let checked <- M.linearize(p)
    let still <- rates_at(rest, 0.0)
    let signal <- signal_at(rest)
    let directions = diag(for i : M.Component. 1.0)
    let ups <- traverse(directions, e -> rates_at(rest + step * e, 0.0))
    let downs <- traverse(directions, e -> rates_at(rest - step * e, 0.0))
    let pushed <- rates_at(rest, step)
    let pulled <- rates_at(rest, -step)
    let signals_up <- traverse(directions, e -> signal_at(rest + step * e))
    let signals_down <- traverse(directions, e -> signal_at(rest - step * e))
    let jacobian = transpose((ups - downs) / (2.0 * step))
    let drive = (pushed - pulled) / (2.0 * step)
    let readout = (signals_up - signals_down) / (2.0 * step)
    let size = 1.0 + max(max(abs(m.dynamics))) + max(abs(m.drive)) + max(abs(m.readout))
    let stationary = max(abs(still)) <= 1e-12 && abs(signal) <= 1e-12
    let dynamics_ok = max(max(abs(jacobian - m.dynamics))) <= 1e-8 * size
    let drive_ok = max(abs(drive - m.drive)) <= 1e-8 * size
    let readout_ok = max(abs(readout - m.readout)) <= 1e-8 * size
    let unchecked_still <- M.field(p, rest, 0.0)
    let unchecked_pushed <- M.field(p, rest, step)
    let field_ok = max(abs(unchecked_still - still)) == 0.0 && max(abs(unchecked_pushed - pushed)) == 0.0
    case checked
        D.Ok(same) =>
            let agrees = max(max(abs(same.dynamics - m.dynamics))) == 0.0 && max(abs(same.drive - m.drive)) == 0.0 && max(abs(same.readout - m.readout)) == 0.0
            return agrees && stationary && dynamics_ok && drive_ok && readout_ok && field_ok
        D.Err(_) =>
            return false
where
    # A refused state or drive gives NaN in every entry, so that the law fails.
    define rates_at(x : Real[M.Component], drive : Real) : Real[M.Component] !{} =
        let result <- M.rates(p, x, drive)
        case result
            D.Ok(value) =>
                return value
            D.Err(_) =>
                let undefined <- Math.nan()
                return for i : M.Component. undefined
    define signal_at(x : Real[M.Component]) : Real !{} =
        let result <- M.readout(p, x)
        case result
            D.Ok(value) =>
                return value
            D.Err(_) =>
                Math.nan()
```

## Tests

The first test evaluates `valid_baseline` on three baselines. It expects the function to accept $E_0 = 0.4$ and $V_0 = 0.04$ and to reject a baseline with $E_0 = 1$ and one with $V_0 = 0$, and it thus checks the upper bound on extraction and the lower bound on volume. The second test expects the function to reject $E_0 = 0$ and $V_0 = 1$, which are the other two bounds.

```qvr
define baselines() : Bool !{} =
    let typical : Baseline = {extraction = 0.4, resting_volume = 0.04}
    let saturated : Baseline = {extraction = 1.0, resting_volume = 0.04}
    let bloodless : Baseline = {extraction = 0.4, resting_volume = 0.0}
    let ok <- valid_baseline(typical)
    let full <- valid_baseline(saturated)
    let empty <- valid_baseline(bloodless)
    return ok && not full && not empty

test "a baseline needs fractions strictly between zero and one" =
    expect baselines()

define remaining_bounds() : Bool !{} =
    let unextracted : Baseline = {extraction = 0.0, resting_volume = 0.04}
    let venous : Baseline = {extraction = 0.4, resting_volume = 1.0}
    let zero_extraction <- valid_baseline(unextracted)
    let unit_volume <- valid_baseline(venous)
    return not zero_extraction && not unit_volume

test "a baseline refuses zero extraction and a voxel filled with venous blood" =
    expect remaining_bounds()
```

The law functions should also return false where an obligation fails, and the third test checks this on four linear parts that the block below defines for the purpose. Each part has an integer parameter `flaw`. When `flaw` is zero, the declared derivatives of the part are exact, and each other value that the test passes breaks one obligation: the rates at rest, an observable or the signal at rest, one block of the Jacobian or gradient, the agreement of `linearize` with `linearization`, or the agreement of `field` with `rates`.

The test expects each law to hold at the sound part and to fail at every flawed one. The flawed parts are four couplings, seven balloons, five readouts and eight models.

```qvr
module LinearCoupling : Coupling
    export object Component : {signal, flow}
    export family Parameters : Type = {flaw : Int}
    export define valid(p : Parameters) : Bool !{} =
        return true
    export define physical(x : Real[Component]) : Bool !{} =
        return true
    export define rest(p : Parameters) : Real[Component] !{} =
        return [0.0, 0.0]
    export define rates(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{} =
        let first : Real[Component] = [1.0, 0.0]
        let second : Real[Component] = [0.0, 1.0]
        let shift = select(p.flaw == 1, 0.5, 0.0)
        let s = sum(first * x)
        let f = sum(second * x)
        return [drive - s + shift, s - f]
    export define inflow(p : Parameters, x : Real[Component]) : Real !{} =
        let second : Real[Component] = [0.0, 1.0]
        return 1.0 + sum(second * x)
    export define jacobian(p : Parameters) : CouplingJacobian[Component] !{} =
        let off = select(p.flaw == 2, 0.5, 0.0)
        let dynamics : Real[Component, Component] = [[-1.0, off], [1.0, -1.0]]
        let drive : Real[Component] = [1.0, select(p.flaw == 3, 0.5, 0.0)]
        let flow : Real[Component] = [select(p.flaw == 4, 0.5, 0.0), 1.0]
        return {dynamics = dynamics, drive = drive, inflow = flow}

module LinearBalloon : Balloon
    export object Component : {volume, deoxy}
    export family Parameters : Type = {flaw : Int}
    export define valid(p : Parameters, b : Baseline) : Bool !{} =
        return true
    export define physical(x : Real[Component]) : Bool !{} =
        return true
    export define rest(p : Parameters) : Real[Component] !{} =
        return [1.0, 1.0]
    export define rates(p : Parameters, b : Baseline, x : Real[Component], inflow : Real) : Real[Component] !{} =
        let first : Real[Component] = [1.0, 0.0]
        let second : Real[Component] = [0.0, 1.0]
        let shift = select(p.flaw == 1, 0.5, 0.0)
        return [inflow - sum(first * x) + shift, inflow - sum(second * x)]
    export define observables(p : Parameters, b : Baseline, x : Real[Component], inflow : Real) : VenousState !{} =
        let first : Real[Component] = [1.0, 0.0]
        let second : Real[Component] = [0.0, 1.0]
        let swollen = select(p.flaw == 2, 0.5, 0.0)
        return {volume = sum(first * x) + swollen, deoxy = sum(second * x), inflow = inflow, metabolism = inflow}
    export define jacobian(p : Parameters, b : Baseline) : BalloonJacobian[Component] !{} =
        let off = select(p.flaw == 3, 0.5, 0.0)
        let dynamics : Real[Component, Component] = [[-1.0, off], [0.0, -1.0]]
        let flow : Real[Component] = [1.0, select(p.flaw == 4, 0.5, 1.0)]
        let volume : Real[Component] = [1.0, select(p.flaw == 5, 0.5, 0.0)]
        let deoxy : Real[Component] = [select(p.flaw == 6, 0.5, 0.0), 1.0]
        let metabolism = select(p.flaw == 7, 0.5, 1.0)
        return {dynamics = dynamics, inflow = flow, volume = volume, deoxy = deoxy, metabolism = metabolism}

module LinearReadout : Readout
    export family Parameters : Type = {flaw : Int}
    export define valid(p : Parameters, b : Baseline) : Bool !{} =
        return true
    export define value(p : Parameters, b : Baseline, state : VenousState) : Real !{} =
        let offset = select(p.flaw == 1, 0.5, 0.0)
        return (state.volume - 1.0) + 2.0 * (state.deoxy - 1.0) + 3.0 * (state.inflow - 1.0) + 4.0 * (state.metabolism - 1.0) + offset
    export define gradient(p : Parameters, b : Baseline) : ReadoutGradient !{} =
        let volume = select(p.flaw == 2, 1.5, 1.0)
        let deoxy = select(p.flaw == 3, 2.5, 2.0)
        let inflow = select(p.flaw == 4, 3.5, 3.0)
        let metabolism = select(p.flaw == 5, 4.5, 4.0)
        return {volume = volume, deoxy = deoxy, inflow = inflow, metabolism = metabolism}

module LinearModel : VascularModel
    export object Component : {neural, venous}
    export family Parameters : Type = {flaw : Int}
    export define valid(p : Parameters) : Bool !{} =
        return true
    export define rest(p : Parameters) : Real[Component] !{} =
        return [0.0, 0.0]
    export define rates(p : Parameters, x : Real[Component], drive : Real) : D.Result[VascularProblem, Real[Component]] !{} =
        let first : Real[Component] = [1.0, 0.0]
        let second : Real[Component] = [0.0, 1.0]
        let shift = select(p.flaw == 1, 0.5, 0.0)
        let n = sum(first * x)
        let v = sum(second * x)
        if p.flaw == 9 && n > 0.4 then
            return D.Err(InvalidState)
        else
            return D.Ok([drive - n + shift, n - v])
    export define field(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{} =
        let first : Real[Component] = [1.0, 0.0]
        let second : Real[Component] = [0.0, 1.0]
        let shift = select(p.flaw == 1, 0.5, 0.0) + select(p.flaw == 8, 0.25, 0.0)
        let n = sum(first * x)
        let v = sum(second * x)
        return [drive - n + shift, n - v]
    export define readout(p : Parameters, x : Real[Component]) : D.Result[VascularProblem, Real] !{} =
        let second : Real[Component] = [0.0, 1.0]
        let offset = select(p.flaw == 2, 0.5, 0.0)
        return D.Ok(sum(second * x) + offset)
    export define linearization(p : Parameters) : Linearization[Component] !{} =
        let off = select(p.flaw == 3, 0.5, 0.0)
        let dynamics : Real[Component, Component] = [[-1.0, off], [1.0, -1.0]]
        let drive : Real[Component] = [1.0, select(p.flaw == 4, 0.5, 0.0)]
        let readout : Real[Component] = [select(p.flaw == 5, 0.5, 0.0), 1.0]
        return {dynamics = dynamics, drive = drive, readout = readout}
    export define linearize(p : Parameters) : D.Result[VascularProblem, Linearization[Component]] !{} =
        let m <- linearization(p)
        if p.flaw == 6 then
            let drive : Real[Component] = [2.0, 0.0]
            return D.Ok({dynamics = m.dynamics, drive = drive, readout = m.readout})
        else
            if p.flaw == 7 then
                return D.Err(InvalidParameters)
            else
                return D.Ok(m)

define flaws_refused() : Bool !{} =
    let b : Baseline = {extraction = 0.4, resting_volume = 0.04}
    let flaws = [1, 2, 3, 4, 5, 6, 7]
    let coupling_sound <- coupling_laws(LinearCoupling, {flaw = 0})
    let balloon_sound <- balloon_laws(LinearBalloon, {flaw = 0}, b)
    let readout_sound <- readout_laws(LinearReadout, {flaw = 0}, b)
    let model_sound <- model_laws(LinearModel, {flaw = 0})
    let couplings <- traverse([1, 2, 3, 4], k -> coupling_laws(LinearCoupling, {flaw = k}))
    let balloons <- traverse(flaws, k -> balloon_laws(LinearBalloon, {flaw = k}, b))
    let readouts <- traverse([1, 2, 3, 4, 5], k -> readout_laws(LinearReadout, {flaw = k}, b))
    let models <- traverse([1, 2, 3, 4, 5, 6, 7, 8], k -> model_laws(LinearModel, {flaw = k}))
    let held = sum(select(couplings, 1, 0)) + sum(select(balloons, 1, 0)) + sum(select(readouts, 1, 0)) + sum(select(models, 1, 0))
    return coupling_sound && balloon_sound && readout_sound && model_sound && held == 0

test "each law holds at a sound linear part and fails at every part that breaks one obligation" [numbers=float64] =
    expect flaws_refused()
```

## Simulation

A vascular model is a system of ordinary differential equations in its state, driven by the neural input. `simulate(M, p, drive, times)` solves it with the builtin `odeint`. It starts from `M.rest(p)` at `times[0]` and integrates `M.field` with the drive `drive(t)` by the Tsitouras method with relative and absolute tolerances $10^{-10}$ and $10^{-12}$, and it returns the state at each of the times. The result is indexed by the requested times first and by the components of the state second, and its values are stored in that order.

`simulate` returns `InvalidParameters` when `M.valid(p)` is false. Otherwise it evaluates `M.rates` at each returned state, with the drive at the corresponding time, and returns the first problem that `M.rates` reports. A path whose returned states leave the domain of the model is thus refused, though `simulate` does not examine the states that the solver visits between the requested times.

For `LinearModel` at `flaw` zero with a constant drive $u$, the solution from rest is $n(t) = u(1 - e^{-t})$ and $v(t) = u(1 - e^{-t} - t e^{-t})$. The first test below compares the path at four times with these values, for $u = 0.5$, to within $10^{-8}$.

At `flaw` nine, `LinearModel.rates` refuses a state whose first component exceeds 0.4. With $u = 0.5$ that component is about 0.316 at time 1 and 0.432 at time 2, and so the second test expects a path that ends at time 1 to be accepted and a path that ends at time 2 to be refused with `InvalidState`. The block below defines `simulate` and the two tests.

```qvr
export define simulate[m : Nat](module M : VascularModel, p : M.Parameters, drive : Real -> Real !{}, times : Real[Fin m]) : D.Result[VascularProblem, Real[Fin m, M.Component]] !{} =
    let valid <- M.valid(p)
    if valid then
        let start <- M.rest(p)
        let path = odeint(flow, start, times, method="tsit5", rtol=1e-10, atol=1e-12)
        let rows = for i : Fin m. int(i)
        let none : D.Option[VascularProblem] = D.None
        let found <- fold(rows, none, s -> i -> first_problem(s, path[i], times[i]))
        case found
            D.None =>
                return D.Ok(path)
            D.Some(problem) =>
                return D.Err(problem)
    else
        return D.Err(InvalidParameters)
where
    define flow(t : Real, x : Real[M.Component]) : Real[M.Component] !{} =
        let d <- drive(t)
        M.field(p, x, d)
    define first_problem(found : D.Option[VascularProblem], x : Real[M.Component], t : Real) : D.Option[VascularProblem] !{} =
        case found
            D.Some(_) =>
                return found
            D.None =>
                let d <- drive(t)
                let result <- M.rates(p, x, d)
                case result
                    D.Ok(_) =>
                        return D.None
                    D.Err(problem) =>
                        return D.Some(problem)

define half(t : Real) : Real !{} =
    return 0.5

define linear_path() : Bool !{} =
    let times = [0.0, 0.5, 1.0, 2.0]
    let solved <- simulate[4](LinearModel, {flaw = 0}, half, times)
    case solved
        D.Ok(path) =>
            let neural : Real[LinearModel.Component] = [1.0, 0.0]
            let venous : Real[LinearModel.Component] = [0.0, 1.0]
            let n = for i : Fin 4. sum(neural * path[i])
            let v = for i : Fin 4. sum(venous * path[i])
            let expected_n = for i : Fin 4. 0.5 * (1.0 - exp(-times[i]))
            let expected_v = for i : Fin 4. 0.5 * (1.0 - exp(-times[i]) - times[i] * exp(-times[i]))
            return max(abs(n - expected_n)) <= 1e-8 && max(abs(v - expected_v)) <= 1e-8
        D.Err(_) =>
            return false

test "a simulated linear model follows its closed-form solution from rest" [numbers=float64] =
    expect linear_path()

define path_refusals() : Bool !{} =
    let early <- simulate[3](LinearModel, {flaw = 9}, half, [0.0, 0.5, 1.0])
    let late <- simulate[4](LinearModel, {flaw = 9}, half, [0.0, 0.5, 1.0, 2.0])
    case (early, late)
        (D.Ok(_), D.Err(InvalidState)) =>
            return true
        _ =>
            return false

test "a path is refused once it reaches a state whose rates are refused" [numbers=float64] =
    expect path_refusals()
```
